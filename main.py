"""Консольный запуск расчёта и сравнения с HYSYS."""
from __future__ import annotations
import json, sqlite3, sys, traceback
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")

from cpa_csm.optimizer import predict_hydrate_temperature, optimize_methanol
from cpa_csm.plots import plot_hydrate_curves, plot_methanol_effect, plot_methanol_dosage

ROOT = Path(__file__).resolve().parent
DB_DEFAULT = ROOT / "data" / "my_database.db"
OUT = ROOT / "results"
SUPPORTED = {"N2":"n2","CO2":"co2","C1":"ch4","C2":"c2h6","C3":"c3h8",
             "n2":"n2","co2":"co2","ch4":"ch4","c1":"ch4","c2":"c2h6","c3":"c3h8"}


def ask_float(prompt, default, low=None, high=None):
    while True:
        raw=input(f"{prompt} [{default}]: ").strip()
        try:
            v=float(raw) if raw else float(default)
        except ValueError:
            print("Введите число."); continue
        if low is not None and v < low:
            print(f"Значение должно быть не меньше {low}."); continue
        if high is not None and v > high:
            print(f"Значение должно быть не больше {high}."); continue
        return v


def load_config():
    return json.loads((ROOT/"config.json").read_text(encoding="utf-8"))


def available_scenarios(db):
    with sqlite3.connect(str(db)) as con:
        rows=con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
    ids=sorted(int(n[0].split("_")[1]) for n in rows
               if n[0].startswith("Composition_") and n[0].split("_")[-1].isdigit())
    return ids


def load_hysys_scenario(db, sid):
    with sqlite3.connect(str(db)) as con:
        df=pd.read_sql_query(f'SELECT * FROM "Composition_{sid}"', con)
        mol=pd.read_sql_query(f'SELECT * FROM "Composition_molar{sid}"', con)
    if df.empty or mol.empty:
        raise ValueError(f"Сценарий {sid}: нет данных HYSYS")
    m=mol.iloc[0]
    gas={}; omitted={}
    for col in mol.columns:
        if col=="NUMBER_ID" or pd.isna(m[col]) or float(m[col])<=0:
            continue
        key=SUPPORTED.get(str(col), SUPPORTED.get(str(col).lower()))
        if key:
            gas[key]=gas.get(key,0.0)+float(m[col])/100.0
        else:
            omitted[col]=float(m[col])
    if not gas:
        raise ValueError("Не найдено ни одного поддерживаемого компонента")
    original_total=sum(gas.values())
    gas={k:v/original_total for k,v in gas.items()}
    df["P_MPa"] = pd.to_numeric(df["Pressure"], errors="coerce")
    df["T_hysys_C"] = pd.to_numeric(df["GIDRAT_Temperature"], errors="coerce")
    df=df.dropna(subset=["P_MPa","T_hysys_C"])
    df=df[(df.P_MPa>0)&(df.P_MPa<100)]
    if df.empty:
        raise ValueError("В сценарии нет корректных Pressure/GIDRAT_Temperature")
    return gas,df,omitted


def load_hysys_csv(csv_dir, sid):
    folder=Path(csv_dir)
    comp_file=folder/f"Composition_{sid}.csv"
    mol_file=folder/f"Composition_molar{sid}.csv"
    if not comp_file.exists() or not mol_file.exists():
        raise FileNotFoundError(f"Не найдены {comp_file.name} и {mol_file.name}")
    df=pd.read_csv(comp_file, encoding="utf-8-sig")
    mol=pd.read_csv(mol_file, encoding="utf-8-sig")
    if df.empty or mol.empty:
        raise ValueError("CSV-файл пуст")
    m=mol.iloc[0]; gas={}; omitted={}
    for col in mol.columns:
        if col=="NUMBER_ID" or pd.isna(m[col]) or float(m[col])<=0:
            continue
        key=SUPPORTED.get(str(col), SUPPORTED.get(str(col).lower()))
        if key:
            gas[key]=gas.get(key,0.0)+float(m[col])/100.0
        else:
            omitted[col]=float(m[col])
    if not gas:
        raise ValueError("Не найдены поддерживаемые компоненты газа")
    total=sum(gas.values()); gas={k:v/total for k,v in gas.items()}
    df["P_MPa"] = pd.to_numeric(df["Pressure"], errors="coerce")
    df["T_hysys_C"] = pd.to_numeric(df["GIDRAT_Temperature"], errors="coerce")
    df=df.dropna(subset=["P_MPa","T_hysys_C"])
    return gas,df,omitted


def manual_gas():
    names={"ch4":"Метан CH4","c2h6":"Этан C2H6","c3h8":"Пропан C3H8",
           "co2":"Диоксид углерода CO2","n2":"Азот N2"}
    print("\nВведите молярный состав газа в процентах.")
    gas={k:ask_float(f"{v}, %",0,0,100) for k,v in names.items()}
    total=sum(gas.values())
    if abs(total-100)>0.01:
        raise ValueError(f"Сумма состава равна {total:.3f}%, а должна быть 100%")
    return {k:v/100 for k,v in gas.items() if v>0}


def model_curves(gas, pressures_mpa, cfg, temp_range_c, methanol_levels):
    rows=[]
    tmin=temp_range_c[0]+273.15; tmax=temp_range_c[1]+273.15
    kij=cfg.get("binary_kij",{})
    for methanol_wt_pct in methanol_levels:
        for pressure in pressures_mpa:
            temperature=predict_hydrate_temperature(
                tmin,tmax,(tmin+tmax)/2,float(pressure)*1e6,gas,
                cfg["components"],kij,cfg["hydrate"],float(methanol_wt_pct))
            rows.append({"methanol_wt_pct":float(methanol_wt_pct),
                         "pressure_MPa":float(pressure),
                         "temperature_C":float(temperature-273.15) if np.isfinite(temperature) else np.nan})
    return pd.DataFrame(rows)


def main():
    print("="*66+"\n CPA_CSMGem — расчёт и сравнение с HYSYS\n"+"="*66)
    print("ВНИМАНИЕ: исследовательский прототип. Результаты не являются\n"
          "проверенной промышленной рекомендацией по дозировке метанола.\n")
    cfg=load_config()
    print("Источник соста��а газа:")
    print("  1 — встроенная база HYSYS (SQLite)")
    print("  2 — пара CSV HYSYS")
    print("  3 — ручной ввод")
    mode=input("Ваш выбор [1]: ").strip() or "1"
    hysys=None; omitted={}; label="Ручной состав"
    if mode=="1":
        db=DB_DEFAULT
        if not db.exists():
            db=Path(input("Путь к my_database.db: ").strip().strip('"'))
        ids=available_scenarios(db)
        print(f"Найдено сценариев: {len(ids)}")
        sid=int(ask_float(f"Номер сценария {ids[0]}–{ids[-1]}" ,1,1))
        gas,hysys,omitted=load_hysys_scenario(db,sid); label=f"HYSYS Composition_{sid}"
    elif mode=="2":
        folder=Path(input(f"Папка с CSV [{ROOT/'data'/'CSV_export'}]: ").strip().strip('"')
                    or (ROOT/'data'/'CSV_export'))
        sid=int(ask_float("Номер сценария",1,1))
        gas,hysys,omitted=load_hysys_csv(folder,sid); label=f"HYSYS CSV Composition_{sid}"
    elif mode=="3":
        gas=manual_gas()
    else:
        raise ValueError("Нужно выбрать 1, 2 или 3")

    print("Состав газа (мол. доли):", ", ".join(f"{k}={v:.6f}" for k,v in gas.items()))
    if omitted:
        print("ПРЕДУПРЕЖДЕНИЕ: компоненты не поддерживаются моделью и исключены:")
        print(", ".join(f"{k}={v:.3f}%" for k,v in omitted.items()))

    tlo=ask_float("Минимальная температура, °C",-50,-100,100)
    thi=ask_float("Максимальная температура, °C",40,-99,150)
    if thi<=tlo:
        raise ValueError("Максимальная температура должна быть выше минимальной")

    levels_raw=input("Концентрации метанола через запятую, мас.% [0,10,20,30]: ").strip() or "0,10,20,30"
    levels=[float(x.strip()) for x in levels_raw.split(",")]
    if any(x<0 or x>=100 for x in levels):
        raise ValueError("Концентрации метанола должны быть в диапазоне [0,100)")

    if hysys is not None:
        pmin=float(hysys.P_MPa.min()); pmax=float(hysys.P_MPa.max())
        print(f"Диапазон давления HYSYS: {pmin:.3f}–{pmax:.3f} МПа")
        n=int(ask_float("Количество точек расчётной кривой",35,5,200))
        pressures=np.linspace(pmin,pmax,n)
    else:
        pmin=ask_float("Минимальное давление, МПа",1,0.01,1000)
        pmax=ask_float("Максимальное давление, МПа",20,pmin,1000)
        n=int(ask_float("Количество точек кривой",35,5,200))
        pressures=np.linspace(pmin,pmax,n)

    curves=model_curves(gas,pressures,cfg,(tlo,thi),levels)
    if curves.temperature_C.notna().sum()==0:
        raise RuntimeError("Модель не нашла равновесные корни")

    OUT.mkdir(exist_ok=True)
    curves.to_csv(OUT/"calculated_curves.csv",index=False,encoding="utf-8-sig")
    if hysys is not None:
        hysys[["P_MPa","T_hysys_C"]].to_csv(OUT/"hysys_reference_curve.csv",index=False,encoding="utf-8-sig")

        ref=hysys.groupby("P_MPa",as_index=False).T_hysys_C.mean().sort_values("P_MPa")
        metric_rows=[]
        for methanol_wt_pct in sorted(curves.methanol_wt_pct.unique()):
            part=curves[curves.methanol_wt_pct==methanol_wt_pct].dropna().sort_values("pressure_MPa")
            if len(part)<2:
                continue
            common=ref[(ref.P_MPa>=part.pressure_MPa.min())&(ref.P_MPa<=part.pressure_MPa.max())]
            if common.empty:
                continue
            pred=np.interp(common.P_MPa,part.pressure_MPa,part.temperature_C)
            err=pred-common.T_hysys_C
            metric_rows.append({"methanol_wt_pct":float(methanol_wt_pct),"N":int(len(err)),
                                "MAE_C":float(np.mean(abs(err))),
                                "RMSE_C":float(np.sqrt(np.mean(err**2))),
                                "Bias_C":float(np.mean(err))})
        if metric_rows:
            pd.DataFrame(metric_rows).to_csv(OUT/"hysys_comparison_metrics.csv",index=False,encoding="utf-8-sig")

    plot_hydrate_curves(curves,hysys,OUT,label)

    p_op=float(np.median(pressures))
    t_op_c=ask_float("Рабочая температура для подбора дозировки, °C",0,-100,150)
    cfg["optimizer"]["required_subcooling_K"]=ask_float("Запас по температуре, °C",3,0,30)
    wopt=optimize_methanol(t_op_c+273.15,p_op*1e6,gas,cfg["components"],
                           cfg.get("binary_kij",{}),cfg["hydrate"],cfg["optimizer"],
                           tlo+273.15,thi+273.15)

    effect=[]
    for w in np.linspace(0,80,17):
        th=predict_hydrate_temperature(tlo+273.15,thi+273.15,(tlo+thi)/2+273.15,
                                       p_op*1e6,gas,cfg["components"],cfg.get("binary_kij",{}),
                                       cfg["hydrate"],float(w))
        effect.append({"methanol_wt_pct":float(w),
                       "temperature_C":float(th-273.15) if np.isfinite(th) else np.nan})
    plot_methanol_effect(effect,OUT)

    dosage=[]
    for p in pressures:
        target=t_op_c+273.15-cfg["optimizer"]["required_subcooling_K"]
        w=optimize_methanol(t_op_c+273.15,float(p)*1e6,gas,cfg["components"],
                            cfg.get("binary_kij",{}),cfg["hydrate"],cfg["optimizer"],
                            tlo+273.15,thi+273.15)
        dosage.append({"pressure_MPa":float(p),"methanol_wt_pct":float(w) if np.isfinite(w) else np.nan,
                       "target_temperature_K":target})
    plot_methanol_dosage(dosage,OUT)

    summary={"gas":gas,"pressure_range_MPa":[pmin,pmax],"temperature_range_C":[tlo,thi],
             "omitted_components":omitted,"optimized_methanol_wt_pct":None if not np.isfinite(wopt) else float(wopt),
             "parameters_status":cfg.get("parameters_status"),"units_status":"INFERRED_NOT_CONFIRMED"}
    (OUT/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")

    print("-"*66)
    print("РЕЗУЛЬТАТЫ СОХРАНЕНЫ В:",OUT.resolve())
    print("Расчётная минимальная массовая доля MeOH:",
          f"{wopt:.2f}%" if np.isfinite(wopt) else "решение не найдено")


if __name__=="__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nОстановлено пользователем")
    except Exception as exc:
        print(f"\nОШИБКА: {exc}")
        traceback.print_exc()
        sys.exit(1)
