"""Complete console application."""
from __future__ import annotations
import json, sqlite3, sys
from pathlib import Path
import numpy as np
import pandas as pd

from cpa_csm.constants import SUPPORTED_COMPONENTS
from cpa_csm.io import load_sqlite,load_csv,available_scenarios
from cpa_csm.hydrate import predict_hydrate_temperature
from cpa_csm.optimizer import optimize_methanol
from cpa_csm.plots import hydrate_plot,methanol_effect_plot,dosage_plot
from cpa_csm.validation import metrics,split_by_pressure

ROOT=Path(__file__).resolve().parent
RESULTS=ROOT/"results"


def ask(prompt,default=None,low=None,high=None):
    while True:
        raw=input(f"{prompt}"+(f" [{default}]" if default is not None else "")+": ").strip()
        if not raw and default is not None: return default
        try: value=float(raw)
        except ValueError: print("Введите числовое значение."); continue
        if low is not None and value<low: print(f"Значение должно быть >= {low}"); continue
        if high is not None and value>high: print(f"Значение должно быть <= {high}"); continue
        return value


def load_config():
    return json.loads((ROOT/"config.json").read_text(encoding="utf-8"))


def ask_manual_composition():
    gas={}; print("Введите молярные доли газа в процентах (неиспользуемые компоненты задайте 0):")
    for key,p in SUPPORTED_COMPONENTS.items():
        gas[key]=float(ask(f"{p['canonical']}",0,0,100))
    total=sum(gas.values())
    if abs(total-100)>0.01: raise ValueError(f"Сумма состава = {total:.6f}%; требуется 100%")
    return {k:v/100 for k,v in gas.items() if v>0},[]


def choose_source():
    print("Выберите источник состава:")
    print("1 — SQLite HYSYS")
    print("2 — CSV HYSYS")
    print("3 — ручной ввод")
    mode=input("Ваш выбор [1]: ").strip() or "1"
    if mode not in {"1","2","3"}: raise ValueError("Допустимы варианты 1, 2 или 3")
    pressure_unit=input("Единица Pressure базы [MPa/bar/kPa] [MPa]: ").strip() or "MPa"
    temperature_unit=input("Единица GIDRAT_Temperature [C/K] [C]: ").strip() or "C"
    if pressure_unit not in {"MPa","bar","kPa"}: raise ValueError("Неверная единица Pressure")
    if temperature_unit not in {"C","K"}: raise ValueError("Неверная единица температуры")
    if mode=="3":
        gas,unsupported=ask_manual_composition(); return gas,None,unsupported,pressure_unit,temperature_unit,"Ручной состав"
    if mode=="1":
        db=ROOT/"data"/"my_database.db"
        if not db.exists(): db=Path(input("Путь к SQLite базе HYSYS: ").strip().strip('"'))
        ids=available_scenarios(db)
        if not ids: raise ValueError("В базе нет таблиц Composition_N")
        sid=int(ask(f"Номер сценария из {ids[0]}–{ids[-1]}",ids[0],ids[0],ids[-1]))
        gas,reference,unsupported=load_sqlite(db,sid,pressure_unit,temperature_unit)
        return gas,reference,unsupported,pressure_unit,temperature_unit,f"HYSYS SQLite Composition_{sid}"
    folder=Path(input("Папка с CSV [data/CSV_export]: ").strip().strip('"') or ROOT/"data"/"CSV_export")
    sid=int(ask("Номер сценария",1,1))
    gas,reference,unsupported=load_csv(folder,sid,pressure_unit,temperature_unit)
    return gas,reference,unsupported,pressure_unit,temperature_unit,f"HYSYS CSV Composition_{sid}"


def build_component_parameters():
    return {k:{"Tc":v["Tc"],"Pc":v["Pc"],"omega":v["omega"]} for k,v in SUPPORTED_COMPONENTS.items()}


def calculate_curves(gas,pressures_Pa,cfg,tmin_K,tmax_K,methanol_levels):
    rows=[]
    components=build_component_parameters()
    for structure in ("sI","sII"):
        hyd=dict(cfg["hydrate"]); hyd["structure"]=structure
        for w in methanol_levels:
            for P in pressures_Pa:
                T=predict_hydrate_temperature(tmin_K,tmax_K,P,gas,components,cfg["binary_kij"],hyd,w)
                rows.append({"structure":structure,"methanol_wt_pct":w,"pressure_Pa":P,
                             "temperature_K":T,"temperature_C":T-273.15 if np.isfinite(T) else np.nan})
    return pd.DataFrame(rows)


def main():
    print("="*68+"\n CPA_CSMGem — переработанный исследовательский расчётный прототип\n"+"="*68)
    cfg=load_config()
    gas,reference,unsupported,pressure_unit,temperature_unit,label=choose_source()
    print("Состав (мольные доли):")
    for k,v in gas.items(): print(f"  {SUPPORTED_COMPONENTS[k]['canonical']}: {v:.8f}")
    if unsupported:
        names=", ".join(f"{n} ({v:g}%)" for n,v in unsupported)
        print("ПРЕДУПРЕЖДЕНИЕ: компоненты не поддерживаются и исключены: "+names)
    else:
        print("Неподдерживаемых компонентов нет.")

    tmin_c=float(ask("Минимальная температура поиска, °C",-50,-100,150))
    tmax_c=float(ask("Максимальная температура поиска, °C",40,-99,250))
    if tmax_c<=tmin_c: raise ValueError("Максимальная температура должна быть больше минимальной")
    raw=input("Концентрации MeOH через запятую, мас.% [0,10,20,30]: ").strip() or "0,10,20,30"
    levels=[]
    for item in raw.split(","):
        w=float(item.strip());
        if not 0<=w<100: raise ValueError("Концентрация MeOH должна быть в диапазоне [0,100)")
        levels.append(w)

    if reference is not None:
        pressures_Pa=np.linspace(reference.P_Pa.min(),reference.P_Pa.max(),int(ask("Количество точек кривой",35,5,200)))
    else:
        pmin=float(ask("Минимальное давление, МПа",1,0.01,100))
        pmax=float(ask("Максимальное давление, МПа",20,pmin,100))
        pressures_Pa=np.linspace(pmin*1e6,pmax*1e6,int(ask("Количество точек кривой",35,5,200)))

    calculated=calculate_curves(gas,pressures_Pa,cfg,tmin_c+273.15,tmax_c+273.15,levels)
    RESULTS.mkdir(parents=True,exist_ok=True)
    calculated.to_csv(RESULTS/"calculated_curves.csv",index=False,encoding="utf-8-sig")

    metric_rows=[]
    if reference is not None:
        reference.to_csv(RESULTS/"hysys_reference_curve.csv",index=False,encoding="utf-8-sig")
        calibration,validation=split_by_pressure(reference)
        for structure in ("sI","sII"):
            for w in sorted(calculated.methanol_wt_pct.unique()):
                p=calculated[(calculated.structure==structure)&(calculated.methanol_wt_pct==w)].dropna().sort_values("pressure_Pa")
                if len(p)<2: continue
                for split_name,split in (("calibration",calibration),("validation",validation),("all",reference)):
                    common=split.sort_values("P_Pa")
                    common=common[(common.P_Pa>=p.pressure_Pa.min())&(common.P_Pa<=p.pressure_Pa.max())]
                    if common.empty: continue
                    pred=np.interp(common.P_Pa,p.pressure_Pa,p.temperature_K)
                    m=metrics(common.T_reference_K,pred)
                    m.update({"structure":structure,"methanol_wt_pct":w,"dataset":split_name})
                    metric_rows.append(m)
        pd.DataFrame(metric_rows).to_csv(RESULTS/"hysys_comparison_metrics.csv",index=False,encoding="utf-8-sig")

    hydrate_plot(calculated[calculated.structure==cfg["hydrate"].get("structure","sI")],reference,RESULTS,label)

    p_work=float(ask("Рабочее давление, МПа",float(np.median(pressures_Pa))/1e6,0.01,100))*1e6
    tw=float(ask("Рабочая температура, °C",0,-100,250))+273.15
    cfg["optimizer"]["required_subcooling_K"]=float(ask("Запас по температуре, K",3,0,30))
    components=build_component_parameters()
    wopt=optimize_methanol(tw,p_work,gas,components,cfg["binary_kij"],cfg["hydrate"],cfg["optimizer"],tmin_c+273.15,tmax_c+273.15)

    effect=[]
    for w in np.linspace(0,cfg["optimizer"]["methanol_max_wt_pct"],21):
        T=predict_hydrate_temperature(tmin_c+273.15,tmax_c+273.15,p_work,gas,components,cfg["binary_kij"],cfg["hydrate"],w)
        effect.append({"methanol_wt_pct":w,"temperature_C":T-273.15 if np.isfinite(T) else np.nan})
    methanol_effect_plot(effect,RESULTS)

    dosage=[]
    for P in pressures_Pa:
        w=optimize_methanol(tw,P,gas,components,cfg["binary_kij"],cfg["hydrate"],cfg["optimizer"],tmin_c+273.15,tmax_c+273.15)
        dosage.append({"pressure_Pa":P,"methanol_wt_pct":w if np.isfinite(w) else np.nan})
    dosage_plot(dosage,RESULTS)

    summary={"status":"research_prototype","source_units":{"pressure":pressure_unit,"temperature":temperature_unit,"status":"INFERRED_NOT_CONFIRMED"},
             "composition":gas,"omitted_components":unsupported,"selected_structure":cfg["hydrate"].get("structure","sI"),
             "working_pressure_Pa":p_work,"working_temperature_K":tw,"safety_subcooling_K":cfg["optimizer"]["required_subcooling_K"],
             "required_methanol_wt_pct":None if not np.isfinite(wopt) else float(wopt),"files":{"calculated_curves":"calculated_curves.csv","plots":"results/*.png"}}
    (RESULTS/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    print("="*68)
    print("Расчёты завершены.")
    print("Результаты:",RESULTS.resolve())
    print("Минимальная дозировка:","не найдена" if not np.isfinite(wopt) else f"{wopt:.3f} мас.%")


if __name__=="__main__":
    try: main()
    except KeyboardInterrupt: print("Остановлено пользователем")
    except Exception as exc:
        print("ОШИБКА:",exc)
        raise
