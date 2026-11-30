"""Загрузчик 35 сценариев HYSYS SQLite для CPA_CSMGem.
Единицы MPa/°C/kg/h — гипотезы по данным, а не подтверждённые факты.
Исходные поля не перезаписываются; NUMBER_ID не используется как ключ сценария.
"""
from __future__ import annotations
import argparse, json, re, sqlite3
from pathlib import Path
import numpy as np
import pandas as pd

COMPONENTS = ["N2", "CO2", "C1", "C2", "C3", "iC4", "nC4", "iC5", "nC5", "C6", "C7", "C8"]
MW = {"N2":28.0134,"CO2":44.0095,"C1":16.043,"C2":30.070,"C3":44.097,"iC4":58.124,"nC4":58.124,"iC5":72.151,"nC5":72.151,"C6":86.178,"C7":100.205,"C8":114.232}
MAIN = re.compile(r"^Composition_(\d+)$")

def discover_scenarios(conn):
    names = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    ids = sorted(int(m.group(1)) for n in names if (m := MAIN.match(n)))
    if not ids: raise ValueError("Не найдены таблицы Composition_N")
    missing = [f"сценарий {i}: отсутствует {t}" for i in ids for t in (f"Composition_molar{i}", f"Composition_molar_flow{i}") if t not in names]
    if missing: raise ValueError("Неполные группы таблиц:\n" + "\n".join(missing))
    return ids

def one_row(conn, table):
    x = pd.read_sql_query(f'SELECT * FROM "{table}"', conn)
    if len(x) != 1: raise ValueError(f"{table}: ожидалась 1 строка, получено {len(x)}")
    return x.iloc[0]

def load_scenario(conn, sid, pressure_unit="MPa", temperature_unit="C", flow_unit="kg/h"):
    df = pd.read_sql_query(f'SELECT * FROM "Composition_{sid}"', conn)
    if df.empty: raise ValueError(f"Composition_{sid} пустая")
    mol = one_row(conn, f"Composition_molar{sid}")
    flw = one_row(conn, f"Composition_molar_flow{sid}")
    missing = [c for c in COMPONENTS if c not in mol.index or c not in flw.index]
    if missing: raise ValueError(f"Сценарий {sid}: отсутствуют компоненты {missing}")
    pct = pd.to_numeric(mol[COMPONENTS], errors="coerce")
    if pct.isna().any() or (pct < 0).any(): raise ValueError(f"Composition_molar{sid}: NaN/отрицательные доли")
    total_pct = float(pct.sum())
    if not 98 <= total_pct <= 102: raise ValueError(f"Composition_molar{sid}: сумма {total_pct:.6f}%, ожидалось около 100%")
    df.insert(0, "scenario_id", sid)
    df["molar_NUMBER_ID"] = mol.get("NUMBER_ID", np.nan)
    df["molar_flow_NUMBER_ID"] = flw.get("NUMBER_ID", np.nan)
    df["gas_composition_sum_pct"] = total_pct
    for c in COMPONENTS:
        raw_flow = float(flw[c])
        df[f"x_{c}_mol_pct"] = float(mol[c])
        df[f"y_{c}_mol_frac"] = float(mol[c]) / total_pct
        df[f"component_flow_{c}_raw"] = raw_flow
        df[f"component_flow_{c}_kmol_h_assumed"] = raw_flow / MW[c] if flow_unit == "kg/h" else np.nan
    gas_flow_total = float(pd.to_numeric(flw[COMPONENTS]).sum())
    df["gas_flow_total_raw"] = gas_flow_total
    df["gas_flow_total_kg_h_assumed"] = gas_flow_total if flow_unit == "kg/h" else np.nan
    df["gas_flow_total_kmol_h_assumed"] = sum(float(flw[c])/MW[c] for c in COMPONENTS) if flow_unit == "kg/h" else np.nan
    if pressure_unit not in {"MPa", "bar", "kPa"}: raise ValueError("pressure_unit: MPa/bar/kPa")
    df["pressure_Pa_assumed"] = pd.to_numeric(df["Pressure"]) * {"MPa":1e6,"bar":1e5,"kPa":1e3}[pressure_unit]
    if temperature_unit not in {"C", "K"}: raise ValueError("temperature_unit: C/K")
    offset = 273.15 if temperature_unit == "C" else 0.0
    df["temperature_K_assumed"] = pd.to_numeric(df["Temperature"]) + offset
    df["hydrate_reference_K_assumed"] = pd.to_numeric(df["GIDRAT_Temperature"]) + offset
    if flow_unit == "kg/h":
        df["water_flow_kg_h_assumed"] = pd.to_numeric(df["WATER_FLOW"])
        df["methanol_flow_kg_h_assumed"] = pd.to_numeric(df["METHANOL_FLOW"])
        den = df["water_flow_kg_h_assumed"] + df["methanol_flow_kg_h_assumed"]
        df["methanol_mass_fraction_assumed"] = np.where(den > 0, df["methanol_flow_kg_h_assumed"]/den, np.nan)
        df["methanol_wt_pct_assumed"] = 100*df["methanol_mass_fraction_assumed"]
    else:
        for c in ["water_flow_kg_h_assumed","methanol_flow_kg_h_assumed","methanol_mass_fraction_assumed","methanol_wt_pct_assumed"]: df[c] = np.nan
    df["KOEFICIENT_A_raw"] = pd.to_numeric(df["KOEFICIENT_A"], errors="coerce")
    df["KOEFICIENT_B_raw"] = pd.to_numeric(df["KOEFICIENT_B"], errors="coerce")
    df["units_assumption"] = f"pressure={pressure_unit};temperature={temperature_unit};flow={flow_unit}"
    df["units_status"] = "INFERRED_NOT_CONFIRMED"
    return df

def load_all_scenarios(db_path, scenarios=None, pressure_unit="MPa", temperature_unit="C", flow_unit="kg/h"):
    with sqlite3.connect(str(db_path)) as conn:
        available = discover_scenarios(conn)
        selected = available if scenarios is None else list(scenarios)
        unknown = sorted(set(selected)-set(available))
        if unknown: raise ValueError(f"Не найдены сценарии: {unknown}")
        frames = [load_scenario(conn, sid, pressure_unit, temperature_unit, flow_unit) for sid in selected]
    return pd.concat(frames, ignore_index=True)

def scenario_summary(df):
    rows=[]
    for sid,g in df.groupby("scenario_id", sort=True):
        rows.append({"scenario_id":int(sid),"rows":len(g),"pressure_min_raw":g.Pressure.min(),"pressure_max_raw":g.Pressure.max(),"temperature_min_raw":g.Temperature.min(),"temperature_max_raw":g.Temperature.max(),"water_flow_values_raw":";".join(map(str,sorted(g.WATER_FLOW.dropna().unique()))),"methanol_flow_min_raw":g.METHANOL_FLOW.min(),"methanol_flow_max_raw":g.METHANOL_FLOW.max(),"gas_composition_sum_pct":g.gas_composition_sum_pct.iloc[0],"gas_flow_total_raw":g.gas_flow_total_raw.iloc[0],"gas_flow_total_kmol_h_assumed":g.gas_flow_total_kmol_h_assumed.iloc[0],"units_status":"INFERRED_NOT_CONFIRMED"})
    return pd.DataFrame(rows)

def main():
    ap=argparse.ArgumentParser(description="Объединение HYSYS SQLite сценариев")
    ap.add_argument("--db",required=True); ap.add_argument("--out",default="processed")
    ap.add_argument("--scenarios",default=None,help="Например 1,2,10; по умолчанию все")
    ap.add_argument("--pressure-unit",choices=["MPa","bar","kPa"],default="MPa")
    ap.add_argument("--temperature-unit",choices=["C","K"],default="C")
    ap.add_argument("--flow-unit",choices=["kg/h","unknown"],default="kg/h")
    ap.add_argument("--csv",action="store_true",help="Дополнительно экспортировать полный CSV")
    a=ap.parse_args(); selected=[int(x) for x in a.scenarios.split(",")] if a.scenarios else None
    df=load_all_scenarios(a.db,selected,a.pressure_unit,a.temperature_unit,a.flow_unit)
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    dbout=out/"cpa_csmgem_dataset.sqlite"
    with sqlite3.connect(dbout) as conn:
        df.to_sql("observations",conn,if_exists="replace",index=False,chunksize=5000)
        scenario_summary(df).to_sql("scenario_summary",conn,if_exists="replace",index=False)
        conn.execute("CREATE INDEX IF NOT EXISTS idx_obs_scenario ON observations(scenario_id)")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_obs_pressure ON observations(pressure_Pa_assumed)")
    scenario_summary(df).to_csv(out/"scenario_summary.csv",index=False,encoding="utf-8-sig")
    if a.csv: df.to_csv(out/"observations_all.csv",index=False,encoding="utf-8-sig")
    report={"source_db":str(Path(a.db).resolve()),"scenario_count":int(df.scenario_id.nunique()),"row_count":int(len(df)),"rows_by_scenario":{str(k):int(v) for k,v in df.groupby("scenario_id").size().items()},"components":COMPONENTS,"unit_assumptions":{"pressure":a.pressure_unit,"temperature":a.temperature_unit,"flows":a.flow_unit,"status":"INFERRED_NOT_CONFIRMED"},"rules":["Composition_N + Composition_molarN + Composition_molar_flowN объединены по номеру сценария N.","NUMBER_ID не используется как межтабличный ключ.","Исходные значения сохранены.","KOEFICIENT_A/B не интерпретируются.","Все производные единицы помечены assumed."]}
    (out/"import_report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps({"database":str(dbout.resolve()),"rows":len(df),"scenarios":int(df.scenario_id.nunique()),"summary":str((out/"scenario_summary.csv").resolve())},ensure_ascii=False,indent=2))
if __name__=="__main__": main()
