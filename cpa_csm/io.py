"""Load HYSYS composition and reference tables from SQLite or paired CSV."""
from __future__ import annotations
from pathlib import Path
import sqlite3
import pandas as pd
from .constants import SUPPORTED_COMPONENTS, normalize_component_name


def normalize_composition(row):
    gas={}; unsupported=[]
    for column,value in row.items():
        if column in ("NUMBER_ID",None) or pd.isna(value): continue
        try: amount=float(value)
        except (TypeError,ValueError): continue
        if amount<=0: continue
        name=normalize_component_name(str(column))
        if name in SUPPORTED_COMPONENTS:
            gas[name]=gas.get(name,0.0)+(amount/100.0 if amount>1.5 else amount)
        else:
            unsupported.append((str(column),amount))
    if not gas: raise ValueError("No supported gas components were found")
    total=sum(gas.values())
    if not 0.98<=total<=1.02:
        gas={k:v/total for k,v in gas.items()}
    elif abs(total-1)>1e-10:
        gas={k:v/total for k,v in gas.items()}
    return gas,unsupported


def load_sqlite(db_path,scenario_id,pressure_unit="MPa",temperature_unit="C"):
    with sqlite3.connect(str(db_path)) as con:
        composition=pd.read_sql_query(f'SELECT * FROM "Composition_{scenario_id}"',con)
        molar=pd.read_sql_query(f'SELECT * FROM "Composition_molar{scenario_id}"',con)
    if composition.empty or molar.empty: raise ValueError("Empty HYSYS SQLite scenario")
    gas,unsupported=normalize_composition(molar.iloc[0])
    composition["P_Pa"]=pd.to_numeric(composition["Pressure"],errors="coerce")*({"MPa":1e6,"bar":1e5,"kPa":1e3}[pressure_unit])
    composition["T_reference_C"]=(pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce") if temperature_unit=="C" else pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce")-273.15)
    composition["T_reference_K"]=(pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce")+273.15 if temperature_unit=="C" else pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce"))
    composition=composition.dropna(subset=["P_Pa","T_reference_K"])
    return gas,composition,unsupported


def load_csv(folder,scenario_id,pressure_unit="MPa",temperature_unit="C"):
    folder=Path(folder)
    composition_file=folder/f"Composition_{scenario_id}.csv"
    molar_file=folder/f"Composition_molar{scenario_id}.csv"
    if not composition_file.exists() or not molar_file.exists(): raise FileNotFoundError("Required pair Composition_N.csv and Composition_molarN.csv was not found")
    composition=pd.read_csv(composition_file,encoding="utf-8-sig")
    molar=pd.read_csv(molar_file,encoding="utf-8-sig")
    if composition.empty or molar.empty: raise ValueError("Empty HYSYS CSV scenario")
    gas,unsupported=normalize_composition(molar.iloc[0])
    composition["P_Pa"]=pd.to_numeric(composition["Pressure"],errors="coerce")*({"MPa":1e6,"bar":1e5,"kPa":1e3}[pressure_unit])
    composition["T_reference_C"]=(pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce") if temperature_unit=="C" else pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce")-273.15)
    composition["T_reference_K"]=(pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce")+273.15 if temperature_unit=="C" else pd.to_numeric(composition["GIDRAT_Temperature"],errors="coerce"))
    composition=composition.dropna(subset=["P_Pa","T_reference_K"])
    return gas,composition,unsupported


def available_scenarios(db_path):
    with sqlite3.connect(str(db_path)) as con:
        names=[r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")]
    ids=sorted(int(n.split("_")[1]) for n in names if n.startswith("Composition_") and n.split("_")[-1].isdigit())
    return ids
