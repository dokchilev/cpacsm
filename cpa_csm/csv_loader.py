"""Загрузка HYSYS CSV и файла сценария."""
from __future__ import annotations
from pathlib import Path
import pandas as np
import sqlite3
import pandas as pd

CANONICAL = {
    "n2":"N2", "nitrogen":"N2", "co2":"CO2", "ch4":"C1", "methane":"C1",
    "c1":"C1", "ethane":"C2", "c2":"C2", "propane":"C3", "c3":"C3",
    "ic4":"iC4", "nc4":"nC4", "ic5":"iC5", "nc5":"nC5", "c6":"C6", "c7":"C7", "c8":"C8",
}
KEYS={v.lower():k for k,v in {"n2":"n2","co2":"co2","c1":"ch4","c2":"c2h6","c3":"c3h8","ic4":"ic4","nc4":"nc4","ic5":"ic5","nc5":"nc5","c6":"c6","c7":"c7","c8":"c8"}.items()}


def load_hysys_csv(folder, sid):
    folder=Path(folder)
    comp=folder/f"Composition_{sid}.csv"
    mol=folder/f"Composition_molar{sid}.csv"
    if not comp.exists() or not mol.exists():
        raise FileNotFoundError("Не найдены Composition_N.csv и Composition_molarN.csv")
    df=pd.read_csv(comp,encoding="utf-8-sig")
    md=pd.read_csv(mol,encoding="utf-8-sig")
    if df.empty or md.empty: raise ValueError("CSV-файл пуст")
    row=md.iloc[0]
    gas={}; omitted={}
    for col in md.columns:
        if col.upper()=="NUMBER_ID" or pd.isna(row[col]): continue
        val=float(row[col]); norm=val/100.0 if val>1.0 else val
        name=str(col).lower().replace("-","").replace(" ","")
        key=KEYS.get(name)
        if key is None:
            if name in ("n2","co2","ch4","c1","c2","c3","ic4","nc4","ic5","nc5","c6","c7","c8"):
                key=name if name not in ("c1","c2","c3") else {"c1":"ch4","c2":"c2h6","c3":"c3h8"}[name]
        if key:
            gas[key]=gas.get(key,0.0)+norm
        else: omitted[str(col)]=val
    if not gas: raise ValueError("Состав не содержит распознаваемых компонентов")
    total=sum(gas.values()); gas={k:v/total for k,v in gas.items()}
    df["P_MPa"] = pd.to_numeric(df["Pressure"],errors="coerce")
    df["T_hysys_C"] = pd.to_numeric(df["GIDRAT_Temperature"],errors="coerce")
    df=df.dropna(subset=["P_MPa","T_hysys_C"])
    return gas,df,omitted


def load_hysys_sqlite(db, sid):
    with sqlite3.connect(str(db)) as con:
        df=pd.read_sql_query(f'SELECT * FROM "Composition_{sid}"',con)
        md=pd.read_sql_query(f'SELECT * FROM "Composition_molar{sid}"',con)
    if df.empty or md.empty: raise ValueError("Сценарий пуст")
    row=md.iloc[0]; gas={}; omitted={}
    aliases={"C1":"ch4","C2":"c2h6","C3":"c3h8","N2":"n2","CO2":"co2","iC4":"ic4","nC4":"nc4","iC5":"ic5","nC5":"nc5","C6":"c6","C7":"c7","C8":"c8"}
    supported={"ch4","c2h6","c3h8","n2","co2"}
    for col in md.columns:
        if col=="NUMBER_ID" or pd.isna(row[col]): continue
        val=float(row[col]); key=aliases.get(str(col),str(col).lower())
        if key in supported:
            gas[key]=gas.get(key,0.0)+(val/100.0 if val>1 else val)
        elif key in aliases.values(): omitted[str(col)]=val
        else: omitted[str(col)]=val
    if not gas: raise ValueError("Нет поддерживаемых компонентов")
    total=sum(gas.values()); gas={k:v/total for k,v in gas.items()}
    df["P_MPa"] = pd.to_numeric(df["Pressure"],errors="coerce")
    df["T_hysys_C"] = pd.to_numeric(df["GIDRAT_Temperature"],errors="coerce")
    df=df.dropna(subset=["P_MPa","T_hysys_C"])
    return gas,df,omitted
