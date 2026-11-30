"""Быстрая проверка структуры проекта, БД, CSV и расчётного ядра."""
from pathlib import Path
import sqlite3
import json
import pandas as pd
from cpa_csm.optimizer import predict_hydrate_temperature

ROOT=Path(__file__).resolve().parent
cfg=json.loads((ROOT/'config.json').read_text(encoding='utf-8'))
db=ROOT/'data'/'my_database.db'
assert db.exists(), 'Не найдена встроенная БД'
with sqlite3.connect(db) as con:
    n=con.execute("SELECT count(*) FROM sqlite_master WHERE type='table' AND name GLOB 'Composition_[0-9]*'").fetchone()[0]
assert n==35, f'Ожидалось 35 сценариев, найдено {n}'
assert (ROOT/'data'/'CSV_export'/'Composition_1.csv').exists()
assert (ROOT/'data'/'CSV_export'/'Composition_molar1.csv').exists()
# Smoke-test корня гидратного равновесия для состава из сценария 1 (поддерживаемая часть).
gas={'n2':0.00575,'co2':0.00749,'ch4':0.91929,'c2h6':0.04587,'c3h8':0.02160}
s=sum(gas.values()); gas={k:v/s for k,v in gas.items()}
t=predict_hydrate_temperature(243.15,313.15,273.15,5e6,gas,cfg['components'],cfg['binary_kij'],cfg['hydrate'],0)
assert pd.notna(t), 'Расчётное ядро не вернуло температуру равновесия в тестовом диапазоне'
print('OK: config, SQLite (35 сценариев), HYSYS CSV и smoke-test расчёта.')
print(f'Тестовая температура гидратообразования: {t-273.15:.2f} °C при 5 MPa (не является валидацией модели).')
