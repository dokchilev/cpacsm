import json
from pathlib import Path
import pandas as pd
import numpy as np

COMPONENTS = ["N2", "CO2", "C1", "C2", "C3", "iC4", "nC4", "iC5", "nC5", "C6", "C7", "C8"]
COMP_MAP = {"C1": "ch4", "C2": "c2h6", "C3": "c3h8", "CO2": "co2", "N2": "n2"}


def load_config(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def validate_config(cfg):
    if cfg.get("parameters_status") == "PARAMETERS_REQUIRED":
        raise ValueError("config.json: параметры CPA не заполнены")
    for name, p in cfg["components"].items():
        for key in ("Tc_K", "Pc_Pa", "acentric"):
            if p.get(key) is None:
                raise ValueError(f"Missing {key} for {name}")
    h = cfg["hydrate"]
    for k in ("delta_mu0_J_per_mol", "delta_h_J_per_mol"):
        if h.get(k) is None:
            raise ValueError(f"Missing hydrate parameter {k}")


def load_scenario_from_csv(csv_dir, scenario_num):
    """
    Загружает сценарий из CSV_export:
    - Composition_N.csv (P, T, WATER_FLOW, METHANOL_FLOW, GIDRAT_Temperature)
    - Composition_molarN.csv (мольный состав в %)
    Возвращает DataFrame с единым форматом.
    """
    csv_dir = Path(csv_dir)
    comp_file = csv_dir / f"Composition_{scenario_num}.csv"
    molar_file = csv_dir / f"Composition_molar{scenario_num}.csv"

    if not comp_file.exists():
        raise FileNotFoundError(f"Нет файла: {comp_file}")

    df = pd.read_csv(comp_file)
    molar_df = pd.read_csv(molar_file) if molar_file.exists() else None

    # Берем уникальный состав газа (обычно одна строка на сценарий)
    if molar_df is not None and not molar_df.empty:
        row_molar = molar_df.iloc[0]
        gas_composition = {}
        for comp in COMPONENTS:
            if comp in row_molar.index:
                val = row_molar[comp]
                if pd.notna(val) and val > 0:
                    # Перевод процентов в доли
                    gas_composition[COMP_MAP.get(comp, comp.lower())] = float(val) / 100.0

        # Нормализация
        total = sum(gas_composition.values())
        if total > 0:
            gas_composition = {k: v / total for k, v in gas_composition.items()}
    else:
        gas_composition = {"ch4": 1.0}

    # Добавляем состав в основной DataFrame
    for comp, y in gas_composition.items():
        df[f"y_{comp}"] = y

    # Преобразование единиц
    df["pressure_Pa"] = df["Pressure"] * 1e6  # МПа -> Па
    df["temperature_K"] = df["Temperature"] + 273.15  # °C -> K
    df["T_hydrate_exp_K"] = df["GIDRAT_Temperature"] + 273.15

    # Массовая доля метанола (если есть расход, нужно пересчитать)
    # Пока берем 0, если не задано явно
    if "METHANOL_WT_PCT" in df.columns:
        df["methanol_wt_pct"] = df["METHANOL_WT_PCT"]
    else:
        df["methanol_wt_pct"] = 0.0

    df["case_id"] = f"S{scenario_num}_" + df["NUMBER_ID"].astype(str)
    df["gas_type"] = f"scenario_{scenario_num}"
    df["water_wt_pct"] = 100.0  # Заглушка

    return df, gas_composition


def load_all_scenarios(csv_dir, scenarios=None):
    """Загрузка нескольких сценариев"""
    csv_dir = Path(csv_dir)
    if scenarios is None:
        # Автоопределение доступных сценариев
        scenarios = sorted(set(
            int(p.stem.split("_")[1])
            for p in csv_dir.glob("Composition_*.csv")
            if "_molar" not in p.stem and "_flow" not in p.stem
        ))

    all_dfs = []
    for n in scenarios:
        try:
            df, _ = load_scenario_from_csv(csv_dir, n)
            all_dfs.append(df)
        except Exception as e:
            print(f"Warning: сценарий {n} пропущен: {e}")

    if not all_dfs:
        raise ValueError("Не удалось загрузить ни один сценарий")

    return pd.concat(all_dfs, ignore_index=True)


def load_csv(path):
    """Стандартный загрузчик для input.csv (оставлен для совместимости)"""
    df = pd.read_csv(path)
    required = ["case_id", "gas_type", "temperature_K", "pressure_Pa", "methanol_wt_pct", "water_wt_pct"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"CSV missing columns: {missing}")
    if df.case_id.duplicated().any():
        raise ValueError("case_id must be unique")
    return df