"""Расчёт гидратного равновесия vdW–Platteeuw для структур sI и sII."""
from __future__ import annotations
import numpy as np
from scipy.optimize import brentq
from .constants import R
from .cpa import srk_fugacity, water_activity
from .langmuir import langmuir_from_config


def hydrate_residual(T, P, gas, components, kij, hydrate_cfg, methanol_wt_pct):
    fug = srk_fugacity(T, P, gas, components, kij)
    structure = hydrate_cfg.get("structure", "sI")
    if structure not in ("sI", "sII"):
        raise ValueError("Поддерживаются только структуры sI и sII")
    from .structures import STRUCTURES
    st = STRUCTURES[structure]

    # Заполнение полостей по уравнению vdW–Platteeuw.
    # Нормированные доли полостей используются для структуры решётки.
    cage_ratios = {"small": st["small_cages"], "large": st["large_cages"]}
    cavity_log = 0.0
    guest_present = set(hydrate_cfg.get("guest_components", list(gas)))
    for cage, nu in cage_ratios.items():
        q = 0.0
        for component in gas:
            if component not in guest_present:
                continue
            try:
                C = langmuir_from_config(T, cage, component, hydrate_cfg)
            except (KeyError, TypeError):
                continue
            q += C*fug[component]
        if q >= 0:
            cavity_log += nu*np.log1p(q)

    delta_mu0 = float(hydrate_cfg["delta_mu0_J_per_mol"])
    dh = float(hydrate_cfg["delta_h_J_per_mol"])
    dcp = float(hydrate_cfg["delta_cp_J_per_mol_K"])
    Tr = float(hydrate_cfg["reference_temperature_K"])

    # Классический интеграл для разности химического потенциала.
    delta_mu = delta_mu0
    delta_mu += dh*(1/Tr - 1/T)*R*T  # частичная эквивалентная форма
    delta_mu += dcp*((T-Tr)-T*np.log(T/Tr))

    aw = water_activity(methanol_wt_pct, T)
    return float(delta_mu/(R*T)-np.log(aw)-cavity_log)


def predict_hydrate_temperature(tmin, tmax, guess, P, gas, components, kij,
                                hydrate_cfg, methanol_wt_pct, scan_points=81):
    temps = np.linspace(float(tmin), float(tmax), int(scan_points))
    vals = np.empty(len(temps), dtype=float)
    for i, T in enumerate(temps):
        try:
            vals[i] = hydrate_residual(T, P, gas, components, kij, hydrate_cfg, methanol_wt_pct)
        except Exception:
            vals[i] = np.nan

    candidates = []
    for i in range(len(vals)-1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]) and vals[i]*vals[i+1] <= 0:
            try:
                root = brentq(lambda T: hydrate_residual(T, P, gas, components, kij,
                                                         hydrate_cfg, methanol_wt_pct),
                              temps[i], temps[i+1], xtol=1e-8)
                candidates.append(root)
            except Exception:
                pass
    if not candidates:
        return float("nan")

    # Для нескольких корней выбрать наиболее близкий к переданной температурной точке.
    return float(candidates[int(np.argmin([abs(T-guess) for T in candidates]))])
