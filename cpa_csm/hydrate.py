"""Расчёт гидратного равновесия vdW–Platteeuw."""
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
    fp = hydrate_cfg
    cavity_log = 0.0
    from .structures import STRUCTURES
    st = STRUCTURES[structure]
    cfg_cages = {"small": st["small_cages"], "large": st["large_cages"]}
    guest_present = hydrate_cfg.get("guest_components", list(gas))
    for cage, nu in cfg_cages.items():
        q = 0.0
        for c in gas:
            if c not in guest_present:
                continue
            try:
                C = langmuir_from_config(T, cage, c, hydrate_cfg)
            except KeyError:
                continue
            q += C * fug[c]
        cavity_log += nu*np.log1p(q)
    delta_mu0 = float(hydrate_cfg["delta_mu0_J_per_mol"])
    dh = float(hydrate_cfg["delta_h_J_per_mol"])
    dcp = float(hydrate_cfg["delta_cp_J_per_mol_K"])
    Tr = float(hydrate_cfg["reference_temperature_K"])
    delta_mu = delta_mu0 - dh*(T-Tr)/Tr + dcp*(T-Tr-T*np.log(T/Tr))
    aw = water_activity(methanol_wt_pct, T)
    return float(delta_mu/(R*T) - np.log(aw) - cavity_log)


def predict_hydrate_temperature(tmin, tmax, guess, P, gas, components, kij, hydrate_cfg, methanol_wt_pct, scan_points=81):
    temps = np.linspace(float(tmin), float(tmax), int(scan_points))
    vals=[]
    for T in temps:
        try: vals.append(hydrate_residual(T,P,gas,components,kij,hydrate_cfg,methanol_wt_pct))
        except Exception: vals.append(np.nan)
    vals=np.array(vals)
    for i in range(len(vals)-1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]) and vals[i]*vals[i+1] <= 0:
            try:
                return float(brentq(lambda T: hydrate_residual(T,P,gas,components,kij,hydrate_cfg,methanol_wt_pct),temps[i],temps[i+1],xtol=1e-8))
            except Exception:
                pass
    return float("nan")
