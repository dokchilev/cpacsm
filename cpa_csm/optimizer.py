"""Подбор дозировки метанола и вспомогательные расчёты."""
from __future__ import annotations
import numpy as np
from .hydrate import predict_hydrate_temperature


def optimize_methanol(working_T, P, gas, components, kij, hydrate_cfg, optimizer, tmin, tmax):
    subcool = float(optimizer.get("required_subcooling_K", 3.0))
    target_T = working_T-subcool
    lo = float(optimizer.get("methanol_min_wt_pct", 0.0))
    hi = float(optimizer.get("methanol_max_wt_pct", 80.0))
    n = int(optimizer.get("root_scan_points",81))

    def hydrate_at(w):
        return predict_hydrate_temperature(tmin,tmax,target_T,P,gas,components,kij,hydrate_cfg,float(w),n)

    # Безопасно только если равновесная температура при заданной дозе ниже целевой.
    def safe(w):
        th = hydrate_at(w)
        return np.isfinite(th) and th <= target_T + 1e-5

    if safe(lo):
        return lo
    if not safe(hi):
        return float("nan")
    a,b=lo,hi
    for _ in range(50):
        m=(a+b)/2
        if safe(m): b=m
        else: a=m
    return float(b)
