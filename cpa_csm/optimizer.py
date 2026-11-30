"""Подбор дозировки метанола с двоичным поиском и проверкой пригодности."""
from __future__ import annotations
import numpy as np
from .hydrate import predict_hydrate_temperature


def optimize_methanol(working_T, P, gas, components, kij, hydrate_cfg, optimizer,
                     tmin, tmax):
    subcool = float(optimizer.get("required_subcooling_K", 3.0))
    target_T = working_T-subcool
    lo = float(optimizer.get("methanol_min_wt_pct", 0.0))
    hi = float(optimizer.get("methanol_max_wt_pct", 80.0))
    n = int(optimizer.get("root_scan_points", 81))

    def hydrate_at(w):
        return predict_hydrate_temperature(tmin, tmax, target_T, P, gas,
                                           components, kij, hydrate_cfg, float(w), n)

    def safe(w):
        th = hydrate_at(w)
        # Опасно, если равновесная температура выше/совпадает с целевой.
        return np.isfinite(th) and th <= target_T

    if safe(lo):
        return lo
    if not safe(hi):
        return float("nan")

    lo_safe = lo
    hi_safe = hi
    for _ in range(60):
        mid = (lo_safe+hi_safe)/2
        if safe(mid):
            hi_safe = mid
        else:
            lo_safe = mid
    if not safe(hi_safe):
        return float("nan")
    return float(hi_safe)
