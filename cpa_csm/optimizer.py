from __future__ import annotations
import numpy as np
from .hydrate import predict_hydrate_temperature


def optimize_methanol(working_temperature_K, pressure_Pa, gas, components, kij,
                      hydrate_config, optimizer_config, tmin_K, tmax_K):
    subcool=float(optimizer_config.get("required_subcooling_K",3.0))
    target=working_temperature_K-subcool
    lo=float(optimizer_config.get("methanol_min_wt_pct",0.0))
    hi=float(optimizer_config.get("methanol_max_wt_pct",50.0))
    scan=int(optimizer_config.get("root_scan_points",241))

    def condition(w):
        equilibrium=predict_hydrate_temperature(tmin_K,tmax_K,pressure_Pa,gas,components,kij,
                                                hydrate_config,float(w),target,scan)
        return np.isfinite(equilibrium) and equilibrium<=target

    if condition(lo): return lo
    if not condition(hi): return float("nan")
    a,b=lo,hi
    for _ in range(60):
        mid=(a+b)/2
        if condition(mid): b=mid
        else: a=mid
    return b
