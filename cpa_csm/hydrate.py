"""Hydrate equilibrium vdw–Platteeuw with sI/sII cages."""
from __future__ import annotations
import numpy as np
from scipy.optimize import brentq
from .constants import R_GAS
from .cpa import peng_robinson_fugacity, water_activity
from .structures import STRUCTURES


def hydrate_residual(T,P,gas,component_parameters,kij,hydrate_config,methanol_wt_pct):
    fug=peng_robinson_fugacity(T,P,gas,component_parameters,kij)
    structure=hydrate_config.get("structure","sI")
    if structure not in STRUCTURES: raise ValueError("structure must be sI or sII")
    st=STRUCTURES[structure]
    cavity_log=0.0
    for cage,count in (("small",st["small_cages"]),("large",st["large_cages"])):
        occupied=0.0
        for name,f in fug.items():
            p=hydrate_config.get("langmuir_kihara",{}).get(cage,{}).get(name)
            if p is None: continue
            # Direct Kihara/prefactor form C*f/(1+C*f); a T-independent prefactor
            # is retained only as an explicit data parameter.
            prefactor=float(p.get("prefactor",1e-10))
            epsilon=float(p["epsilon_K"]); sigma=float(p["sigma_A"]); core=float(p["core_radius_A"])
            C=prefactor*np.exp(epsilon/T)/(T**0.5)
            occupied+=C*f
        cavity_log+=count*np.log1p(occupied)
    Tr=float(hydrate_config["reference_temperature_K"])
    delta_mu0=float(hydrate_config["delta_mu0_J_per_mol"])
    delta_h=float(hydrate_config["delta_h_J_per_mol"])
    delta_cp=float(hydrate_config.get("delta_cp_J_per_mol_K",0.0))
    delta_mu=delta_mu0-delta_h*(T-Tr)/Tr+delta_cp*(T-Tr-T*np.log(T/Tr))
    aw=water_activity(methanol_wt_pct,T,hydrate_config)
    # Equilibrium convention: Δμ/RT - ln(a_w) - Σν ln(1+ΣC f)=0
    return delta_mu/(R_GAS*T)-np.log(aw)-cavity_log


def predict_hydrate_temperature(tmin,tmax,P,gas,components,kij,hydrate_config,methanol_wt_pct,guess=None,scan_points=241):
    if tmin>=tmax: raise ValueError("tmin must be below tmax")
    temps=np.linspace(tmin,tmax,int(scan_points)); vals=[]
    for T in temps:
        try: vals.append(hydrate_residual(T,P,gas,components,kij,hydrate_config,methanol_wt_pct))
        except Exception: vals.append(np.nan)
    roots=[]
    for i in range(len(vals)-1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]) and vals[i]*vals[i+1]<=0:
            try: roots.append(brentq(lambda T:hydrate_residual(T,P,gas,components,kij,hydrate_config,methanol_wt_pct),temps[i],temps[i+1]))
            except Exception: pass
    if not roots: return float("nan")
    if guess is None: guess=(tmin+tmax)/2
    return min(roots,key=lambda x:abs(x-guess))
