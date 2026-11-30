
"""Composition helpers and CPA activity/fugacity calculations."""
import numpy as np
from cpa_csm.cpa import calculate_fugacities

MW = {
    "ch4":16.043, "c2h6":30.070, "c3h8":44.097,
    "co2":44.010, "n2":28.014, "h2o":18.01528, "methanol":32.04186
}

def normalize(values, label):
    a=np.asarray(values,dtype=float)
    if np.any(a<0) or a.sum()<=0: raise ValueError(f"Invalid {label} composition")
    return a/a.sum()

def gas_composition(row):
    keys=[k for k in row.index if k.startswith("y_")]
    names=[k[2:] for k in keys]
    vals=normalize([row[k] for k in keys],"gas")
    return dict(zip(names,vals))

def aqueous_mole_fractions(methanol_wt_pct, water_wt_pct):
    w_me=float(methanol_wt_pct)/100.0
    w_w=float(water_wt_pct)/100.0
    if abs(w_me+w_w-1.0)>1e-4:
        raise ValueError("methanol_wt_pct + water_wt_pct must equal 100 for the aqueous phase")
    n_me=w_me/MW["methanol"]; n_w=w_w/MW["h2o"]
    s=n_me+n_w
    return {"methanol":n_me/s,"h2o":n_w/s}

def water_activity_from_cpa(T,P,aq_x,components,kij):
    names=["h2o","methanol"]
    x=np.array([aq_x["h2o"],aq_x["methanol"]])
    raise NotImplementedError("Liquid CPA activity requires a validated liquid-reference implementation; do not substitute gas fugacity coefficients.")
