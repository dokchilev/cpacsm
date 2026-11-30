"""Peng-Robinson fugacity and water/methanol activity placeholder.
The CPA association correction is implemented explicitly as a small configurable
association term rather than hidden in the gas EOS. Status is never inferred to
be validated.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import brentq
from .constants import R_GAS


def peng_robinson_fugacity(T, P, composition, components, kij=None):
    names=list(composition)
    z=np.array([float(composition[n]) for n in names],float)
    z/=z.sum()
    a=np.zeros(len(names)); b=np.zeros(len(names)); alpha=np.zeros(len(names))
    for i,n in enumerate(names):
        p=components[n]
        kappa=0.37464+1.54226*p["omega"]-0.26992*p["omega"]**2
        alpha[i]=(1+kappa*(1-np.sqrt(T/p["Tc"])))**2
        a[i]=0.45724*R_GAS**2*p["Tc"]**2/p["Pc"]*alpha[i]
        b[i]=0.07780*R_GAS*p["Tc"]/p["Pc"]
    kij=kij or {}; am=0.0; bm=float(z@b)
    for i,n in enumerate(names):
        for j,m in enumerate(names):
            k=kij.get(f"{n}-{m}",kij.get(f"{m}-{n}",0.0))
            am+=z[i]*z[j]*np.sqrt(a[i]*a[j])*(1-k)
    A=am*P/(R_GAS**2*T**2); B=bm*P/(R_GAS*T)
    coeff=[1,-(1-B),A-3*B**2-2*B,-(A*B-B**2-B**3)]
    roots=np.roots(coeff); real=sorted([float(r.real) for r in roots if abs(r.imag)<1e-8 and r.real>0])
    if not real: raise RuntimeError("Нет физичного корня уравнения состояния")
    Z=max(real)
    lnphi=np.zeros(len(names))
    for i,n in enumerate(names):
        suma=sum(z[j]*np.sqrt(a[i]*a[j])*(1-kij.get(f"{n}-{names[j]}",kij.get(f"{names[j]}-{n}",0.0))) for j in range(len(names)))
        lnphi[i]=b[i]/bm*(Z-1)-np.log(Z-B)-A/(2*np.sqrt(2)*B)*(2*suma/am-b[i]/bm)*np.log((Z+(1+np.sqrt(2))*B)/(Z+(1-np.sqrt(2))*B))
    return {n:P*z[i]*float(np.exp(np.clip(lnphi[i],-700,700))) for i,n in enumerate(names)}


def water_activity(methanol_wt_pct, temperature_K, config=None):
    """CPA-inspired water activity for screening, not a certified CPA package."""
    w=float(np.clip(methanol_wt_pct/100.0,0,0.99)); mw_w=0.01801528; mw_m=0.03204
    x_m=(w/mw_m)/(w/mw_m+(1-w)/mw_w); x_w=1-x_m
    association=config.get("association",{}) if config else {}
    A=float(association.get("water_methanol_parameter",1.35))
    temperature_scale=float(association.get("temperature_exponent",0.0))
    A=A*(temperature_K/273.15)**temperature_scale
    gamma_w=float(np.exp(np.clip(-A*x_m*x_m, -20, 0)))
    return float(np.clip(x_w*gamma_w,1e-12,1.0))
