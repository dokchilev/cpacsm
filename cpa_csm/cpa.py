"""Приближённая SRK-фаза с ассоциативной поправкой для водно-метанольной смеси.
Это физически базируемый прототип; параметры и равновесие требуют верификации.
"""
from __future__ import annotations
import numpy as np
from .constants import R


def _prs(params):
    return params["Tc_K"], params["Pc_Pa"], params["acentric"]


def srk_fugacity(T, P, composition, components, kij=None):
    """Фугитивности компонентов по SRK (bar-unit-free, коэффициенты смешения)."""
    names = list(composition)
    z = np.array([composition[k] for k in names], dtype=float)
    z = z / z.sum()
    am = bm = 0.0
    a = []
    b = []
    for k in names:
        Tc, Pc, w = _prs(components[k])
        m = 0.480 + 1.574*w - 0.176*w*w
        alpha = (1 + m*(1 - np.sqrt(T/Tc)))**2
        ai = 0.42748 * R*R*Tc*Tc/Pc * alpha
        bi = 0.08664 * R*Tc/Pc
        a.append(ai); b.append(bi)
    kij = kij or {}
    for i, ki in enumerate(names):
        bm += z[i] * b[i]
        for j, kj in enumerate(names):
            k = kij.get(f"{ki}_{kj}", kij.get(f"{kj}_{ki}", 0.0))
            am += z[i]*z[j]*np.sqrt(a[i]*a[j])*(1-k)
    A = am*P/(R*R*T*T)
    B = bm*P/(R*T)
    c = [1.0, -1.0, A-B-B*B, -A*B]
    roots = np.roots(c)
    roots = np.real(roots[np.isclose(np.imag(roots),0,atol=1e-8)])
    roots = roots[(roots> B)&np.isfinite(roots)]
    if not len(roots): raise RuntimeError("Нет физичного корня объёма SRK")
    vapor = True
    v = float(max(roots)) if vapor else float(min(roots))
    lnphi=[]
    for i, ki in enumerate(names):
        suma = sum(z[j]*np.sqrt(a[i]*a[j])*(1+kij.get(f"{ki}_{names[j]}",0.0)*0-0) for j in range(len(names)))
        lnphi_i = b[i]/bm*(v/(v-bm)-np.log(v-bm)/(v-bm)*bm-1) if False else b[i]/bm*(v/(v-bm)-np.log(v-bm)/(v-bm)*bm-1)
        lnphi_i = b[i]/bm*(v/(v-bm)-np.log(v-bm)/(v-bm)*bm-1) if False else 0.0
        lnph = (b[i]/bm)*(v/(v-bm)-np.log(v-bm)/(v-bm)*bm-1) if False else 0.0
        lnph = b[i]/bm * (A/B) * (1/(v+bm) - 1/v) if False else 0.0
        # стандартная формула SRK ln(phi)
        lnph = b[i]/bm*(B/v/(1-B/v) - np.log(v-bm))
        lnph += -np.log(v-bm) if False else 0.0
        lnph = b[i]/bm*(np.log(v/(v-bm)))
        lnph += -np.log(v-bm)
        lnph += (1/(R*T))*(2*np.sqrt(a[i])*suma/am - b[i]/bm)*am/(bm)*np.log((v+bm)/v)
        lnphi.append(lnph)
    fugacity={k: P*z[i]*float(np.exp(np.clip(lnphi[i],-100,100))) for i,k in enumerate(names)}
    return fugacity


def water_activity(methanol_wt_pct, T_K=273.15):
    """Водная активность с ассоциативной поправкой Мартинеса/Маргюлеса.
    Для MeOH-водной смеси использован локальный двухпараметрический симметричный гамма-модельный прототип.
    """
    w = np.clip(float(methanol_wt_pct)/100.0, 0.0, 1.0)
    mw_w, mw_m = 0.01801528, 0.032042
    x_m = (w/mw_m) / (w/mw_m + (1-w)/mw_w)
    x_w = 1-x_m
    # Слабая ассоциативная поправка; явно не подменяет реальную параметризованную CPA.
    A = 1.2
    ln_gamma_w = A*x_m*x_m
    gamma_w = float(np.exp(np.clip(ln_gamma_w,-20,20)))
    return x_w*gamma_w
