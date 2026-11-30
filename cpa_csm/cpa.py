"""Расчёт свойств газовой и водно-метанольной фаз.

В текущей реализации гидратная газовая фаза рассчитывается классическим SRK;
это сохраняет модульность, но не является полноценной CPA-EoS.
"""
from __future__ import annotations
import numpy as np
from .constants import R


def _critical_params(params):
    return params["Tc_K"], params["Pc_Pa"], params["acentric"]


def srk_fugacity(T, P, composition, components, kij=None):
    """Логарифмы фугитивных коэффициентов и фугитивности для смеси по SRK.

    Параметры элементов задаются в Па и м3/моль.  Возвращает фугитивность в Па.
    """
    names = list(composition)
    z = np.asarray([composition[k] for k in names], dtype=float)
    z /= z.sum()
    a = np.empty(len(names), dtype=float)
    b = np.empty(len(names), dtype=float)

    for i, name in enumerate(names):
        if name not in components:
            raise KeyError(f"Нет параметров SRK для компонента {name}")
        Tc, Pc, omega = _critical_params(components[name])
        m = 0.480 + 1.574*omega - 0.176*omega*omega
        alpha = (1 + m*(1 - np.sqrt(T/Tc)))**2
        a[i] = 0.42748*R*R*Tc*Tc/Pc * alpha
        b[i] = 0.08664*R*Tc/Pc

    kij = kij or {}
    am = 0.0
    bm = float(np.dot(z, b))
    for i, ki in enumerate(names):
        for j, kj in enumerate(names):
            k = kij.get(f"{ki}_{kj}", kij.get(f"{kj}_{ki}", 0.0))
            am += z[i]*z[j]*np.sqrt(a[i]*a[j])*(1-k)

    A = am*P/(R*R*T*T)
    B = bm*P/(R*T)
    # Z^3-Z^2+(A-B-B^2)Z-AB=0
    roots = np.roots([1.0, -1.0, A-B-B*B, -A*B])
    roots = np.real(roots[np.isclose(np.imag(roots), 0.0, atol=1e-9)])
    roots = roots[(roots > B) & np.isfinite(roots)]
    if len(roots) == 0:
        raise RuntimeError("Нет физичного корня объёма SRK")

    Z = float(max(roots))  # паровая ветвь
    lnphi = np.empty(len(names), dtype=float)
    for i, ki in enumerate(names):
        s = sum(z[j]*np.sqrt(a[i]*a[j])*(1-kij.get(f"{ki}_{names[j]}",
                                                   kij.get(f"{names[j]}_{ki}", 0.0)))
                for j in range(len(names)))
        lnphi[i] = (b[i]/bm)*(Z-1) - np.log(Z-B) \
                   - (A/B)*(2*s/am - b[i]/bm)*np.log1p(B/Z)

    return {name: P*z[i]*float(np.exp(np.clip(lnphi[i], -100, 100)))
            for i, name in enumerate(names)}


def water_activity(methanol_wt_pct, T_K=273.15):
    """Активность воды в водно-метанольной смеси.

    Реализация — симметричная двухпараметрическая gamma-модель с температурной
    зависимостью.  Код не выдаёт физическую достоверность за реальную CPA;
    параметры должны быть заменены на подтверждённые параметры CPA/UNIQUAC.
    """
    w = float(np.clip(methanol_wt_pct/100.0, 0.0, 1.0))
    mw_w, mw_m = 0.01801528, 0.032042
    x_m = (w/mw_m)/((w/mw_m)+((1-w)/mw_w))
    x_w = 1.0-x_m

    # Температурная слабость ассоциативной поправки. Коэффициент явно является
    # предварительным и должен быть документирован/калиброван отдельно.
    A = 1.2*(T_K/273.15)**-0.15
    ln_gamma_w = -A*x_m*x_m
    gamma_w = float(np.exp(np.clip(ln_gamma_w, -20.0, 20.0)))
    return float(np.clip(x_w*gamma_w, 1e-12, 1.0))
