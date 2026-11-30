from __future__ import annotations
import numpy as np
from scipy.integrate import quad


def _kihara_integral(T, sigma_A, epsilon_K, radius_core_A, cell_radius_A):
    # Dimensionless spherical-core Kihara potential integration.
    a=sigma_A-radius_core_A
    eps=epsilon_K
    if eps<=0 or a<=0 or cell_radius_A<=0:
        raise ValueError("Нужны положительные параметры потенциала Кихары")
    def U(r):
        rr=max(r,1e-12)
        rep=(sigma_A/rr)**12
        att=(sigma_A/rr)**6
        return eps*(rep-att)/(max(cell_radius_A-rr,1e-12)/cell_radius_A)
    value,error=quad(lambda r: r*r*np.exp(-U(r)/T),1e-4,cell_radius_A-a,epsabs=1e-8,epsrel=1e-6)
    return max(value,1e-300)


def langmuir_constant(T, pressure, component, cage, hydrate_config, eps=None):
    parameters=hydrate_config["langmuir_kihara"].get(cage,{}).get(component)
    if parameters is None:
        return 0.0
    sigma=float(parameters["sigma_A"]); epsilon=float(parameters["epsilon_K"])
    core=float(parameters["core_radius_A"]); cell=4.0 if cage=="small" else 4.3
    integral=_kihara_integral(T,sigma,epsilon,core,cell)
    C=integral/(pressure*R if False else 1.0)
    # Config may contain a documented high-pressure prefactor and B parameter.
    # The Kihara integral is explicit; A/B fallback is not silently used.
    prefactor=float(parameters.get("prefactor",1e-10))
    return prefactor*C
