"""Константы и параметры компонентов."""
from __future__ import annotations

R = 8.314462618
T_REF = 273.15
ATM_PA = 101325.0

COMPONENT_NAMES = {
    "n2": "N2", "co2": "CO2", "ch4": "CH4", "c2h6": "C2H6", "c3h8": "C3H8",
    "ic4": "i-C4", "nc4": "n-C4", "ic5": "i-C5", "nc5": "n-C5",
    "c6": "C6", "c7": "C7", "c8": "C8", "h2o": "H2O", "methanol": "MeOH",
}

MW_KG_PER_MOL = {
    "n2": 0.0280134, "co2": 0.0440095, "ch4": 0.016043, "c2h6": 0.03007,
    "c3h8": 0.044097, "ic4": 0.058124, "nc4": 0.058124, "ic5": 0.072151,
    "nc5": 0.072151, "c6": 0.086178, "c7": 0.100205, "c8": 0.114232,
    "h2o": 0.01801528, "methanol": 0.032042,
}

HYDRATE_GUESTS = {"n2", "co2", "ch4", "c2h6", "c3h8"}
SUPPORTED_GAS = set(HYDRATE_GUESTS)
