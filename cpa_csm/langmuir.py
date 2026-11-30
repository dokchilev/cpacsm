"""Константы Ленгмюра для vdW–Platteeuw."""
from __future__ import annotations
import numpy as np


def langmuir(T, A, B):
    """C=A exp(B/T), где параметры переводятся в единицы 1/Pa."""
    return float(A*np.exp(np.clip(B/T,-700,700)))


def langmuir_from_config(T, cage, component, hydrate_cfg):
    p = hydrate_cfg["langmuir_parameters"][cage][component]
    return langmuir(T, float(p["A"]), float(p["B"]))
