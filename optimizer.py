import numpy as np
from scipy.optimize import brentq

from cpa_csm.hydrate import hydrate_equilibrium_residual


def predict_hydrate_temperature(
    t_min,
    t_max,
    t_oper,
    pressure,
    gas_composition,
    components,
    kij,
    hyd,
    methanol_wt_pct=0.0
):
    """
    Поиск температуры равновесия гидратообразования.

    Температуры на входе и выходе — K.
    Давление — Pa.
    Концентрация метанола — мас.%.
    """

    if t_min >= t_max:
        raise ValueError("t_min должен быть меньше t_max")

    def residual(T):
        return hydrate_equilibrium_residual(
            T,
            pressure,
            gas_composition,
            components,
            kij,
            hyd,
            methanol_wt_pct
        )

    # Проверяем весь температурный диапазон,
    # а не только его границы.
    temperatures = np.linspace(t_min, t_max, 201)
    values = []

    for T in temperatures:
        try:
            value = residual(T)

            if np.isfinite(value):
                values.append(float(value))
            else:
                values.append(np.nan)

        except (ValueError, FloatingPointError, OverflowError):
            values.append(np.nan)

    roots = []

    for i in range(len(temperatures) - 1):
        T1 = temperatures[i]
        T2 = temperatures[i + 1]

        f1 = values[i]
        f2 = values[i + 1]

        if not np.isfinite(f1) or not np.isfinite(f2):
            continue

        if f1 == 0:
            roots.append(T1)
            continue

        if f1 * f2 < 0:
            try:
                root = brentq(
                    residual,
                    T1,
                    T2,
                    xtol=0.001,
                    maxiter=100
                )
                roots.append(root)

            except (ValueError, RuntimeError, OverflowError):
                continue

    if np.isfinite(values[-1]) and values[-1] == 0:
        roots.append(t_max)

    if not roots:
        return np.nan

    # Для обычной кривой равновесия выбираем
    # наиболее высокую найденную температуру.
    return max(roots)


def optimize_methanol(
    t_oper,
    pressure,
    gas_composition,
    components,
    kij,
    hyd,
    opt_cfg,
    t_min,
    t_max
):
    """
    Поиск минимальной концентрации метанола,
    при которой температура гидратообразования
    не превышает целевую температуру.

    Все температуры на входе — K.
    Давление — Pa.
    Концентрация метанола — мас.%.
    """

    T_target = t_oper - opt_cfg["required_subcooling_K"]

    w_min = opt_cfg["methanol_min_wt_pct"]
    w_max = opt_cfg["methanol_max_wt_pct"]

    if not 0 <= w_min < w_max < 100:
        raise ValueError(
            "Некорректный диапазон концентрации метанола"
        )

    def objective(w):
        T_hyd = predict_hydrate_temperature(
            t_min,
            t_max,
            t_oper,
            pressure,
            gas_composition,
            components,
            kij,
            hyd,
            w
        )

        if not np.isfinite(T_hyd):
            return np.nan

        return T_hyd - T_target

    # Сканируем концентрацию метанола.
    concentrations = np.linspace(w_min, w_max, 81)
    values = []

    for w in concentrations:
        try:
            values.append(objective(w))
        except (ValueError, FloatingPointError, OverflowError):
            values.append(np.nan)

    # Если исходная смесь уже удовлетворяет условию.
    if np.isfinite(values[0]) and values[0] <= 0:
        return w_min

    # Ищем первое пересечение целевого условия:
    # температура гидратообразования становится
    # не выше целевой.
    for i in range(len(concentrations) - 1):

        w1 = concentrations[i]
        w2 = concentrations[i + 1]

        f1 = values[i]
        f2 = values[i + 1]

        if not np.isfinite(f1) or not np.isfinite(f2):
            continue

        if f1 > 0 and f2 <= 0:

            try:
                result = brentq(
                    objective,
                    w1,
                    w2,
                    xtol=0.01,
                    maxiter=100
                )

                return result

            except (ValueError, RuntimeError, OverflowError):
                return np.nan

    # Не удалось подтвердить допустимую концентрацию.
    return np.nan