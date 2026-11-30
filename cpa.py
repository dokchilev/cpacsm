import numpy as np
from cpa_csm.constants import R


def alpha_srk(T, Tc, omega):
    Tr = T / Tc
    m = 0.480 + 1.574 * omega - 0.176 * omega ** 2
    return (1 + m * (1 - np.sqrt(Tr))) ** 2


def a_pure(T, Tc, Pc, omega):
    a_c = 0.42748 * R ** 2 * Tc ** 2 / Pc
    return a_c * alpha_srk(T, Tc, omega)


def b_pure(Tc, Pc):
    return 0.08664 * R * Tc / Pc


def _kij_value(kij, name_i, name_j):
    """Accept tuple keys and JSON string keys such as ch4_h2o."""
    keys = [(name_i, name_j), (name_j, name_i),
            f"{name_i}_{name_j}", f"{name_j}_{name_i}"]
    for key in keys:
        if key in kij:
            return float(kij[key])
    return 0.0


def mixing_rules(T, x, comp_list, kij):
    n = len(comp_list)
    a_vec = np.array([a_pure(T, c["Tc_K"], c["Pc_Pa"], c["acentric"]) for c in comp_list])
    b_vec = np.array([b_pure(c["Tc_K"], c["Pc_Pa"]) for c in comp_list])

    a_mix = 0.0
    for i in range(n):
        for j in range(n):
            kij_ij = _kij_value(kij, comp_list[i]["name"], comp_list[j]["name"])
            a_mix += x[i] * x[j] * np.sqrt(a_vec[i] * a_vec[j]) * (1 - kij_ij)

    b_mix = sum(x[i] * b_vec[i] for i in range(n))
    return a_mix, b_mix, a_vec, b_vec


def association_delta(T, comp_i, comp_j):
    """Параметр ассоциативного взаимодействия Delta_AB"""
    if comp_i["sites"] == 0 or comp_j["sites"] == 0:
        return 0.0
    epsilon_ij = np.sqrt(comp_i["epsilon_over_R_K"] * comp_j["epsilon_over_R_K"])
    beta_ij = np.sqrt(comp_i["beta_m3_per_mol"] * comp_j["beta_m3_per_mol"])
    b_i = b_pure(comp_i["Tc_K"], comp_i["Pc_Pa"])
    return beta_ij * b_i * (np.exp(epsilon_ij / T) - 1)


def solve_association(T, rho, x, comp_list):
    """Решение уравнений для долей свободных ассоциативных центров X_A"""
    n = len(comp_list)
    X = np.ones(n)

    for iteration in range(50):
        X_old = X.copy()
        for i in range(n):
            if comp_list[i]["sites"] == 0:
                X[i] = 1.0
                continue
            sum_term = 0.0
            for j in range(n):
                if comp_list[j]["sites"] > 0:
                    Delta = association_delta(T, comp_list[i], comp_list[j])
                    sum_term += x[j] * X[j] * Delta
            X[i] = 1.0 / (1.0 + rho * sum_term)

        if np.max(np.abs(X - X_old)) < 1e-8:
            break
    return X


def solve_volume(T, P, a_mix, b_mix):
    """Расчёт молярного объёма по SRK через кубическое уравнение."""

    if T <= 0 or P <= 0:
        raise ValueError("T и P должны быть положительными")

    A = a_mix * P / (R**2 * T**2)
    B = b_mix * P / (R * T)

    # Z^3 - Z^2 + (A - B - B^2)Z - AB = 0
    coeffs = [
        1.0,
        -1.0,
        A - B - B**2,
        -A * B
    ]

    roots = np.roots(coeffs)

    real_roots = [
        root.real for root in roots
        if abs(root.imag) < 1e-8 and root.real > B
    ]

    if not real_roots:
        raise ValueError(
            f"Не удалось найти физический корень SRK: T={T}, P={P}"
        )

    # Для газовой фазы выбираем наибольший корень Z
    Z = max(real_roots)

    return Z * R * T / P


def calculate_fugacities(T, P, x, comp_list, kij):
    """Расчёт фугитивностей газовой смеси по SRK."""

    x = np.asarray(x, dtype=float)

    if T <= 0 or P <= 0:
        raise ValueError("Температура и давление должны быть положительными")

    if len(x) != len(comp_list):
        raise ValueError("Размер состава не совпадает с количеством компонентов")

    if np.any(x < 0) or not np.all(np.isfinite(x)):
        raise ValueError("Некорректный состав газовой смеси")

    x_sum = np.sum(x)

    if x_sum <= 0:
        raise ValueError("Сумма молярных долей должна быть больше нуля")

    x = x / x_sum

    a_mix, b_mix, a_vec, b_vec = mixing_rules(
        T, x, comp_list, kij
    )

    if a_mix <= 0 or b_mix <= 0:
        raise ValueError("Некорректные параметры смеси SRK")

    v = solve_volume(T, P, a_mix, b_mix)
    Z = P * v / (R * T)

    A = a_mix * P / (R**2 * T**2)
    B = b_mix * P / (R * T)

    if Z <= B:
        raise ValueError("Некорректный корень SRK: Z <= B")

    phi = np.zeros(len(comp_list))

    for i in range(len(comp_list)):

        sum_aij = 0.0

        for j in range(len(comp_list)):
            kij_ij = _kij_value(
                kij,
                comp_list[i]["name"],
                comp_list[j]["name"]
            )

            aij = np.sqrt(a_vec[i] * a_vec[j]) * (1.0 - kij_ij)
            sum_aij += x[j] * aij

        bi_ratio = b_vec[i] / b_mix

        ln_phi = (
            bi_ratio * (Z - 1.0)
            - np.log(Z - B)
            - (A / B)
            * (2.0 * sum_aij / a_mix - bi_ratio)
            * np.log(1.0 + B / Z)
        )

        phi[i] = np.exp(ln_phi)

    fugacities = x * phi * P

    if not np.all(np.isfinite(fugacities)):
        raise ValueError("Получены некорректные значения фугитивности")

    return fugacities