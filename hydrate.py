import numpy as np
from cpa_csm.constants import R
from cpa_csm.cpa import calculate_fugacities


def langmuir_constant(T, A, B):
    return A * np.exp(B / T)


def cavity_filling(T, fugacities, guest_components, langmuir_params):
    cages = ["small", "large"]
    theta = {}

    for cage in cages:
        theta[cage] = {}
        params = langmuir_params[cage]

        sum_cf = 0.0

        for comp in guest_components:
            if comp not in params:
                continue

            C = langmuir_constant(
                T,
                params[comp]["A"],
                params[comp]["B"]
            )

            f = fugacities.get(comp, 0.0)

            if f < 0:
                raise ValueError(
                    f"Отрицательная фугитивность компонента {comp}"
                )

            sum_cf += C * f

        denominator = 1.0 + sum_cf

        for comp in guest_components:
            if comp in params:
                C = langmuir_constant(
                    T,
                    params[comp]["A"],
                    params[comp]["B"]
                )

                f = fugacities.get(comp, 0.0)

                theta[cage][comp] = C * f / denominator
            else:
                theta[cage][comp] = 0.0

    return theta


def hydrate_chemical_potential_diff(T, theta, hyd):
    """Разность химических потенциалов воды: (mu_H - mu_L0) / RT"""
    delta_mu0 = hyd["delta_mu0_J_per_mol"]
    delta_h = hyd["delta_h_J_per_mol"]
    T0 = hyd["reference_temperature_K"]
    delta_cp = hyd.get("delta_cp_J_per_mol_K", 0.0)

    nu_small = hyd["cages_per_unit_cell"]["small"] / hyd["water_molecules_per_unit_cell"]
    nu_large = hyd["cages_per_unit_cell"]["large"] / hyd["water_molecules_per_unit_cell"]

    theta_sum_small = sum(theta["small"].values())
    theta_sum_large = sum(theta["large"].values())

    # Защита от log(0)
    theta_sum_small = min(theta_sum_small, 0.9999)
    theta_sum_large = min(theta_sum_large, 0.9999)

    term1 = delta_mu0 / (R * T)
    term2 = delta_h / R * (1.0 / T - 1.0 / T0)
    term3 = delta_cp / R * (np.log(T / T0) - (T - T0) / T0) if delta_cp != 0 else 0.0
    term4 = nu_small * np.log(1.0 - theta_sum_small) + nu_large * np.log(1.0 - theta_sum_large)

    return term1 + term2 + term3 + term4


def water_activity(T, P, methanol_wt_pct):

    if not 0 <= methanol_wt_pct < 100:
        raise ValueError(
            "Концентрация метанола должна быть от 0 до 100%"
        )

    if T <= 0 or P <= 0:
        raise ValueError("Температура и давление должны быть положительными")

    if methanol_wt_pct == 0:
        return 1.0

    M_methanol = 0.03204
    M_water = 0.01802

    m_methanol = methanol_wt_pct / 100.0
    m_water = 1.0 - m_methanol

    n_methanol = m_methanol / M_methanol
    n_water = m_water / M_water

    x_water = n_water / (n_water + n_methanol)

    # Пока используется идеальное приближение.
    # В дальнейшем заменить на CPA для жидкой смеси.

    a_w = x_water

    if not 0 < a_w <= 1:
        raise ValueError("Некорректная активность воды")

    return a_w


def hydrate_equilibrium_residual(T, P, gas_composition, components, kij, hyd, methanol_wt_pct=0.0):
    """F(T) = (mu_H - mu_L0)/RT - ln(a_w) = 0"""
    comp_list = []
    x_gas = []
    for comp_name, y in gas_composition.items():
        if comp_name in components and y > 1e-9:
            comp_list.append({"name": comp_name, **components[comp_name]})
            x_gas.append(y)

    if not comp_list:
        return 1e6

    x_gas = np.array(x_gas)
    x_gas = x_gas / x_gas.sum()

    fugacities_array = calculate_fugacities(T, P, x_gas, comp_list, kij)
    fugacities = {comp["name"]: fugacities_array[i] for i, comp in enumerate(comp_list)}

    guest_components = set(
        hyd["langmuir_parameters"]["small"].keys()
    ) | set(
        hyd["langmuir_parameters"]["large"].keys()
    )
    theta = cavity_filling(T, fugacities, guest_components, hyd["langmuir_parameters"])

    if not getattr(hydrate_equilibrium_residual, "_debug_done", False):

        print("\n--- Диагностика гидратной модели ---")
        print(f"Температура: {T:.2f} K")
        print(f"Давление: {P / 1e6:.2f} MPa")

        for cage in ["small", "large"]:
            print(f"\nПолость: {cage}")

            for comp, value in theta[cage].items():
                print(f"{comp}: theta = {value:.8f}")

            total = sum(theta[cage].values())
            print(f"Суммарное заполнение: {total:.8f}")

        print("-----------------------------------\n")

        hydrate_equilibrium_residual._debug_done = True

    mu_diff = hydrate_chemical_potential_diff(T, theta, hyd)
    a_w = water_activity(T, P, methanol_wt_pct)

    return mu_diff - np.log(a_w)