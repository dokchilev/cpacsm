# Универсальная газовая постоянная, Дж/(моль·К)
R = 8.31446261815324

# Критические параметры и параметры CPA для компонентов
# Источники: Kontogeorgis et al., "Ten Years with the CPA Equation of State"
# Sloan & Koh, "Clathrate Hydrates of Natural Gases"


COMPONENT_DATA = {
    "ch4": {
        "Tc_K": 190.56,
        "Pc_Pa": 4.599e6,
        "acentric": 0.0115,
        "sites": 0,  # Не ассоциирует
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.01604
    },
    "c2h6": {
        "Tc_K": 305.32,
        "Pc_Pa": 4.872e6,
        "acentric": 0.1006,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.03007
    },
    "c3h8": {
        "Tc_K": 369.83,
        "Pc_Pa": 4.248e6,
        "acentric": 0.1523,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.04410
    },
    "ic4": {
        "Tc_K": 407.81,
        "Pc_Pa": 3.629e6,
        "acentric": 0.1840,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.05812
    },
    "nc4": {
        "Tc_K": 425.12,
        "Pc_Pa": 3.796e6,
        "acentric": 0.2010,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.05812
    },
    "ic5": {
        "Tc_K": 460.35,
        "Pc_Pa": 3.381e6,
        "acentric": 0.2270,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.07215
    },
    "nc5": {
        "Tc_K": 469.65,
        "Pc_Pa": 3.369e6,
        "acentric": 0.2520,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.07215
    },
    "c6": {
        "Tc_K": 507.40,
        "Pc_Pa": 3.012e6,
        "acentric": 0.3010,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.08618
    },
    "c7": {
        "Tc_K": 540.20,
        "Pc_Pa": 2.740e6,
        "acentric": 0.3500,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.10020
    },
    "c8": {
        "Tc_K": 568.80,
        "Pc_Pa": 2.490e6,
        "acentric": 0.3940,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.11423
    },
    "co2": {
        "Tc_K": 304.21,
        "Pc_Pa": 7.383e6,
        "acentric": 0.2239,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.04401
    },
    "n2": {
        "Tc_K": 126.19,
        "Pc_Pa": 3.396e6,
        "acentric": 0.0372,
        "sites": 0,
        "epsilon_over_R_K": None,
        "beta_m3_per_mol": None,
        "molar_mass_kg_per_mol": 0.02801
    },
    "h2o": {
        "Tc_K": 647.096,
        "Pc_Pa": 22.064e6,
        "acentric": 0.3443,
        "sites": 4,  # 2 донора + 2 акцептора (модель 4C)
        "epsilon_over_R_K": 2425.0,
        "beta_m3_per_mol": 0.035,
        "molar_mass_kg_per_mol": 0.01802
    },
    "methanol": {
        "Tc_K": 512.64,
        "Pc_Pa": 8.097e6,
        "acentric": 0.5658,
        "sites": 2,  # 1 донор + 1 акцептор
        "epsilon_over_R_K": 2899.5,
        "beta_m3_per_mol": 0.027,
        "molar_mass_kg_per_mol": 0.03204
    }
}

# Бинарные параметры взаимодействия k_ij для CPA
# Источник: Kontogeorgis et al., различные публикации
BINARY_KIJ = {
    ("ch4", "h2o"): 0.48,
    ("c2h6", "h2o"): 0.45,
    ("c3h8", "h2o"): 0.42,
    ("co2", "h2o"): 0.12,
    ("n2", "h2o"): 0.50,
    ("methanol", "h2o"): -0.05,
    ("methanol", "ch4"): 0.10,
    ("methanol", "co2"): 0.08
}

# Параметры гидратной модели vdW-Platteeuw
# Источник: Sloan & Koh, "Clathrate Hydrates of Natural Gases", 3rd ed.
HYDRATE_PARAMS = {
    "structure": "sI",
    "cages_per_unit_cell": {"small": 2, "large": 6},
    "water_molecules_per_unit_cell": 46,
    "delta_mu0_J_per_mol": 1264.0,  # Разность хим. потенциалов при T0
    "delta_h_J_per_mol": -54200.0,  # Энтальпия образования гидрата
    "delta_cp_J_per_mol_K": 0.0,    # Разность теплоемкостей
    "reference_temperature_K": 273.15,
    # Константы Ленгмюра C = A * exp(B/T) для структуры sI
    # Единицы: A в 1/Па, B в K
    "langmuir_parameters": {
        "small": {
            "ch4": {"A": 1.0e-7, "B": 2500.0},
            "c2h6": {"A": 5.0e-8, "B": 3000.0},
            "c3h8": {"A": 1.0e-9, "B": 3500.0},
            "co2": {"A": 8.0e-8, "B": 2700.0},
            "n2": {"A": 3.0e-8, "B": 2200.0}
        },
        "large": {
            "ch4": {"A": 2.0e-7, "B": 2800.0},
            "c2h6": {"A": 1.5e-7, "B": 3200.0},
            "c3h8": {"A": 1.0e-7, "B": 3600.0},
            "co2": {"A": 1.8e-7, "B": 3000.0},
            "n2": {"A": 5.0e-8, "B": 2400.0}
        }
    }
}