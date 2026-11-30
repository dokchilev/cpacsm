import numpy as np
from scipy.optimize import least_squares
import json, time
from cpa_csm.io import load_config, load_all_scenarios
from cpa_csm.optimizer import predict_hydrate_temperature
import cpa_csm.hydrate as hydrate_module

def prepare_experiments(df, stride=5):
    """Уникальные точки (gas_type, P). stride — прореживание для скорости."""
    experiments = []
    for (gas_type, P), group in df.groupby(["gas_type", "pressure_Pa"]):
        T_exp = group["T_hydrate_exp_K"].mean()
        if np.isnan(T_exp) or T_exp < 230:
            continue
        row = group.iloc[0]
        gas = {c[2:]: float(row[c]) for c in df.columns if c.startswith("y_")}
        gas = {k: v for k, v in gas.items() if v > 1e-9}
        s = sum(gas.values())
        if s > 0:
            gas = {k: v / s for k, v in gas.items()}
        experiments.append({"P": P, "T_exp": T_exp, "gas": gas})
    return experiments[::stride]

# Стартовые значения A (1/Pa), B (K). Источник: Sloan & Koh, 3rd ed.,
# пересчёт 1/atm -> 1/Pa (деление на 101325).
X0 = [
    2.4e-12, 2712.0,   # ch4  small
    2.7e-12, 2900.0,   # ch4  large
    1.0e-13, 3000.0,   # c2h6 small
    1.5e-12, 3200.0,   # c2h6 large
    1.0e-15, 3500.0,   # c3h8 small
    2.0e-12, 3600.0,   # c3h8 large
    3.0e-12, 2800.0,   # co2  small
    8.0e-12, 3000.0,   # co2  large
    1.0e-12, 2200.0,   # n2   small
    3.0e-12, 2400.0,   # n2   large
]

# Bounds с учётом чередования: чётные индексы — A, нечётные — B
LOWER = [1e-20 if i % 2 == 0 else 1000.0 for i in range(20)]
UPPER = [1e-5  if i % 2 == 0 else 4000.0 for i in range(20)]

def langmuir_safe(T, A, B):
    return A * np.exp(np.clip(B / T, -700, 700))

def build_hyd(params, base):
    hyd = json.loads(json.dumps(base))
    order = ["ch4", "c2h6", "c3h8", "co2", "n2"]
    idx = 0
    for comp in order:
        for cage in ("small", "large"):
            if comp in hyd["langmuir_parameters"][cage]:
                hyd["langmuir_parameters"][cage][comp] = {"A": params[idx], "B": params[idx + 1]}
                idx += 2
    return hyd

def make_objective(experiments, components, kij, hyd_base, tmin, tmax):
    nfev = [0]
    def objective(params):
        nfev[0] += 1
        hyd = build_hyd(params, hyd_base)
        hydrate_module.langmuir_constant = langmuir_safe
        res = []
        for e in experiments:
            try:
                T = predict_hydrate_temperature(tmin, tmax, e["T_exp"], e["P"],
                                                e["gas"], components, kij, hyd, 0.0)
                res.append((T - e["T_exp"]) / 10.0 if not np.isnan(T) else 10.0)
            except Exception:
                res.append(10.0)
        if nfev[0] % 10 == 0:
            print(f"    eval {nfev[0]}, cost ~ {0.5*np.sum(np.array(res)**2):.2f}")
        return np.array(res)
    return objective

def main():
    cfg = load_config("config.json")
    df = load_all_scenarios("CSV_export", [1])
    experiments = prepare_experiments(df, stride=5)
    print(f"Точек для калибровки: {len(experiments)} (из {len(df)} строк)")

    t0 = time.time()
    result = least_squares(
        make_objective(experiments, cfg["components"], cfg.get("binary_kij", {}),
                       cfg["hydrate"], 220.0, 310.0),
        X0, bounds=(LOWER, UPPER), method="trf",
        x_scale="jac", max_nfev=150, ftol=1e-6, xtol=1e-6
    )
    print(f"\nОптимизация: {result.nfev} вычислений за {time.time()-t0:.0f} с, success={result.success}")

    hyd_cal = build_hyd(result.x, cfg["hydrate"])
    order = ["ch4", "c2h6", "c3h8", "co2", "n2"]
    print(f"\n{'comp':<8}{'cage':<8}{'A (1/Pa)':>12}{'B (K)':>10}")
    for comp in order:
        for cage in ("small", "large"):
            p = hyd_cal["langmuir_parameters"][cage][comp]
            print(f"{comp:<8}{cage:<8}{p['A']:>12.3e}{p['B']:>10.1f}")

    cfg["hydrate"] = hyd_cal
    cfg["parameters_status"] = "CALIBRATED"
    with open("config_calibrated.json", "w") as f:
        json.dump(cfg, f, indent=2)

    # Метрики на тех же точках (это in-sample оценка, см. примечание ниже)
    hydrate_module.langmuir_constant = langmuir_safe
    T_calc = [predict_hydrate_temperature(220, 310, e["T_exp"], e["P"], e["gas"],
              cfg["components"], cfg.get("binary_kij", {}), hyd_cal, 0.0) for e in experiments]
    T_exp = np.array([e["T_exp"] for e in experiments])
    T_calc = np.array(T_calc)
    mask = ~np.isnan(T_calc)
    diff = T_calc[mask] - T_exp[mask]
    print(f"\nMAE={np.mean(np.abs(diff)):.3f} K  RMSE={np.sqrt(np.mean(diff**2)):.3f} K  "
          f"Bias={np.mean(diff):.3f} K  N={mask.sum()}")

if __name__ == "__main__":
    main()