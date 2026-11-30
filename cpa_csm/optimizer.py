"""Conservative methanol search based on the equilibrium residual.

The equilibrium root finder is not suitable as the optimizer's predicate: no
root in the chosen temperature window does not imply hydrate safety. This module
checks the hydrate residual directly at the required safety temperature.
"""
from __future__ import annotations
import math
from .hydrate import hydrate_residual


class MethanolOptimizationError(ValueError):
    """The requested dose cannot be assessed with the supplied model inputs."""


def _validate_langmuir_data(gas, hydrate_config):
    params = hydrate_config.get("langmuir_kihara", {})
    missing = []
    for component in gas:
        if component not in hydrate_config.get("guest_components", []):
            continue
        if not any(component in params.get(cage, {}) for cage in ("small", "large")):
            missing.append(component)
    if missing:
        raise MethanolOptimizationError(
            "Невозможно рассчитать дозировку: отсутствуют параметры Ленгмюра/Кихары "
            f"для компонентов {', '.join(missing)}. Заполните hydrate.langmuir_kihara "
            "обоснованными параметрами; пустые словари не означают нулевое заполнение."
        )


def optimize_methanol(working_temperature_K, pressure_Pa, gas, components, kij,
                      hydrate_config, optimizer_config, tmin_K, tmax_K):
    """Return minimum mass-% MeOH meeting temperature margin, else NaN.

    Criterion: at T_target = T_work - ΔT, the hydrate residual must be >= 0.
    This sign convention follows hydrate_residual's definition. The check is
    performed at the target temperature, so a root outside [tmin_K, tmax_K]
    cannot be mistaken for an unsafe or safe condition.
    """
    _validate_langmuir_data(gas, hydrate_config)
    subcool = float(optimizer_config.get("required_subcooling_K", 3.0))
    target = float(working_temperature_K) - subcool
    lo = float(optimizer_config.get("methanol_min_wt_pct", 0.0))
    hi = float(optimizer_config.get("methanol_max_wt_pct", 50.0))
    if not (0 <= lo <= hi < 100):
        raise MethanolOptimizationError("Диапазон дозировки должен удовлетворять 0 <= min <= max < 100 мас.%")
    if not (tmin_K < target < tmax_K):
        raise MethanolOptimizationError(
            f"Целевая температура {target:.2f} K вне диапазона поиска "
            f"[{tmin_K:.2f}, {tmax_K:.2f}] K. Расширьте диапазон."
        )

    def residual_at(dose):
        return hydrate_residual(target, pressure_Pa, gas, components, kij,
                                hydrate_config, float(dose))

    r_lo = residual_at(lo)
    if not math.isfinite(r_lo):
        raise MethanolOptimizationError("Модель вернула некорректный остаток при минимальной дозе")
    if r_lo >= 0:
        return lo

    r_hi = residual_at(hi)
    if not math.isfinite(r_hi):
        raise MethanolOptimizationError("Модель вернула некорректный остаток при максимальной дозе")
    if r_hi < 0:
        return float("nan")

    # Find the first safe interval in a coarse scan. This avoids silently
    # assuming monotonicity over a potentially non-ideal solvent model.
    steps = max(21, int(optimizer_config.get("dose_scan_points", 101)))
    doses = [lo + (hi-lo)*i/(steps-1) for i in range(steps)]
    previous_dose, previous_r = lo, r_lo
    bracket = None
    for dose in doses[1:]:
        value = residual_at(dose)
        if not math.isfinite(value):
            raise MethanolOptimizationError(f"Модель вернула некорректный остаток при дозе {dose:.3f}%")
        if previous_r < 0 <= value:
            bracket = (previous_dose, dose)
            break
        previous_dose, previous_r = dose, value
    if bracket is None:
        return float("nan")

    a, b = bracket
    for _ in range(60):
        mid = (a+b)/2
        if residual_at(mid) >= 0:
            b = mid
        else:
            a = mid
    return float(b)
