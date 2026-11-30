import math
import pytest
from cpa_csm import optimizer


def test_missing_kihara_parameters_raise_actionable_error():
    with pytest.raises(optimizer.MethanolOptimizationError, match="отсутствуют параметры"):
        optimizer.optimize_methanol(
            280.0, 5e6, {"C1": 1.0}, {}, {},
            {"guest_components": ["C1"], "langmuir_kihara": {"small": {}, "large": {}}},
            {"required_subcooling_K": 3, "methanol_min_wt_pct": 0, "methanol_max_wt_pct": 50},
            220.0, 310.0,
        )


def test_optimizer_returns_zero_when_target_is_safe(monkeypatch):
    monkeypatch.setattr(optimizer, "hydrate_residual", lambda *args: 0.1)
    cfg = {"guest_components": ["C1"], "langmuir_kihara": {"small": {"C1": {}}, "large": {}}}
    result = optimizer.optimize_methanol(280, 5e6, {"C1": 1}, {}, {}, cfg,
        {"required_subcooling_K": 3, "methanol_min_wt_pct": 0, "methanol_max_wt_pct": 50}, 220, 310)
    assert result == 0


def test_optimizer_returns_nan_if_maximum_dose_is_unsafe(monkeypatch):
    monkeypatch.setattr(optimizer, "hydrate_residual", lambda T,P,g,c,k,h,w: -1.0)
    cfg = {"guest_components": ["C1"], "langmuir_kihara": {"small": {"C1": {}}, "large": {}}}
    result = optimizer.optimize_methanol(280, 5e6, {"C1": 1}, {}, {}, cfg,
        {"required_subcooling_K": 3, "methanol_min_wt_pct": 0, "methanol_max_wt_pct": 50}, 220, 310)
    assert math.isnan(result)


def test_optimizer_finds_threshold_without_root_search(monkeypatch):
    monkeypatch.setattr(optimizer, "hydrate_residual", lambda T,P,g,c,k,h,w: w-17.5)
    cfg = {"guest_components": ["C1"], "langmuir_kihara": {"small": {"C1": {}}, "large": {}}}
    result = optimizer.optimize_methanol(280, 5e6, {"C1": 1}, {}, {}, cfg,
        {"required_subcooling_K": 3, "methanol_min_wt_pct": 0, "methanol_max_wt_pct": 50}, 220, 310)
    assert result == pytest.approx(17.5, abs=1e-8)
