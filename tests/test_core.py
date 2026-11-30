from pathlib import Path
import json


def test_component_count():
    from cpa_csm.constants import SUPPORTED_COMPONENTS
    assert len(SUPPORTED_COMPONENTS)==12


def test_manual_normalization():
    from cpa_csm.io import normalize_composition
    import pandas as pd
    gas,unsupported=normalize_composition(pd.Series({"C1":90,"C2":5,"C3":5}))
    assert abs(sum(gas.values())-1)<1e-12


def test_structures():
    from cpa_csm.structures import STRUCTURES
    assert set(STRUCTURES)=={"sI","sII"}


def test_water_activity():
    from cpa_csm.cpa import water_activity
    aw=water_activity(30,273.15,{"association":{"water_methanol_parameter":1.35,"temperature_exponent":0}})
    assert 0<aw<1
