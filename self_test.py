"""Локальный smoke-test расчётного ядра."""
from cpa_csm.constants import SUPPORTED_COMPONENTS
from cpa_csm.hydrate import predict_hydrate_temperature
import json
from pathlib import Path
cfg=json.loads(Path("config.json").read_text())
components={k:{"Tc":v["Tc"],"Pc":v["Pc"],"omega":v["omega"]} for k,v in SUPPORTED_COMPONENTS.items()}
gas={"C1":1.0}
T=predict_hydrate_temperature(220,310,5e6,gas,components,{},cfg["hydrate"],0.0)
print("Test hydrate temperature:",T)
