from __future__ import annotations

R_GAS = 8.31446261815324
ATM = 101325.0

SUPPORTED_COMPONENTS = {
    "N2": {"canonical":"N2","mw":28.0134,"Tc":126.19,"Pc":3396000,"omega":0.0372},
    "CO2":{"canonical":"CO2","mw":44.0095,"Tc":304.1282,"Pc":7377300,"omega":0.22394},
    "C1":{"canonical":"CH4","mw":16.043,"Tc":190.564,"Pc":4599200,"omega":0.01142},
    "C2":{"canonical":"C2H6","mw":30.069,"Tc":305.32,"Pc":4872000,"omega":0.0995},
    "C3":{"canonical":"C3H8","mw":44.096,"Tc":369.83,"Pc":4248000,"omega":0.1521},
    "iC4":{"canonical":"i-C4","mw":58.123,"Tc":407.81,"Pc":3640000,"omega":0.184},
    "nC4":{"canonical":"n-C4","mw":58.123,"Tc":425.12,"Pc":3796000,"omega":0.2002},
    "iC5":{"canonical":"i-C5","mw":72.149,"Tc":460.35,"Pc":3380000,"omega":0.227},
    "nC5":{"canonical":"n-C5","mw":72.149,"Tc":469.7,"Pc":3370000,"omega":0.251},
    "C6":{"canonical":"C6","mw":86.175,"Tc":507.6,"Pc":3025000,"omega":0.299},
    "C7":{"canonical":"C7","mw":100.202,"Tc":540.2,"Pc":2740000,"omega":0.349},
    "C8":{"canonical":"C8","mw":114.229,"Tc":568.7,"Pc":2490000,"omega":0.398},
}

ALIASES = {
    "n2":"N2","nitrogen":"N2","co2":"CO2","ch4":"C1","methane":"C1","c1":"C1",
    "c2h6":"C2","ethane":"C2","c2":"C2","c3h8":"C3","propane":"C3","c3":"C3",
    "ic4":"iC4","iso-butane":"iC4","i-c4":"iC4","nc4":"nC4","n-c4":"nC4",
    "butane":"nC4","ic5":"iC5","i-c5":"iC5","iso-pentane":"iC5",
    "nc5":"nC5","n-c5":"nC5","pentane":"nC5","c6":"C6","nhexane":"C6","hexane":"C6",
    "c7":"C7","nheptane":"C7","heptane":"C7","c8":"C8","noctane":"C8","octane":"C8",
}


def normalize_component_name(name: str) -> str:
    key = str(name).strip().lower().replace(" ", "").replace("_", "-")
    key = key.replace("−", "-")
    return ALIASES.get(key, name)
