import numpy as np


def metrics(reference_K, calculated_K):
    err=np.asarray(calculated_K,float)-np.asarray(reference_K,float)
    return {"N":int(len(err)),"MAE_K":float(np.mean(np.abs(err))),"RMSE_K":float(np.sqrt(np.mean(err**2))),"Bias_K":float(np.mean(err))}


def split_by_pressure(reference, fraction=0.7):
    if reference.empty: return reference.copy(),reference.copy()
    unique=sorted(reference["P_Pa"].unique()); cut=max(1,int(len(unique)*fraction))
    calibration=set(unique[:cut]); validation=set(unique[cut:])
    return reference[reference.P_Pa.isin(calibration)].copy(),reference[reference.P_Pa.isin(validation)].copy()
