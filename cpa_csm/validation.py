"""Метрики и выборки сравнения с HYSYS."""
import numpy as np
import pandas as pd


def compare(reference, calculated, methanol_pct):
    ref=reference.groupby("P_MPa",as_index=False).T_hysys_C.mean().sort_values("P_MPa")
    part=calculated[calculated.methanol_wt_pct==methanol_pct].dropna().sort_values("pressure_MPa")
    common=ref[(ref.P_MPa>=part.pressure_MPa.min())&(ref.P_MPa<=part.pressure_MPa.max())]
    if part.empty or common.empty: return None
    pred=np.interp(common.P_MPa,part.pressure_MPa,part.temperature_C)
    err=pred-common.T_hysys_C
    return {"methanol_wt_pct":methanol_pct,"N":len(err),"MAE_C":float(np.mean(abs(err))),"RMSE_C":float(np.sqrt(np.mean(err**2))),"Bias_C":float(np.mean(err))}


def split_calibration_validation(df, fraction=0.7):
    df=df.sort_values(["P_MPa","T_hysys_C"]).reset_index(drop=True)
    n=int(len(df)*fraction)
    return df.iloc[:n],df.iloc[n:]
