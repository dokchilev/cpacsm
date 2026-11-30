import numpy as np


def metrics(t_exp, t_calc):
    mask = ~np.isnan(t_calc) & ~np.isnan(t_exp)
    if mask.sum() == 0:
        return {"MAE": np.nan, "RMSE": np.nan, "Bias": np.nan, "N": 0}

    diff = t_calc[mask] - t_exp[mask]
    return {
        "MAE": float(np.mean(np.abs(diff))),
        "RMSE": float(np.sqrt(np.mean(diff ** 2))),
        "Bias": float(np.mean(diff)),
        "N": int(mask.sum())
    }


def compare_frame(df):
    if "T_hydrate_calc_K" in df.columns and "temperature_K" in df.columns:
        df["residual_K"] = df["T_hydrate_calc_K"] - df["temperature_K"]
    return df