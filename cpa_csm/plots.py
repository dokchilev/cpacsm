"""Построение графиков и служебные метрики."""
from __future__ import annotations
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot_hydrate_curves(curves,hysys,out,label="Расчёт"):
    fig,ax=plt.subplots(figsize=(12,7))
    colors=['#2878d0','#ff6b2c','#00b894','#f0a000']
    for i,w in enumerate(sorted(curves.methanol_wt_pct.unique())):
        p=curves[curves.methanol_wt_pct==w].dropna().sort_values("temperature_C")
        if not p.empty: ax.plot(p.temperature_C,p.pressure_MPa,color=colors[i%4],lw=2.2,label=f"Расчёт MeOH {w:g}%")
    if hysys is not None and not hysys.empty:
        r=hysys.groupby("P_MPa",as_index=False).T_hysys_C.mean().sort_values("P_MPa")
        ax.plot(r.T_hysys_C,r.P_MPa,"k",lw=2.5,label="Эталон HYSYS")
    ax.set(title=f"Кривые гидратообразования — {label}",xlabel="Температура, °C",ylabel="Давление, МПа")
    ax.grid(True,alpha=.3); ax.legend(); fig.tight_layout()
    path=out/"hydrate_curves.png"; fig.savefig(path,dpi=180); plt.close(fig); return path


def plot_methanol_effect(rows,out):
    import pandas as pd
    fig,ax=plt.subplots(figsize=(10,6))
    df=pd.DataFrame(rows)
    ax.plot(df["methanol_wt_pct"],df["temperature_C"],"o-",lw=2)
    ax.set(title="Влияние концентрации метанола",xlabel="MeOH, мас.%",ylabel="Температура гидратообразования, °C")
    ax.grid(True,alpha=.3); fig.tight_layout()
    path=out/"methanol_effect.png"; fig.savefig(path,dpi=180); plt.close(fig); return path


def plot_methanol_dosage(rows,out):
    import pandas as pd
    fig,ax=plt.subplots(figsize=(10,6))
    df=pd.DataFrame(rows).dropna()
    ax.plot(df["pressure_MPa"],df["methanol_wt_pct"],"o-",lw=2)
    ax.set(title="Необходимая дозировка метанола",xlabel="Давление, МПа",ylabel="MeOH, мас.%")
    ax.grid(True,alpha=.3); fig.tight_layout()
    path=out/"methanol_dosage.png"; fig.savefig(path,dpi=180); plt.close(fig); return path
