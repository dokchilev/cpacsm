from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def hydrate_plot(calculated,reference,output,scenario):
    fig,ax=plt.subplots(figsize=(12,7))
    colors=["#2878d0","#ff6b2c","#00b894","#f0a000","#8e44ad"]
    for i,w in enumerate(sorted(calculated["methanol_wt_pct"].unique())):
        p=calculated[(calculated.methanol_wt_pct==w)&calculated.temperature_C.notna()].sort_values("pressure_Pa")
        if len(p): ax.plot(p.temperature_C,p.pressure_Pa/1e6,color=colors[i%len(colors)],lw=2,label=f"Расчёт MeOH {w:g} мас.%")
    if reference is not None and not reference.empty:
        r=reference.dropna(subset=["P_Pa","T_reference_C"]).sort_values("P_Pa")
        ax.plot(r.T_reference_C,r.P_Pa/1e6,"k",lw=2.5,label="Эталон HYSYS")
    ax.set(title=f"Кривые гидратообразования — {scenario}",xlabel="Температура, °C",ylabel="Давление, МПа")
    ax.grid(True,alpha=.3); ax.legend(); fig.tight_layout(); path=output/"hydrate_curves.png"; fig.savefig(path,dpi=180); plt.close(fig); return path


def methanol_effect_plot(rows,output):
    df=pd.DataFrame(rows)
    fig,ax=plt.subplots(figsize=(10,6)); ax.plot(df.methanol_wt_pct,df.temperature_C,"o-",lw=2)
    ax.set(title="Влияние метанола на температуру гидратообразования",xlabel="MeOH, мас.%",ylabel="Температура, °C")
    ax.grid(True,alpha=.3); fig.tight_layout(); path=output/"methanol_effect.png"; fig.savefig(path,dpi=180); plt.close(fig); return path


def dosage_plot(rows,output):
    df=pd.DataFrame(rows).dropna()
    fig,ax=plt.subplots(figsize=(10,6)); ax.plot(df.pressure_Pa/1e6,df.methanol_wt_pct,"o-",lw=2)
    ax.set(title="Минимальная дозировка метанола",xlabel="Давление, МПа",ylabel="MeOH, мас.%")
    ax.grid(True,alpha=.3); fig.tight_layout(); path=output/"methanol_dosage.png"; fig.savefig(path,dpi=180); plt.close(fig); return path
