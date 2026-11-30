import matplotlib.pyplot as plt
import numpy as np


def make_plots(df, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Parity plot
    if "temperature_K" in df.columns and "T_hydrate_calc_K" in df.columns:
        mask = ~df["T_hydrate_calc_K"].isna()
        t_exp = df.loc[mask, "temperature_K"]
        t_calc = df.loc[mask, "T_hydrate_calc_K"]

        axes[0].scatter(t_exp, t_calc, alpha=0.6, edgecolors='k')
        lims = [min(t_exp.min(), t_calc.min()), max(t_exp.max(), t_calc.max())]
        axes[0].plot(lims, lims, 'r--', label='Ideal')
        axes[0].set_xlabel("Experimental T (K)")
        axes[0].set_ylabel("Calculated T (K)")
        axes[0].set_title("Parity Plot: Hydrate Temperature")
        axes[0].legend()
        axes[0].grid(alpha=0.3)

    # Residuals plot
    if "residual_K" in df.columns:
        mask = ~df["residual_K"].isna()
        axes[1].scatter(df.loc[mask, "T_hydrate_calc_K"], df.loc[mask, "residual_K"], alpha=0.6, edgecolors='k')
        axes[1].axhline(0, color='r', linestyle='--')
        axes[1].set_xlabel("Calculated T (K)")
        axes[1].set_ylabel("Residual (K)")
        axes[1].set_title("Residuals")
        axes[1].grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(out_dir / "validation_plots.png", dpi=150)
    plt.close()