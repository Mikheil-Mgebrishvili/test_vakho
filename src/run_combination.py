"""Figures 1-7 and the statistics quoted in the text."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from combine import PHI, RHO, combine, error_stds, optimal_weight, variance_ratio
from data import FIGURES, TABLES, build


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIGURES / f"{name}.png", dpi=150)
    plt.close(fig)


def line(ax, x, y, xlabel, ylabel, ref=None):
    ax.plot(x, y, color="black")
    if ref is not None:
        ax.axhline(ref, color="gray", lw=0.8)
    ax.set(xlabel=xlabel, ylabel=ylabel)


def figures(d):
    phi = np.linspace(0.75, 1.45, 200)
    lam = np.linspace(0, 1, 200)
    rho = np.linspace(0.3, 0.6, 200)

    fig, ax = plt.subplots(figsize=(6, 4))
    line(ax, phi, optimal_weight(phi), r"$\phi$", r"$\lambda^*$", 0.5)
    ax.set_ylim(0, 1)
    save(fig, "fig1")

    for name, r in [("fig2", 0.0), ("fig6", RHO)]:
        fig, ax = plt.subplots(figsize=(6, 4))
        line(ax, lam, variance_ratio(lam, PHI, r), r"$\lambda$", r"$\sigma_C^2/\sigma_E^2$")
        save(fig, name)

    for name, x, values, xl, label in [
        ("fig3", phi, [0, 0.3, 0.45, 0.6], r"$\phi$", r"$\rho$"),
        ("fig4", rho, [0.95, 1.05, 1.15, 1.25], r"$\rho$", r"$\phi$"),
    ]:
        fig, axes = plt.subplots(2, 2, figsize=(9, 7))
        for ax, v in zip(axes.flat, values):
            y = optimal_weight(x, v) if name == "fig3" else optimal_weight(v, x)
            line(ax, x, y, xl, r"$\lambda^*$", 0.5)
            ax.set(title=f"{label} = {v}", ylim=(0, 1))
        save(fig, name)

    P, R = np.meshgrid(np.linspace(0.8, 1.4, 40), np.linspace(0.2, 0.6, 40))
    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(P, R, optimal_weight(P, R), cmap="viridis")
    ax.set(xlabel=r"$\phi$", ylabel=r"$\rho$", zlabel=r"$\lambda^*$")
    save(fig, "fig5")

    c = combine(d.gdp_e, d.gdp_i)
    fig, axes = plt.subplots(2, 1, figsize=(10, 7))
    for ax, start in zip(axes, ["1947", "2006"]):
        ax.plot(c.loc[start:], color="black", label=r"$GDP_C$")
        ax.plot(d.gdp_e.loc[start:], color="black", ls="--", lw=0.9, label=r"$GDP_E$")
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_ylabel("Annualized percent change")
        ax.legend()
    save(fig, "fig7")


def statistics(d):
    e, i = d.gdp_e, d.gdp_i
    rows = [("std(GDP_E - GDP_I)", 1.93, (e - i).std()),
            ("std(GDP_E)", 4.2, e.std()),
            ("std(GDP_I)", 4.2, i.std()),
            ("numerator N, eq. 8", -1.87, np.cov(e, i)[0, 1] - (e.var() + i.var()) / 2),
            ("denominator D, eq. 8", -0.61, RHO * PHI - (1 + PHI**2) / 2),
            ("lambda*, rho=0", 0.45, optimal_weight(PHI)),
            ("lambda*, benchmark", 0.41, optimal_weight(PHI, RHO))]
    for rho, pe, pi in [(0.0, 1.43, 1.30), (0.45, 1.92, 1.75), (0.6, 2.25, 2.05), (0.7, 2.60, 2.36)]:
        se, si = error_stds(e, i, PHI, rho)
        rows += [(f"sigma_E, rho={rho}", pe, se), (f"sigma_I, rho={rho}", pi, si)]
    for name, y, p_std in [("GDP_E", e, 2.95), ("GDP_I", i, 2.81)]:
        z = pd.concat([y, d.d_unrate], axis=1).dropna()  # starts 1948Q2
        x = np.column_stack([np.ones(len(z)), z.d_unrate])
        res = z.iloc[:, 0] - x @ np.linalg.lstsq(x, z.iloc[:, 0], rcond=None)[0]
        rows += [(f"R2 on d(unemployment), {name}", 0.50, 1 - res.var() / z.iloc[:, 0].var()),
                 (f"residual std, {name}", p_std, res.std(ddof=2))]
    out = pd.DataFrame(rows, columns=["statistic", "paper", "replication"])
    out.to_csv(TABLES / "text_statistics.csv", index=False, float_format="%.3f")
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    FIGURES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    sample = build()
    figures(sample)
    statistics(sample)
