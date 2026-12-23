"""Table 1 and Figures 8-9, plus the no-autoregression robustness check."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from combine import combine
from data import FIGURES, TABLES, build
from msmodel import estimate

NAMES = ["mu_H", "mu_L", "sigma_H", "sigma_L", "beta", "p_muH", "p_muL", "p_sigmaH", "p_sigmaL"]
# Table 1 of the paper as printed: (median, 5%, 95%)
PAPER = {
    "GDP_E": [(3.50, 3.03, 4.12), (1.25, .34, 2.29), (4.82, 4.35, 5.43), (1.92, 1.55, 2.34),
              (.31, .17, .45), (.91, .82, .96), (.79, .64, .87), (.91, .83, .96), (.89, .81, .95)],
    "GDP_C": [(3.76, 2.97, 4.28), (.82, .17, 1.64), (4.64, 4.21, 5.13), (1.71, 1.74, 2.05),
              (.37, .27, .53), (.92, .85, .96), (.80, .67, .88), (.91, .83, .96), (.91, .85, .95)],
}


def plot(dates, rec, res, idx, ylabel, name):
    fig, ax = plt.subplots(figsize=(10, 4))
    lo, med, hi = res["GDP_C"]["probs"][:, idx]
    ax.fill_between(dates, 0, 1, where=rec > 0, color="0.75", label="NBER recession")
    ax.fill_between(dates, lo, hi, color="tab:blue", alpha=0.3, label="90% interval, $GDP_C$")
    ax.plot(dates, med, color="black", label="$GDP_C$")
    ax.plot(dates, res["GDP_E"]["probs"][1, idx], color="black", ls="--", lw=0.9, label="$GDP_E$")
    ax.set(ylim=(0, 1), ylabel=ylabel)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / f"{name}.png", dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=100_000)
    ap.add_argument("--burn", type=int, default=10_000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    FIGURES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    d = build()
    series = {"GDP_E": d.gdp_e, "GDP_C": combine(d.gdp_e, d.gdp_i)}
    rows, res, iid = [], {}, {}
    for name, y in series.items():
        for store, ar in ((res, True), (iid, False)):
            r = estimate(y.to_numpy(), a.draws, a.burn, seed=a.seed, ar=ar)
            store[name] = r
            q = np.quantile(r["draws"], [0.5, 0.05, 0.95], axis=0).T
            for j, par in enumerate(NAMES):
                if not ar and par == "beta":
                    continue
                paper = PAPER[name][j] if ar else (np.nan,) * 3
                rows.append([name, "AR(1)" if ar else "iid", par, *q[j], *paper, r["mode"][j]])
            print(f"{name} ar={ar}: acceptance theta {r['accept']:.2f}, p {r['accept_p']:.2f}")
    t = pd.DataFrame(rows, columns=["series", "model", "parameter", "median", "p05", "p95",
                                    "paper_median", "paper_p05", "paper_p95", "mode"])
    t.to_csv(TABLES / "table1.csv", index=False, float_format="%.3f")
    print(t.round(2).to_string(index=False))

    dates, rec = d.index[1:], d.recession.to_numpy()[1:]
    plot(dates, rec, res, 0, "P(low-mean regime)", "fig8")
    plot(dates, rec, res, 1, "P(high-volatility regime)", "fig9")
    plot(dates, rec, iid, 0, "P(low-mean regime), iid model", "fig8_iid")
    pd.DataFrame({f"{n}_{k}": res[n]["probs"][1, j] for n in res
                  for j, k in enumerate(["recession", "high_vol"])},
                 index=dates).to_csv(TABLES / "regime_probabilities.csv", float_format="%.4f",
                                     index_label="date")


if __name__ == "__main__":
    main()
