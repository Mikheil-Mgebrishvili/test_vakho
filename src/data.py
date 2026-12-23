"""Download the data vintage and build the estimation sample."""
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW, PROC = ROOT / "data/raw", ROOT / "data/processed"
TABLES, FIGURES = ROOT / "output/tables", ROOT / "output/figures"
VINTAGE = "2009-12-22"  # third estimate of 2009Q3
ALFRED = "https://alfred.stlouisfed.org/graph/alfredgraph.csv?id={}&vintage_date=" + VINTAGE
# USREC is not revised within the sample
SERIES = {s: ALFRED.format(s) for s in
          ["GDP", "GDPC1", "GNP", "NICUR", "COFC", "GDPDEF", "UNRATE"]}
SERIES["USREC"] = "https://fred.stlouisfed.org/graph/fredgraph.csv?id=USREC&coed=2009-09-01"


def load(name):
    path = RAW / f"{name}.csv"
    if not path.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        text = subprocess.run(["curl", "-fsSL", "-m", "120", SERIES[name]],
                              check=True, capture_output=True, text=True).stdout
        if not text.startswith(("observation_date", "DATE")):
            raise RuntimeError(f"unexpected response for {name}")
        path.write_text(text)
    s = pd.read_csv(path, index_col=0, parse_dates=True, na_values=".")
    return s.iloc[:, 0].dropna()


def growth(level):
    """Annualized compounded quarterly growth, percent."""
    return 100 * ((level / level.shift()) ** 4 - 1)


def build():
    d = {n: load(n) for n in ["GDP", "GDPC1", "GNP", "NICUR", "COFC", "GDPDEF"]}
    # GDI = GDP - statistical discrepancy, with discrepancy = GNP - CFC - NI
    gdi = d["GDP"] - d["GNP"] + d["COFC"] + d["NICUR"]
    out = pd.DataFrame({
        "gdp_e": growth(d["GDPC1"]),
        "gdp_i": growth(gdi / d["GDPDEF"]),  # same deflator as expenditure side
    })
    out["unrate"] = load("UNRATE").resample("QS").mean()
    out["d_unrate"] = out["unrate"] - out["unrate"].shift()
    out["recession"] = load("USREC").resample("QS").max()
    out = out.loc["1947-04-01":"2009-07-01"]
    PROC.mkdir(parents=True, exist_ok=True)
    out.to_csv(PROC / "sample.csv", index_label="date")
    return out


if __name__ == "__main__":
    print(build().describe().round(3))
