# Replication: Improving GDP Measurement

Aruoba, Diebold, Nalewaik, Schorfheide and Song (2011), "Improving GDP Measurement:
A Forecast Combination Perspective", [NBER Working Paper 17421](https://doi.org/10.3386/w17421).

## Run

```bash
pip install -r requirements.txt
```

```bash
make
```

`make` builds the sample, all figures and tables, and runs the tests (a few minutes).
The downloaded series are committed in `data/raw/`, so it runs offline.

## Layout

| Path | Contents |
|---|---|
| `src/data.py` | Download and sample construction |
| `src/combine.py` | Optimal weights, variance ratios, implied error variances |
| `src/run_combination.py` | Figures 1–7, statistics quoted in the text |
| `src/msmodel.py` | Regime-switching model, Metropolis-within-Gibbs sampler |
| `src/run_regimes.py` | Table 1, Figures 8–9, no-AR robustness check |
| `output/` | Results |
| `eviews/` | EViews version (not yet run) |

## Data

ALFRED vintage **2009-12-22**, 1947Q2–2009Q3 (250 quarters).

- `GDP_E`: growth of real GDP (`GDPC1`).
- `GDP_I`: nominal GDI = `GDP − GNP + COFC + NICUR`, deflated by `GDPDEF`.
- Growth is annualized and compounded.
- NBER recessions: FRED `USREC`. Unemployment: `UNRATE`.

The paper does not state its vintage. This one was chosen because it reproduces
std(GDP_E − GDP_I): 1.938 here, 1.93 in the paper.

## Results

- **Text statistics** (`output/tables/text_statistics.csv`): weights 0.452 and 0.414
  (paper 0.45, 0.41); implied error standard deviations within 0.01.
  Largest gap: R² on unemployment changes for GDP_I, 0.54 (paper "around 0.50").
- **Table 1** (`output/tables/table1.csv`): β, σ and transition probabilities are
  close to the paper. All paper medians for GDP_E lie inside our 90% intervals, and
  vice versa. µ_H and µ_L run higher than the paper's: GDP_E µ_H 3.72 (3.50),
  GDP_C µ_L 1.08 (0.82). A second seed gives the same medians to within 0.02.
- **Findings reproduced**: µ_L is lower and β higher for GDP_C than for GDP_E; the
  regime-mean gap is wider for GDP_C; high-volatility probabilities around 2000 rise
  for GDP_E but not GDP_C.
- **Weaker**: the paper says 2007Q3 GDP_C is "close to zero"; here it is about 0.9.

## Choices the paper leaves open

- InvGamma(s, ν) is read as p(σ) ∝ σ^-(ν+1) exp(−νs²/2σ²).
- Gamma(2,1) and Normal(0,0.5) are read as (mean, sd) = (2, 1) and variance 0.5,
  following the text.
- 10,000 burn-in draws, then 100,000 kept; the proposal scale is tuned in burn-in.
- Regime probabilities use every 50th draw. Likelihoods condition on the first observation.
- Table 1 prints a GDP_C σ_L median (1.71) below its own 5% bound (1.74): a typo in the paper.

Section 5 (extensions) has no empirical results to replicate.
The paper PDF is not committed (`paper/` is git-ignored).
