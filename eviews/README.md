# EViews version

**Not yet run**: it was written without access to EViews. Expect to fix syntax errors
on the first run.

Open `00_run_all.prg` in EViews (version 10 or later suggested) and click **Run**.
Keep the folder structure: data is read from `..\data\raw`, results go to `output\`.

The sampler is much slower in EViews than in Python. For a first run set
`!draws = 2000` and `!burn = 1000` in `03_regimes.prg`.

Check results against `../output/tables/`. Text statistics should match closely;
Table 1 only up to simulation error, since the random numbers differ.

Differences from the Python version: Figure 5 is drawn as lines (no 3-D surface),
and Figures 8-9 show the 5% and 95% bounds as lines.
