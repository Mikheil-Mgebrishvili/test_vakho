import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import combine as c
import msmodel as ms
from data import build


def test_weights():
    assert c.optimal_weight(1.1) == pytest.approx(0.45, abs=0.005)
    assert c.optimal_weight(1.1, 0.45) == pytest.approx(0.41, abs=0.005)
    lam = np.linspace(0, 1, 100001)
    assert lam[np.argmin(c.variance_ratio(lam, 1.3, 0.5))] == pytest.approx(
        c.optimal_weight(1.3, 0.5), abs=1e-4)


def test_data_matches_paper():
    d = build()
    assert len(d) == 250
    assert (d.gdp_e - d.gdp_i).std() == pytest.approx(1.93, abs=0.02)


def test_filter_and_smoother():
    y = build().gdp_e.to_numpy()
    T, init = ms.system(ms.P0)
    np.testing.assert_allclose(T.sum(1), 1)
    assert init.sum() == pytest.approx(1)
    filt, pred, ll = ms.hamilton(ms.densities(y, ms.THETA0), T, init)
    sm = ms.smooth(filt, pred, T)
    np.testing.assert_allclose(sm.sum(1), 1)
    np.testing.assert_allclose(sm[-1], filt[-1])
    assert np.isfinite(ll)


def test_sampler_recovers_simulated_parameters():
    rng = np.random.default_rng(1)
    theta, p = np.array([4.0, 0.0, 3.0, 1.0, 0.3]), [0.9, 0.8, 0.95, 0.95]
    pm, pv = ms.chain(*p[:2]), ms.chain(*p[2:])
    m, v, y = 0, 0, [theta[0]]
    for _ in range(1500):
        lag, m, v = m, rng.choice(2, p=pm[m]), rng.choice(2, p=pv[v])
        y.append(theta[m] + theta[4] * (y[-1] - theta[lag]) + theta[2 + v] * rng.standard_normal())
    r = ms.estimate(np.array(y), draws=4000, burn=2000)
    np.testing.assert_allclose(np.median(r["draws"], 0)[:5], theta, atol=0.4)
