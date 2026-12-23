"""Markov-switching AR(1) with switching mean and variance (appendix A).

Regime index 0 = high, 1 = low, for both the mean and the volatility chain.
theta = (mu_H, mu_L, sigma_H, sigma_L, beta); p = (p_muH, p_muL, p_sH, p_sL).
The filter state is (m_t, m_{t-1}, v_t), coded 4*m + 2*m_lag + v.
"""
import numpy as np
from numba import njit
from scipy.optimize import minimize

M = np.arange(8) // 4
L = (np.arange(8) // 2) % 2
V = np.arange(8) % 2
BETA_A, BETA_B = 25.0, 5.0
THETA0 = np.array([3.5, 1.0, 4.8, 1.9, 0.3])
P0 = np.array([0.9, 0.8, 0.9, 0.9])


def chain(stay_h, stay_l):
    return np.array([[stay_h, 1 - stay_h], [1 - stay_l, stay_l]])


def ergodic(stay_h, stay_l):
    h = (1 - stay_l) / (2 - stay_h - stay_l)
    return np.array([h, 1 - h])


def system(p):
    """8x8 transition matrix and initial distribution of the filter state."""
    pm, pv = chain(p[0], p[1]), chain(p[2], p[3])
    T = pm[M[:, None], M[None, :]] * pv[V[:, None], V[None, :]] * (L[None, :] == M[:, None])
    em, ev = ergodic(p[0], p[1]), ergodic(p[2], p[3])
    init = em[L] * pm[L, M] * ev[V]
    return T, init


def densities(y, theta):
    mu, sig, beta = theta[:2], theta[2:4], theta[4]
    e = (y[1:, None] - mu[M]) - beta * (y[:-1, None] - mu[L])
    s = sig[V]
    return np.exp(-0.5 * (e / s) ** 2) / (s * np.sqrt(2 * np.pi))


@njit(cache=True)
def hamilton(dens, T, init):
    n = dens.shape[0]
    filt, pred = np.empty((n, 8)), np.empty((n, 8))
    prior, ll = init.copy(), 0.0
    for t in range(n):
        pred[t] = prior
        joint = prior * dens[t]
        c = joint.sum()
        ll += np.log(c)
        filt[t] = joint / c
        for j in range(8):
            a = 0.0
            for k in range(8):
                a += filt[t, k] * T[k, j]
            prior[j] = a
    return filt, pred, ll


@njit(cache=True)
def sample_states(filt, T, u):
    """Backward sampling (Carter-Kohn)."""
    n = filt.shape[0]
    s = np.empty(n, np.int64)
    w = filt[n - 1].copy()
    for t in range(n - 1, -1, -1):
        if t < n - 1:
            w = filt[t] * T[:, s[t + 1]]
        target, acc, k = u[t] * w.sum(), w[0], 0
        while acc < target and k < 7:
            k += 1
            acc += w[k]
        s[t] = k
    return s


@njit(cache=True)
def smooth(filt, pred, T):
    n = filt.shape[0]
    sm = filt.copy()
    for t in range(n - 2, -1, -1):
        for k in range(8):
            a = 0.0
            for j in range(8):
                if pred[t + 1, j] > 0:
                    a += T[k, j] * sm[t + 1, j] / pred[t + 1, j]
            sm[t, k] = filt[t, k] * a
    return sm


def log_prior_theta(theta, ar=True):
    muh, mul, sh, sl, beta = theta
    gap = muh - mul
    if gap <= 0 or sh <= 0 or sl <= 0:
        return -np.inf
    lp = -mul**2 / (2 * 0.5)                      # mu_L ~ N(0, var 0.5)
    lp += 3 * np.log(gap) - gap / 0.5             # gap ~ Gamma(mean 2, sd 1)
    for sig, s in ((sh, 2.0), (sl, 1.0)):         # InvGamma(s, nu=2)
        lp += -3 * np.log(sig) - s**2 / sig**2
    if ar:
        lp += -beta**2 / 2
    return lp


def log_prior_p(p):
    return np.sum((BETA_A - 1) * np.log(p) + (BETA_B - 1) * np.log1p(-p))


def posterior_mode(y, ar=True):
    k = 5 if ar else 4

    def neg(x):
        theta = x[:k] if ar else np.append(x[:k], 0.0)
        p = x[k:]
        if np.any(p <= 0.01) or np.any(p >= 0.99):
            return 1e10
        lp = log_prior_theta(theta, ar) + log_prior_p(p)
        if not np.isfinite(lp):
            return 1e10
        T, init = system(p)
        ll = hamilton(densities(y, theta), T, init)[2]
        return -(ll + lp)

    x0 = np.concatenate([THETA0[:k], P0])
    opts = dict(xatol=1e-7, fatol=1e-9, maxiter=20000, maxfev=20000)
    res = minimize(neg, x0, method="Nelder-Mead", options=opts)
    res = minimize(neg, res.x, method="Nelder-Mead", options=opts)
    x, n, h = res.x, len(res.x), 1e-3
    E = np.eye(n) * h
    H = np.array([[(neg(x + E[i] + E[j]) - neg(x + E[i] - E[j]) - neg(x - E[i] + E[j])
                    + neg(x - E[i] - E[j])) / (4 * h * h) for j in range(n)] for i in range(n)])
    omega = np.linalg.inv(H)[:k, :k]
    np.linalg.cholesky(omega)  # fails loudly if the mode is not a proper maximum
    theta = x[:k] if ar else np.append(x[:k], 0.0)
    return theta, x[k:], omega


def estimate(y, draws=100_000, burn=10_000, thin=50, seed=0, ar=True):
    rng = np.random.default_rng(seed)
    theta, p, omega = posterior_mode(y, ar)
    mode = np.concatenate([theta, p])
    k = 5 if ar else 4
    chol, c = np.linalg.cholesky(omega), 0.5
    n = len(y) - 1
    out = np.empty((draws, 9))
    accepted = window = 0
    acc_p = 0

    def loglik(th, s):
        mu, sig = th[:2], th[2:4]
        m, lag, v = s // 4, (s // 2) % 2, s % 2
        e = (y[1:] - mu[m]) - th[4] * (y[:-1] - mu[lag])
        sd = sig[v]
        return -np.sum(np.log(sd) + 0.5 * (e / sd) ** 2)

    for i in range(burn + draws):
        # 1. states
        T, init = system(p)
        filt = hamilton(densities(y, theta), T, init)[0]
        s = sample_states(filt, T, rng.random(n))
        # 2. transition probabilities: Beta proposal, MH correction for initial state
        m = np.concatenate([[(s[0] // 2) % 2], s // 4])
        v = s % 2
        new = np.empty(4)
        for j, seq in ((0, m), (2, v)):
            counts = np.bincount(2 * seq[:-1] + seq[1:], minlength=4)
            new[j] = rng.beta(BETA_A + counts[0], BETA_B + counts[1])
            new[j + 1] = rng.beta(BETA_A + counts[3], BETA_B + counts[2])
            ratio = ergodic(new[j], new[j + 1])[seq[0]] / ergodic(p[j], p[j + 1])[seq[0]]
            if rng.random() < ratio:
                p[j:j + 2] = new[j:j + 2]
                acc_p += 1
        # 3. theta: random-walk Metropolis
        prop = theta.copy()
        prop[:k] += c * chol @ rng.standard_normal(k)
        lp = log_prior_theta(prop, ar)
        if np.isfinite(lp):
            diff = lp + loglik(prop, s) - log_prior_theta(theta, ar) - loglik(theta, s)
            if np.log(rng.random()) < diff:
                theta = prop
                window += 1
                accepted += i >= burn
        if i < burn:
            if (i + 1) % 200 == 0:  # tune the scale toward 40% acceptance
                c *= np.exp(window / 200 - 0.4)
                window = 0
        else:
            out[i - burn] = np.concatenate([theta, p])

    probs = []
    for row in out[::thin]:
        T, init = system(row[5:])
        filt, pred, _ = hamilton(densities(y, row[:5]), T, init)
        sm = smooth(filt, pred, T)
        probs.append([sm[:, M == 1].sum(1), sm[:, V == 0].sum(1)])
    probs = np.array(probs)  # (draws, {low mean, high vol}, T-1)
    return dict(draws=out, mode=mode, accept=accepted / draws,
                accept_p=acc_p / (2 * (burn + draws)),
                probs=np.quantile(probs, [0.05, 0.5, 0.95], axis=0))
