"""Combination weights and error variances (sections 2 and 3)."""
import numpy as np

PHI, RHO = 1.1, 0.45  # benchmark calibration


def optimal_weight(phi, rho=0.0):
    """Weight on GDP_E minimizing the combined error variance."""
    return (1 - phi * rho) / (1 + phi**2 - 2 * phi * rho)


def variance_ratio(lam, phi, rho=0.0):
    """var(e_C) / var(e_E)."""
    return lam**2 + (1 - lam) ** 2 / phi**2 + 2 * lam * (1 - lam) * rho / phi


def error_stds(e, i, phi, rho):
    """(sigma_E, sigma_I) implied by the data and (phi, rho), eq. (8)."""
    n = np.cov(e, i)[0, 1] - 0.5 * (np.var(e, ddof=1) + np.var(i, ddof=1))
    d = rho * phi - 0.5 * (1 + phi**2)
    s_i = np.sqrt(n / d)
    return phi * s_i, s_i


def combine(e, i, lam=None):
    lam = optimal_weight(PHI, RHO) if lam is None else lam
    return lam * e + (1 - lam) * i
