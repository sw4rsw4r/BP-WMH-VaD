"""Two-exposure Q and Qhet MVMR. Sanderson et al., doi:10.1002/sim.9133.

The input SNPs are assumed mutually independent. GWAS estimation errors
for the outcome are assumed independent of both sets of exposure errors.
rho is their within-SNP BP-WMH exposure-error correlation. tau2 is a
nonnegative additive between-SNP variance on the outcome coefficient scale.
"""
import numpy as np
from scipy.optimize import least_squares, brentq


def _parts(theta, tau2, x, y, vy, cov):
    """Q, negative half-gradient, and negative half-Hessian w.r.t. beta."""
    r = y - x @ theta
    u = cov @ theta
    v = vy + u @ theta + tau2
    w = 1.0 / v
    t = r * w
    q = r @ t
    score = x.T @ t + u.T @ (t*t)
    j = x + 2 * t[:,None] * u
    deriv = np.einsum("ijk,i->jk", cov, t*t) - j.T @ (j*w[:,None])
    dtau = -(j.T @ (t*w))
    return q, score, deriv, dtau, -(t @ t)


def _min_beta(theta, tau2, x, y, vy, cov):
    """Newton iteration with nonlinear least squares as a fallback."""
    for _ in range(12):
        q, score, deriv, *_ = _parts(theta, tau2, x, y, vy, cov)
        if deriv[0,0] >= 0 or np.linalg.det(deriv) <= 0:
            break
        delta = np.linalg.solve(deriv, score)
        if np.max(np.abs(delta)) < 1e-10:
            return theta, q
        theta = theta - delta

    def standardized(b):
        u = cov @ b
        return (y - x @ b) / np.sqrt(vy + u @ b + tau2)

    def jacobian(b):
        u = cov @ b
        var = vy + u @ b + tau2
        return -(x + ((y - x @ b)/var)[:,None] * u) / np.sqrt(var)[:,None]

    alt = least_squares(standardized, theta, jac=jacobian, ftol=1e-14, xtol=1e-14,
                        gtol=1e-12, max_nfev=300)
    q, score, deriv, *_ = _parts(alt.x, tau2, x, y, vy, cov)
    if (not alt.success or np.linalg.eigvalsh(deriv).max() >= 0 or
            np.max(np.abs(np.linalg.solve(deriv, score))) > 1e-6):
        raise RuntimeError("No finite local Q minimum")
    return alt.x, q


def _random_beta(theta, x, y, vy, cov):
    """Solve Q=L-2 and the two score equations with positive tau squared."""
    target = len(y) - 2
    start = theta.copy()
    tau2 = 0.
    for _ in range(16):
        q, score, d, s_tau, q_tau = _parts(theta, tau2, x, y, vy, cov)
        if d[0,0] >= 0 or np.linalg.det(d) <= 0 or q_tau >= 0:
            break
        # Exact Newton step via block elimination.
        dtau = (q - target + 2*score @ np.linalg.solve(d, score)) / (
                    q_tau + 2*score @ np.linalg.solve(d, s_tau))
        delta = np.linalg.solve(d, score - s_tau*dtau)
        if abs(q-target) < 1e-8 and np.max(np.abs(delta)) < 1e-10:
            return theta, tau2
        theta = theta - delta
        tau2 -= dtau
        if tau2 < 0:
            break

    def profile(t):
        return _min_beta(start, t, x, y, vy, cov)[1]-target

    upper = np.sum((y-x@start)**2) / target
    tau2 = brentq(profile, 0., upper, xtol=1e-15)
    return _min_beta(start, tau2, x, y, vy, cov)[0], tau2


def fit(x, sx, y, sy, rho=0.):
    """Return rows Q and Qhet. Columns are direct BP coefficient, WMH coefficient, tau2.

    x and sx have shape (n, 2) with BP associations per 10 mmHg then WMH.
    y and sy have shape (n,) with log-odds associations and standard errors.
    """
    x, sx, y, sy = (np.asarray(z, dtype=float) for z in (x, sx, y, sy))
    if (len(y) <= 2 or y.ndim != 1 or x.shape != (len(y),2) or
            sx.shape != x.shape or sy.shape != y.shape or not -1 < rho < 1 or
            np.min(sy) <= 0 or np.min(sx) < 0 or
            not all(np.isfinite(z).all() for z in (x,sx,y,sy))):
        raise ValueError("Invalid SNP association matrix, SE or rho")
    vy = sy**2
    cov = np.empty((len(y), 2, 2))
    cov[:,0,0], cov[:,1,1] = sx[:,0]**2, sx[:,1]**2
    cov[:,0,1] = cov[:,1,0] = rho*sx[:,0]*sx[:,1]
    w = x.T / vy
    ivw = np.linalg.solve(w@x, w@y)
    b, q = _min_beta(ivw, 0., x, y, vy, cov)
    bh, tau2 = (b, 0.) if q <= len(y)-2 else _random_beta(b, x, y, vy, cov)
    return np.array([[b[0], b[1], 0.], [bh[0], bh[1], tau2]])
