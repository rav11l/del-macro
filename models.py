"""DEL quarterly models. State ordering is output gap, annualized SA log inflation, policy rate."""
import numpy as np

TARGET = 100 * np.log(1.04)
NEUTRAL = 7.0
PHI_PI, PHI_X = 1.5, 0.4
QPM_GAMMA = 0.45

def stable(coefficients):
    """Moduli of companion eigenvalues for row-equation VAR lag matrices."""
    p, k, _ = coefficients.shape
    bottom = np.eye(k * (p - 1), k * p)
    return float(max(abs(np.linalg.eigvals(np.vstack((np.hstack(coefficients), bottom))))))

def fit_arima(y):
    """Conditional Gaussian BIC on identical level-prediction dates (t >= 4).
    Profile out intercept and AR terms for each invertible MA(1) grid point.
    """
    best = None
    start = 4
    for d in (0, 1):
        z = np.diff(y) if d else y.copy()
        offset = start - d
        for p in (0, 1, 2):
            dep = z[offset:]
            regs = [np.ones(len(dep))] if d == 0 else []
            regs.extend(z[offset-j:len(z)-j] for j in range(1, p+1))
            X = np.column_stack(regs) if regs else np.empty((len(dep), 0))
            raw = np.column_stack([dep, X])
            for theta in np.arange(-19, 20) / 20:
                f = raw.copy()
                for t in range(1, len(f)):
                    f[t] -= theta * f[t-1]
                coef = np.linalg.lstsq(f[:, 1:], f[:, 0], rcond=None)[0]
                ar = coef[-p:] if p else np.array([])
                if p and stable(ar[:, None, None]) >= 1:
                    continue
                eps = f[:, 0] - f[:, 1:] @ coef
                n = len(eps)
                bic = n * np.log(eps @ eps / n) + (len(coef) + (theta != 0) + 1) * np.log(n)
                if best is None or bic < best["bic"]:
                    best = dict(bic=float(bic), p=p, d=d, q=int(theta != 0), theta=float(theta),
                                intercept=float(coef[0]) if not d else 0., ar=ar, residuals=eps)
    return best

def arima_path(y, fit, h):
    z = list(np.diff(y) if fit["d"] else y)
    errors = fit["residuals"]
    out = []
    for t in range(h):
        value = fit["intercept"] + sum(a * z[-j] for j, a in enumerate(fit["ar"], 1))
        if t == 0:
            value += fit["theta"] * errors[-1]
        z.append(value)
        out.append(value)
    return y[-1] + np.cumsum(out) if fit["d"] else np.array(out)

def fit_var(z):
    """Choose stable VAR(1..3) by BIC on the same response dates."""
    candidates = []
    for p in (1, 2, 3):
        rows = np.column_stack([np.ones(len(z)-3)] + [z[3-j:len(z)-j] for j in range(1, p+1)])
        coef = np.linalg.lstsq(rows, z[3:], rcond=None)[0]
        mats = np.stack([b.T for b in np.split(coef[1:], p)])
        radius = stable(mats)
        if radius >= 1:
            continue
        resid = z[3:] - rows @ coef
        n, k = resid.shape
        cov = resid.T @ resid / n
        bic = n * np.linalg.slogdet(cov)[1] + coef.size * np.log(n)
        candidates.append(dict(p=p, intercept=coef[0], mats=mats, radius=radius, bic=float(bic),
                               chol=np.linalg.cholesky(cov), residuals=resid))
    if not candidates:
        raise ValueError("No stable candidate VAR")
    return min(candidates, key=lambda item: item["bic"])

def var_path(z, model, h, shock=0.):
    hist = list(z)
    for t in range(h):
        nxt = model["intercept"] + sum(a @ hist[-j] for j, a in enumerate(model["mats"], 1))
        if t == 0:
            nxt = nxt + model["chol"][:, 2] * shock / model["chol"][2, 2]
        hist.append(nxt)
    return np.array(hist[-h:])

def variance_shares(model, h):
    ma = [np.eye(3)]
    contributions = np.zeros((3, 3))
    rows = []
    for t in range(h):
        if t:
            ma.append(sum(a @ ma[t-j] for j, a in enumerate(model["mats"], 1) if j <= t))
        contributions += (ma[t] @ model["chol"]) ** 2
        rows.append(contributions / contributions.sum(axis=1, keepdims=True))
    return np.array(rows)

def nk_solution():
    """Closed-form RE solution for three independent AR(1) shocks, in annual rate units."""
    beta, a, k = .99, .25, .40
    persistence = np.array([.65, .50, .65])
    current = np.array([[1+a*PHI_X, a*PHI_PI], [-k, 1.]])
    lead = np.array([[1., a], [0., beta]])
    impact = np.array([[1., 0., -a], [0., 1., 0.]])
    roots = np.linalg.eigvals(np.linalg.solve(lead, current))
    if not np.all(np.abs(roots) > 1):
        raise ValueError("Blanchard-Kahn determinacy failed")
    cols = [np.linalg.solve(current - rho*lead, col) for rho, col in zip(persistence, impact.T)]
    xy = np.column_stack(cols)
    f = np.vstack([xy, np.array([PHI_X, PHI_PI]) @ xy + [0., 0., 1.]])
    return f, persistence, abs(roots)

def dsge_path(init, h, shock=0.):
    f, persistence, _ = nk_solution()
    center = np.array([0., TARGET, NEUTRAL])
    state = np.linalg.solve(f, init-center)
    out = []
    for t in range(h):
        state = state * persistence
        if t == 0:
            state[2] += shock / f[2,2]
        out.append(center + f @ state)
    return np.array(out)

def qpm_path(init, h, shock=0., gamma=QPM_GAMMA):
    """Adaptive expectations and convex Phillips curve. Shocks enter the rate rule once."""
    x, pi, rate = init
    out = []
    for t in range(h):
        expected = TARGET + .55 * (pi - TARGET)
        real_gap = (rate - NEUTRAL) - (expected - TARGET)
        x = .65 * x - .25 * real_gap
        log_cosh = np.logaddexp(x, -x) - np.log(2)
        pi = expected + .70*x + gamma*log_cosh
        desired_rate = NEUTRAL + PHI_PI * (pi-TARGET) + PHI_X*x
        rate = .75*rate + .25*desired_rate + (shock if t == 0 else 0.)
        out.append((x, pi, rate))
    return np.array(out)
