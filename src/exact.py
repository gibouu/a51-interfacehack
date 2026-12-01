"""Exact statistics, so nothing in this repo's headline claims is sampled.

Everything here is closed form: regularized incomplete beta by continued
fraction, inverted by bisection. That gives exact F quantiles (for ICC
intervals), exact Clopper-Pearson binomial intervals, and an exact two-sided
binomial test (for McNemar). No scipy, no bootstrap, no seed.
"""
import math


def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 300, 3e-16, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < FPMIN:
        d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < EPS:
            break
    return h


def betai(a, b, x):
    """Regularized incomplete beta I_x(a,b)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    bt = math.exp(lb + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def betainv(p, a, b):
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if betai(a, b, mid) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def fquantile(p, d1, d2):
    x = betainv(p, d1 / 2.0, d2 / 2.0)
    return (d2 * x) / (d1 * (1.0 - x)) if x < 1 else float("inf")


def icc_exact(groups, alpha=0.05):
    """ICC(1,1) with an exact F interval. Returns (icc, lo, hi)."""
    N = sum(len(v) for v in groups)
    m = len(groups)
    gm = sum(sum(v) for v in groups) / N
    msb = sum(len(v) * (sum(v) / len(v) - gm) ** 2 for v in groups) / (m - 1)
    msw = sum(sum((x - sum(v) / len(v)) ** 2 for x in v) for v in groups) / (N - m)
    k0 = (N - sum(len(v) ** 2 for v in groups) / N) / (m - 1)
    icc = (msb - msw) / (msb + (k0 - 1) * msw)
    F = msb / msw
    fl = F / fquantile(1 - alpha / 2, m - 1, N - m)
    fu = F * fquantile(1 - alpha / 2, N - m, m - 1)
    return icc, (fl - 1) / (fl + k0 - 1), (fu - 1) / (fu + k0 - 1)


def clopper_pearson(k, n, alpha=0.05):
    """Exact binomial interval for k successes in n."""
    lo = 0.0 if k == 0 else betainv(alpha / 2, k, n - k + 1)
    hi = 1.0 if k == n else betainv(1 - alpha / 2, k + 1, n - k)
    return lo, hi


def binom_two_sided(b, n):
    """Exact two-sided binomial test against p = 0.5. McNemar's exact form."""
    if n == 0:
        return 1.0
    def pmf(k):
        return math.exp(math.lgamma(n + 1) - math.lgamma(k + 1)
                        - math.lgamma(n - k + 1) - n * math.log(2))
    t = pmf(b) * (1 + 1e-9)
    return min(1.0, sum(pmf(k) for k in range(n + 1) if pmf(k) <= t))


def double_entry_pearson(pairs):
    """Order-invariant correlation: enter every pair both ways round. Exactly
    the expectation of randomising orientation, with no randomness. This is
    what exposes a correlation computed on consistently-sorted pairs."""
    x = [p for p, _ in pairs] + [q for _, q in pairs]
    y = [q for _, q in pairs] + [p for p, _ in pairs]
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    dx = sum((a - mx) ** 2 for a in x) ** 0.5
    dy = sum((b - my) ** 2 for b in y) ** 0.5
    return num / (dx * dy)
