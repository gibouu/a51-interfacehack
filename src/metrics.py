"""Metrics. Stdlib only, so there is nothing to install and nothing to version."""
import math


def _ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    rk = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            rk[order[k]] = avg
        i = j + 1
    return rk


def pearson(a, b):
    n = len(a)
    if n < 3:
        return float("nan")
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = sum((x - ma) ** 2 for x in a) ** 0.5
    db = sum((y - mb) ** 2 for y in b) ** 0.5
    return num / (da * db) if da and db else float("nan")


def spearman(a, b):
    return pearson(_ranks(a), _ranks(b))


def auc(score, label):
    """Probability a random positive outranks a random negative. Ties shared."""
    pos = [s for s, y in zip(score, label) if y]
    neg = [s for s, y in zip(score, label) if not y]
    if not pos or not neg:
        return float("nan")
    allv = sorted(pos + neg)
    rk, i = {}, 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        for k in range(i, j + 1):
            rk[allv[k]] = (i + j) / 2 + 1
        i = j + 1
    return (sum(rk[s] for s in pos) - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def icc11(groups):
    """One-way random effects ICC. The order-invariant reliability estimator —
    unlike a correlation over (first, second), it cannot be inflated by
    consistently orienting each pair."""
    N = sum(len(v) for v in groups)
    m = len(groups)
    if m < 2 or N <= m:
        return float("nan")
    gm = sum(sum(v) for v in groups) / N
    msb = sum(len(v) * (sum(v) / len(v) - gm) ** 2 for v in groups) / (m - 1)
    msw = sum(sum((x - sum(v) / len(v)) ** 2 for x in v) for v in groups) / (N - m)
    k0 = (N - sum(len(v) ** 2 for v in groups) / N) / (m - 1)
    d = msb + (k0 - 1) * msw
    return (msb - msw) / d if d else float("nan")


def quantile(xs, p):
    s = sorted(xs)
    return s[min(len(s) - 1, max(0, int(p * len(s))))]


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")
