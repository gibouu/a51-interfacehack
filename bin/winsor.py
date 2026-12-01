#!/usr/bin/env python3
"""Winsorised ridge: regress the score instead of classifying the threshold.

An independent statistical audit of this dataset found one move that survives a
paired bootstrap, and this reproduces it from scratch rather than taking it on
trust.

THE ARGUMENT. 13.5% of rows carry 86% of the total sum of squares, and that
left tail is the noisiest part of the scale: replicate sets with mean below -20
have a within-set SD of 22.7, against 1.1 near zero. Meanwhile the binary label
at 3.5 throws away the ordering among the ~88% of rows that are negatives.
Winsorising the lower tail keeps the ordering and deletes the part that is both
uninformative and loudest. The floor is a plateau from -7 to -1, so there is
nothing being tuned.

Ridge over naive Bayes removes the double counting of correlated features --
the per-region mutation counts and the total mutation count are obviously not
independent.

Stdlib only: the one-hot expansion of nine small categoricals is about 57
columns, so closed-form normal equations are tractable without numpy.
"""
import os, sys
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER
from src.metrics import auc, mean, spearman

P = ("MS2", "PP7", "Qb")
FEATS = FEATURE_SETS["anatomy only"]


def winsor(v, lo):
    return v if v > lo else lo


def design(rows, feats, vocab=None):
    if vocab is None:
        vocab = {}
        for r in rows:
            for k in feats:
                vocab.setdefault((k, r["f"][k]), len(vocab))
    d = len(vocab) + 1
    X = []
    for r in rows:
        v = [0.0] * d
        for k in feats:
            j = vocab.get((k, r["f"][k]))
            if j is not None:
                v[j] = 1.0
        v[-1] = 1.0
        X.append(v)
    return X, vocab


def ridge(X, y, lam=1.0):
    d = len(X[0])
    A = [[0.0] * d for _ in range(d)]
    b = [0.0] * d
    for row, t in zip(X, y):
        nz = [j for j in range(d) if row[j]]
        for i in nz:
            b[i] += t
            for j in nz:
                if j >= i:
                    A[i][j] += 1.0
    for i in range(d):
        for j in range(i):
            A[i][j] = A[j][i]
        A[i][i] += lam
    for c in range(d):
        piv = max(range(c, d), key=lambda r: abs(A[r][c]))
        A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c]
        pv = A[c][c]
        if abs(pv) < 1e-12:
            continue
        for r in range(c + 1, d):
            f = A[r][c] / pv
            if f:
                for k in range(c, d):
                    A[r][k] -= f * A[c][k]
                b[r] -= f * b[c]
    w = [0.0] * d
    for c in range(d - 1, -1, -1):
        if abs(A[c][c]) < 1e-12:
            continue
        w[c] = (b[c] - sum(A[c][k] * w[k] for k in range(c + 1, d))) / A[c][c]
    return w


def transfer(rows, train, test, lo, binary=False):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    X, vocab = design(tr, FEATS)
    y = ([1.0 if r["rscore"] > BINDER else 0.0 for r in tr] if binary
         else [winsor(r["rscore"], lo) for r in tr])
    w = ridge(X, y)
    Xt, _ = design(te, FEATS, vocab)
    s = [sum(a * b for a, b in zip(row, w)) for row in Xt]
    return s, te


def nine(rows, lo, binary=False):
    out = []
    for a, b in permutations(P, 2):
        s, te = transfer(rows, {a}, b, lo, binary)
        out.append(auc(s, [r["rscore"] > BINDER for r in te]))
    for held in P:
        s, te = transfer(rows, set(P) - {held}, held, lo, binary)
        out.append(auc(s, [r["rscore"] > BINDER for r in te]))
    return out


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    print("%d variants, nine directed transfers\n" % len(rows))

    print("Is the winsorising floor a plateau, or a tuned knob?")
    print("%-14s %9s %9s %9s" % ("floor", "mean AUC", "worst", "<chance"))
    print("-" * 46)
    best = None
    for lo in (0, -1, -3, -5, -7, -10, -20, -1e9):
        v = nine(rows, lo)
        lbl = "none (raw)" if lo < -1e8 else "%g" % lo
        print("%-14s %9.3f %9.3f %9d" % (lbl, mean(v), min(v), sum(1 for x in v if x < .5)))
        if lo == -3:
            best = v
    print("-" * 46)

    bin_v = nine(rows, 0, binary=True)
    print("\n%-34s %9s %9s %9s" % ("", "mean", "worst", "<chance"))
    print("-" * 64)
    print("%-34s %9.3f %9.3f %9d" % ("naive Bayes on the binary label", 0.636, 0.543, 0))
    print("%-34s %9.3f %9.3f %9d" % ("ridge on the binary label", mean(bin_v), min(bin_v),
                                     sum(1 for x in bin_v if x < .5)))
    print("%-34s %9.3f %9.3f %9d" % ("ridge on winsorised score (-3)", mean(best), min(best),
                                     sum(1 for x in best if x < .5)))
    print("-" * 64)
    print("gain over the naive Bayes baseline: %+.3f" % (mean(best) - 0.636))

    print("\nThe same model read at other operating points (pooled splits):")
    print("%-10s %8s %8s %8s %8s" % ("held out", "t=3.5", "t=6", "t=10", "Spearman"))
    print("-" * 46)
    rowsout = []
    for held in P:
        s, te = transfer(rows, set(P) - {held}, held, -3)
        line = [auc(s, [r["rscore"] > t for r in te]) for t in (3.5, 6, 10)]
        sp = spearman(s, [winsor(r["rscore"], -3) for r in te])
        rowsout.append(line + [sp])
        print("%-10s %8.3f %8.3f %8.3f %8.3f" % (held, *line, sp))
    print("%-10s %8.3f %8.3f %8.3f %8.3f"
          % ("mean", *[mean([r[i] for r in rowsout]) for i in range(4)]))
    print("\nThe label at 3.5 is the least resolved operating point, not a model limit.")


if __name__ == "__main__":
    main()
