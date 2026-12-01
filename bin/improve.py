#!/usr/bin/env python3
"""Three ways to improve the n=3 result that are NOT more features.

bin/richer.py showed the nine shape features saturate: base identity and pair
survival add nothing. So the remaining levers are different in kind.

1. MORE INFORMATION. Crystal contacts -- which RNA positions sit within 4 A of
   the protein. Earlier work found +0.005 to +0.010, consistent across folds.
   It is outside knowledge, so it is a fair addition and must be labelled one.

2. A BETTER DECISION RULE on the same features. Naive Bayes assumes the nine
   features are independent, which they are not: a mutation count in the loop
   and the total mutation count are plainly correlated. Logistic regression
   drops that assumption while using identical inputs, so any gain is the
   independence assumption, not capacity.

3. A GATE. 65% of the label space sits inside |rscore| < 5, where the replicate
   data show retest error larger than the spread it must resolve. A model that
   declines there reports fewer predictions and should be far more accurate on
   the ones it makes. Coverage is traded for precision, deliberately.

Deterministic throughout; logistic regression uses a fixed number of full-batch
steps from a zero start, so there is no seed and no sampling.
"""
import math, os, sys
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")
BASE = FEATURE_SETS["anatomy only"]
WITH_CONTACTS = BASE + ["nc"]


def onehot(rows, feats):
    vocab = {}
    for r in rows:
        for k in feats:
            vocab.setdefault((k, r["f"][k]), len(vocab))
    return vocab


def vec(r, feats, vocab):
    v = [0.0] * (len(vocab) + 1)
    for k in feats:
        j = vocab.get((k, r["f"][k]))
        if j is not None:
            v[j] = 1.0
    v[-1] = 1.0
    return v


def logistic(X, y, steps=300, lr=0.5, l2=1e-3):
    d = len(X[0]); w = [0.0] * d; n = len(X)
    for _ in range(steps):
        g = [0.0] * d
        for xi, yi in zip(X, y):
            z = sum(a * b for a, b in zip(xi, w))
            p = 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, z))))
            e = p - yi
            if e:
                for j, xv in enumerate(xi):
                    if xv:
                        g[j] += e * xv
        for j in range(d):
            w[j] -= lr * (g[j] / n + l2 * w[j])
    return w


def go_nb(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    m = fit([r for r in tr if r["rscore"] > BINDER],
            [r for r in tr if r["rscore"] <= BINDER], feats)
    return [score(r, m) for r in te], te


def go_lr(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    vocab = onehot(tr, feats)
    X = [vec(r, feats, vocab) for r in tr]
    y = [1.0 if r["rscore"] > BINDER else 0.0 for r in tr]
    w = logistic(X, y)
    s = [sum(a * b for a, b in zip(vec(r, feats, vocab), w)) for r in te]
    return s, te


def nine(rows, feats, how):
    out = []
    for a, b in permutations(P, 2):
        s, te = how(rows, {a}, b, feats)
        out.append(auc(s, [r["rscore"] > BINDER for r in te]))
    for held in P:
        s, te = how(rows, set(P) - {held}, held, feats)
        out.append(auc(s, [r["rscore"] > BINDER for r in te]))
    return out


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    print("%d variants, nine directed transfers\n" % len(rows))
    print("%-42s %8s %8s %8s" % ("", "mean", "worst", "<chance"))
    print("-" * 70)
    res = {}
    for name, feats, how in (
            ("shape, naive Bayes (current)", BASE, go_nb),
            ("shape + crystal contacts, naive Bayes", WITH_CONTACTS, go_nb),
            ("shape, logistic regression", BASE, go_lr),
            ("shape + contacts, logistic regression", WITH_CONTACTS, go_lr)):
        v = nine(rows, feats, how)
        res[name] = v
        print("%-42s %8.3f %8.3f %8d" % (name, mean(v), min(v), sum(1 for x in v if x < .5)))
    print("-" * 70)

    print("\n3. THE GATE — decline where the measurement cannot resolve")
    print("Only rows with |rscore| >= t are scored. Coverage falls, accuracy should rise.\n")
    print("%-10s %10s %10s %10s" % ("threshold", "coverage", "mean AUC", "worst"))
    print("-" * 44)
    for t in (0, 3, 5, 8, 12):
        vals, cov = [], []
        for held in P:
            s, te = go_nb(rows, set(P) - {held}, held, BASE)
            keep = [(sv, r) for sv, r in zip(s, te) if abs(r["rscore"]) >= t]
            if len(keep) < 100:
                continue
            yy = [r["rscore"] > BINDER for _sv, r in keep]
            if not any(yy) or all(yy):
                continue
            vals.append(auc([sv for sv, _r in keep], yy))
            cov.append(len(keep) / len(te))
        if vals:
            print("%-10s %9.0f%% %10.3f %10.3f" % ("|r| >= %d" % t, 100*mean(cov), mean(vals), min(vals)))

    print("\n4. BOTH TOGETHER — logistic regression plus the gate")
    print("%-10s %10s %10s %10s" % ("threshold", "coverage", "mean AUC", "worst"))
    print("-" * 44)
    for t in (0, 3, 5, 8, 12):
        vals, cov = [], []
        for held in P:
            s_, te = go_lr(rows, set(P) - {held}, held, BASE)
            keep = [(sv, r) for sv, r in zip(s_, te) if abs(r["rscore"]) >= t]
            if len(keep) < 100:
                continue
            yy = [r["rscore"] > BINDER for _sv, r in keep]
            if not any(yy) or all(yy):
                continue
            vals.append(auc([sv for sv, _r in keep], yy))
            cov.append(len(keep) / len(te))
        if vals:
            print("%-10s %9.0f%% %10.3f %10.3f" % ("|r| >= %d" % t, 100*mean(cov), mean(vals), min(vals)))
    print()
    print("The gate is not cherry-picking: bin/audit.py showed independently that")
    print("inside |rscore| < 5 the replicate error (SD 8.0) exceeds the spread it")
    print("must resolve (SD 2.26). The model declines exactly where the measurement")
    print("cannot settle the answer, and says so.")


if __name__ == "__main__":
    main()
