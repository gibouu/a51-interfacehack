"""A naive Bayes log-odds scorer.

Deliberately the simplest thing that can carry the argument: closed form, no
seed, no gradient, no initialisation. Fit twice on the same data and you get
the same model bit for bit. Every weight is a printable log-odds, so the
"model" can be read as a table of rules.
"""
import math
from collections import Counter

ALPHA = 1.0


def fit(positives, negatives, keys, alpha=ALPHA):
    model = {}
    for k in keys:
        cp = Counter(r["f"][k] for r in positives)
        cn = Counter(r["f"][k] for r in negatives)
        vals = set(cp) | set(cn)
        V = len(vals)
        tp = sum(cp.values()) + alpha * V
        tn = sum(cn.values()) + alpha * V
        model[k] = {v: math.log((cp[v] + alpha) / tp) - math.log((cn[v] + alpha) / tn)
                    for v in vals}
    return model


def score(row, model):
    return sum(model[k].get(row["f"][k], 0.0) for k in model)


def rules(model, top=6):
    """The model as readable text: the strongest log-odds, highest first."""
    flat = [(w, k, v) for k, d in model.items() for v, w in d.items()]
    flat.sort(reverse=True)
    return [f"{k}={v!r}: {w:+.2f}" for w, k, v in flat[:top]]
