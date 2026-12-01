#!/usr/bin/env python3
"""The same question as bin/transfer.py, at n=379 instead of n=3.

Does describing a base by its ROLE IN THE FOLD transfer to a protein the model
has never seen, where describing it by ABSOLUTE POSITION does not?

PROTOCOL
  Proteins are assigned to 5 folds by md5(experiment_id) mod 5, so the split is
  deterministic and independent of anything in the data. For each fold, the
  model trains on the OTHER folds' proteins using SetA probes only, and is
  scored on this fold's proteins using SetB probes only. Protein and sequence
  are both held out, as in NPBIP's protocol.

  The model is protein-agnostic: one pooled naive Bayes over RNA features, no
  protein identity, no protein embedding. It answers "does this RNA look like
  something a protein in this family grabs", not "does protein X grab it".

WHAT THIS IS NOT
  This is NOT NPBIP's task. NPBIP (Bioinformatics 2026) conditions on protein
  features and reaches 0.414 held-out Pearson against a 0.46 ceiling. A
  protein-agnostic model cannot and should not match that, because it is not
  given the information that tells proteins apart. Their number is context for
  the dataset, not a target for this experiment. The comparison that IS fair is
  the one inside this script: positional against anatomical, same rows, same
  model, same folds.

Deterministic: fixed folds, closed-form counts, no sampling, no seed.
"""
import hashlib
import os
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.rnacompete import load_design, featurise, iter_matrix, binder_threshold, TOP_FRAC
from src.model import fit, score
from src.metrics import auc, mean

NFOLD = 5
TRIM = os.environ.get("TRIM", "0") == "1"
# Only keep probes whose predicted fold is at least this stable. The pool's
# median is -2.65, so a floor of -5 keeps the minority that genuinely fold.
MFE_MAX = float(os.environ.get("MFE_MAX", "0"))   # 0 = keep everything


def fold_of(name):
    return int(hashlib.md5(name.encode()).hexdigest(), 16) % NFOLD


def pearson(a, b):
    n = len(a)
    if n < 3:
        return float("nan")
    ma, mb = sum(a) / n, sum(b) / n
    sa = sum((x - ma) ** 2 for x in a) ** .5
    sb = sum((x - mb) ** 2 for x in b) ** .5
    if sa == 0 or sb == 0:
        return float("nan")
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb)


def build(design_path, matrix_paths, stride):
    """Featurise every probe once; both descriptions share the same fold.

    Probes are sampled by STRIDE, not by taking a prefix. The matrices are
    ordered SetA then SetB, so reading the first N rows yields no SetB at all
    and leaves nothing to test on. Striding keeps both halves in proportion.

    Scores are kept as lists aligned to one probe index rather than a dict per
    experiment: 420 experiments x tens of thousands of probes is millions of
    entries, and dict-per-experiment does not fit comfortably in memory.
    """
    design = load_design(design_path)
    feats = {}
    dropped = 0
    for pid, (rna, db, mfe, st) in design.items():
        if MFE_MAX and mfe > MFE_MAX:
            dropped += 1
            continue
        p, a = featurise(rna, db, mfe)
        if p:
            feats[pid] = (p, a, st)
    if MFE_MAX:
        print("MFE floor %.1f: kept %d probes, dropped %d" % (MFE_MAX, len(feats), dropped))
    print("design: %d probes, %d parse into both descriptions" % (len(design), len(feats)))

    keep = set(feats)
    probes, pos_of = [], {}
    scores = {}
    for path in matrix_paths:
        if not os.path.exists(path):
            print("  (missing, skipped) %s" % os.path.basename(path))
            continue
        it = iter_matrix(path, want_probes=keep)
        exps = next(it)[0]
        for name in exps:
            scores[name] = {}
        seen = kept = 0
        for _e, pid, _st, vals in it:
            if pid is None:
                continue
            seen += 1
            if seen % stride:
                continue
            kept += 1
            if pid not in pos_of:
                pos_of[pid] = len(probes)
                probes.append(pid)
            k = pos_of[pid]
            for name, v in zip(exps, vals):
                try:
                    f = float(v)
                except (TypeError, ValueError):
                    continue
                if f == f:
                    scores[name][k] = f
        print("  %-26s %3d experiments, %6d of %6d probes kept (stride %d)"
              % (os.path.basename(path), len(exps), kept, seen, stride))
    return feats, probes, scores


def run(feats, probes, scores, which, keys_cache):
    """Count tables, not rows.

    Storing a feature dict per training row exhausted memory once the flank
    fix raised the anatomical vocabulary from 48 keys to 91. Naive Bayes only
    ever needs counts, so each protein is reduced to its own table once and a
    fold's model is the sum of its training proteins' tables. Memory becomes
    O(vocabulary); nothing is recomputed.
    """
    import math
    from collections import defaultdict as _dd

    keys = keys_cache[which]
    tabs = {}
    for name, d in scores.items():
        thr = binder_threshold(d.values())
        if thr is None:
            continue
        cp, cn = _dd(lambda: _dd(int)), _dd(lambda: _dd(int))
        for k, v in d.items():
            pid = probes[k]
            if feats[pid][2] != "SetA":
                continue
            ft = feats[pid][which]
            tgt = cp if v >= thr else cn
            for kk in keys:
                tgt[kk][ft[kk]] += 1
        tabs[name] = (dict((a, dict(b)) for a, b in cp.items()),
                      dict((a, dict(b)) for a, b in cn.items()))

    per_protein = []
    for f in range(NFOLD):
        tr = [e for e in tabs if fold_of(e) != f]
        te = [e for e in tabs if fold_of(e) == f]
        if not tr or not te:
            continue
        cp, cn = _dd(lambda: _dd(int)), _dd(lambda: _dd(int))
        for e in tr:
            a_, b_ = tabs[e]
            for kk, d2 in a_.items():
                for vv, c in d2.items():
                    cp[kk][vv] += c
            for kk, d2 in b_.items():
                for vv, c in d2.items():
                    cn[kk][vv] += c
        m = {}
        for kk in keys:
            vals = set(cp[kk]) | set(cn[kk])
            if not vals:
                continue
            V = len(vals)
            tp = sum(cp[kk].values()) + V
            tn = sum(cn[kk].values()) + V
            if tp <= 0 or tn <= 0:
                continue
            m[kk] = {v: math.log((cp[kk].get(v, 0) + 1) / tp)
                        - math.log((cn[kk].get(v, 0) + 1) / tn) for v in vals}
        for name in te:
            d = scores[name]
            thr = binder_threshold(d.values())
            if thr is None:
                continue
            sc, y, raw = [], [], []
            for k, v in d.items():
                pid = probes[k]
                if feats[pid][2] != "SetB":
                    continue
                ft = feats[pid][which]
                sc.append(sum(m[kk].get(ft[kk], 0.0) for kk in m))
                y.append(v >= thr); raw.append(v)
            if len(sc) < 200 or not any(y) or all(y):
                continue
            per_protein.append((name, auc(sc, y), pearson(sc, raw), len(sc)))
    return per_protein


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else None
    if not d:
        sys.exit("usage: scaleup.py <dir> [stride]")
    stride = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    mats = [os.path.join(d, n) for n in
            ("full_244.txt.gz", "norm_176.txt.gz")]
    feats, probes, scores = build(os.path.join(d, "design.txt"), mats, stride)
    scores = {k: v for k, v in scores.items() if len(v) >= 2000}
    print("\n%d experiments with enough scored probes" % len(scores))
    print("binder = top %.0f%% of an experiment\n" % (100 * TOP_FRAC))

    # Drop features that are absent from most probes. RNAcompete hairpins are
    # small, so deep stem offsets almost never exist and contribute noise. The
    # SAME rule is applied to both descriptions, so the comparison stays fair.
    MINPRES = 0.5
    def live(which):
        seen = {}
        for pid in feats:
            for k in feats[pid][which]:
                seen[k] = seen.get(k, 0) + 1
        n = len(feats)
        return sorted(k for k, c in seen.items() if c / n >= MINPRES)
    kp_all = sorted({k for pid in feats for k in feats[pid][0]})
    ka_all = sorted({k for pid in feats for k in feats[pid][1]})
    kp, ka = (live(0), live(1)) if TRIM else (kp_all, ka_all)
    if TRIM:
        print("trimmed to features present in >=%.0f%% of probes: "
              "positional %d of %d, anatomical %d of %d"
              % (100 * MINPRES, len(kp), len(kp_all), len(ka), len(ka_all)))
    print("positional features: %d    anatomical features: %d\n" % (len(kp), len(ka)))

    out = {}
    for which, label in ((0, "positional"), (1, "anatomical")):
        res = run(feats, probes, scores, which, {0: kp, 1: ka})
        if not res:
            print("%-12s no usable held-out proteins" % label)
            continue
        aucs = [r[1] for r in res]
        prs = [r[2] for r in res if r[2] == r[2]]
        out[label] = (mean(aucs), mean(prs), len(res))
        print("%-12s %3d held-out proteins   AUC %.3f   Pearson %.3f"
              % (label, len(res), mean(aucs), mean(prs)))
        below = sum(1 for a in aucs if a < 0.5)
        print("%-12s   proteins scoring BELOW chance: %d of %d (%.0f%%)"
              % ("", below, len(aucs), 100 * below / len(aucs)))

    if "positional" in out and "anatomical" in out:
        da = out["anatomical"][0] - out["positional"][0]
        dp = out["anatomical"][1] - out["positional"][1]
        print("\n" + "-" * 62)
        print("anatomical minus positional:  AUC %+.3f   Pearson %+.3f" % (da, dp))
        print("At n=3 the same contrast was AUC +0.177.")


if __name__ == "__main__":
    main()
