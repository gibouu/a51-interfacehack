#!/usr/bin/env python3
"""Export the fitted leave-one-protein-out models so the browser can run the
REAL model instead of hand-set demonstration weights.

For each held-out protein we refit exactly the model from bin/unified_benchmark.py
section 1 - the 9 WT-frame fold features, L2 logistic, lam=15 - on the OTHER TWO
proteins only, and write out its weights, the standardisation it was fitted with,
and the AUC it scores on the held-out protein.

The AUCs printed here must match results/unified_benchmark.log section 1 row
"REAL WT-frame fold regions (9 feat)". If they do not, the export is wrong and
the page must not use it.

    python3 -I bin/export_model.py /path/to/interactions.csv

Writes docs/lab/model.json. Deterministic: no sampling anywhere.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import importlib.util

spec = importlib.util.spec_from_file_location("ub", os.path.join(HERE, "unified_benchmark.py"))
ub = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ub)

PROTS = ("Qb", "MS2", "PP7")


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: export_model.py <interactions.csv>")
    import csv
    rows = []
    with open(sys.argv[1], encoding="utf-8") as f:
        for r in csv.DictReader(f):
            r["rscore"] = float(r["rscore"])
            r["mfe"] = float(r["mfe"])
            rows.append(r)
    cache = {db: ub.parse_hairpin(db) for db in {r["structure"] for r in rows}}
    usable = [r for r in rows if cache[r["structure"]][0] is not None]
    wt_rows = [r for r in usable if len(r["aptamer_rna"]) == len(ub.WT[r["rbp"]][0])]
    for r in wt_rows:
        r["y"] = 1.0 if r["rscore"] > ub.BINDER else 0.0
    print("rows at own wild-type length: %d" % len(wt_rows))

    out = {
        "note": (
            "Fitted leave-one-protein-out models from bin/unified_benchmark.py. "
            "9 WT-frame fold features, L2 logistic (lam=15). For each key, the "
            "model was fitted on the OTHER two proteins and never saw this one."
        ),
        "features": list(ub.REGIONS) + ["nmut", "loop_hit"],
        "caps": {"region": 4, "nmut": 9},
        "lam": 15.0,
        "models": {},
    }

    errs = []
    for held in PROTS:
        tr = [r for r in wt_rows if r["rbp"] != held]
        te = [r for r in wt_rows if r["rbp"] == held]
        Xtr = [ub.feat_wt_region_counts(r, "real") for r in tr]
        ytr = [r["y"] for r in tr]
        mdl = ub.fit_lr(Xtr, ytr, lam=15.0)
        Xte = [ub.feat_wt_region_counts(r, "real") for r in te]
        yte = [r["y"] for r in te]
        a = ub.auc(ub.pred_lr(Xte, mdl), yte)
        w, mu, sd = mdl

        # An operating point, chosen on the TRAINING proteins only, so the
        # page can turn a ranking into a binary verdict without ever touching
        # the held-out protein's labels. Youden's J on the two it was fitted on.
        tr_p = ub.pred_lr(Xtr, mdl)
        best_t, best_j = 0.5, -1.0
        for k in range(1, 100):
            t = k / 100.0
            tp = sum(1 for q, y in zip(tr_p, ytr) if q >= t and y == 1.0)
            fn = sum(1 for q, y in zip(tr_p, ytr) if q <  t and y == 1.0)
            fp = sum(1 for q, y in zip(tr_p, ytr) if q >= t and y == 0.0)
            tn = sum(1 for q, y in zip(tr_p, ytr) if q <  t and y == 0.0)
            if not (tp + fn) or not (fp + tn):
                continue
            j = tp / (tp + fn) + tn / (fp + tn) - 1.0
            if j > best_j:
                best_j, best_t = j, t

        # and what that operating point actually achieves on the held-out one
        te_pred = ub.pred_lr(Xte, mdl)
        tp = sum(1 for q, y in zip(te_pred, yte) if q >= best_t and y == 1.0)
        fn = sum(1 for q, y in zip(te_pred, yte) if q <  best_t and y == 1.0)
        fp = sum(1 for q, y in zip(te_pred, yte) if q >= best_t and y == 0.0)
        tn = sum(1 for q, y in zip(te_pred, yte) if q <  best_t and y == 0.0)

        out["models"][held] = {
            "threshold": best_t,
            "threshold_from": "Youden J on the training proteins only",
            "heldout_at_threshold": {
                "recall": round(tp / max(1, tp + fn), 3),
                "specificity": round(tn / max(1, fp + tn), 3),
                "precision": round(tp / max(1, tp + fp), 3),
                "base_rate": round((tp + fn) / max(1, len(yte)), 3),
                "error_rate": round((fp + fn) / max(1, len(yte)), 4),
                "n_wrong": fp + fn,
            },
            "trained_on": [p for p in PROTS if p != held],
            "n_train": len(tr),
            "n_test": len(te),
            "auc_on_heldout": round(a, 4),
            "w": w,          # last entry is the intercept
            "mu": mu,
            "sd": sd,       # never rounded: a constant feature has sd 1e-9
        }
        print("  held out %-4s  trained on %-10s  n_tr=%5d  n_te=%5d  AUC=%.4f"
              % (held, "+".join(p for p in PROTS if p != held), len(tr), len(te), a))
        print("      at t=%.2f: wrong on %4d of %5d rows = %5.1f%%   recall %.2f  "
              "specificity %.2f  binders %.1f%%"
              % (best_t, fp + fn, len(yte), (fp + fn) / len(yte) * 100,
                 tp / max(1, tp + fn), tn / max(1, fp + tn),
                 (tp + fn) / len(yte) * 100))
        errs.append((held, best_t, fp + fn, len(yte)))

    # The number a tester actually meets. The leave-one-out AUCs above describe
    # ranking; this is how often a single call is wrong at the operating points
    # the page uses. It belongs next to the AUC, not buried, because a tester
    # who checks one row and sees it miss needs to know the expected rate.
    tot_w = sum(e[2] for e in errs)
    tot_n = sum(e[3] for e in errs)
    out["heldout_error_pooled"] = {
        "n_rows": tot_n,
        "n_wrong": tot_w,
        "error_rate": round(tot_w / tot_n, 4),
        "note": ("fraction of single calls that are wrong, pooled over the three "
                 "leave-one-protein-out test sets at each model's own operating "
                 "point. The AUCs above are about ranking a screen; this is what "
                 "one row looks like."),
    }
    print("  POOLED: wrong on %d of %d held-out rows = %.1f%% (about 1 in %.1f)"
          % (tot_w, tot_n, tot_w / tot_n * 100, tot_n / tot_w))

    # one model fitted on all three, for scoring a hairpin that belongs to none
    Xall = [ub.feat_wt_region_counts(r, "real") for r in wt_rows]
    yall = [r["y"] for r in wt_rows]
    w, mu, sd = ub.fit_lr(Xall, yall, lam=15.0)
    all_p = ub.pred_lr(Xall, (w, mu, sd))
    bt, bj = 0.5, -1.0
    for k in range(1, 100):
        t = k / 100.0
        tp = sum(1 for q, y in zip(all_p, yall) if q >= t and y == 1.0)
        fn = sum(1 for q, y in zip(all_p, yall) if q <  t and y == 1.0)
        fp = sum(1 for q, y in zip(all_p, yall) if q >= t and y == 0.0)
        tn = sum(1 for q, y in zip(all_p, yall) if q <  t and y == 0.0)
        if not (tp + fn) or not (fp + tn):
            continue
        j = tp / (tp + fn) + tn / (fp + tn) - 1.0
        if j > bj:
            bj, bt = j, t
    out["models"]["ALL"] = {
        "threshold": bt,
        "threshold_from": "Youden J on all three; in-sample, so it is an operating point and not a result",
        "heldout_at_threshold": None,
        "trained_on": list(PROTS),
        "n_train": len(wt_rows),
        "n_test": 0,
        "auc_on_heldout": None,
        "w": w,
        "mu": mu,
        "sd": sd,
    }
    print("  all three      n_tr=%5d  (used for a hairpin that belongs to no "
          "trained protein; no held-out AUC exists for it)" % len(wt_rows))

    # A short content hash over the weights. A prediction recorded before a
    # measurement exists is only worth something if it names the exact fit that
    # made it, and "the model" is not a name.
    import hashlib
    blob = json.dumps(
        {k: [out["models"][k]["w"], out["models"][k]["mu"], out["models"][k]["sd"]]
         for k in sorted(out["models"])},
        sort_keys=True,
    ).encode()
    out["version"] = hashlib.sha256(blob).hexdigest()[:12]
    print("  version %s" % out["version"])

    dest = os.path.join(os.path.dirname(HERE), "docs", "lab", "model.json")
    with open(dest, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print("wrote %s" % dest)


if __name__ == "__main__":
    main()
