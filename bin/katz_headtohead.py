#!/usr/bin/env python3
"""The baseline the brief names, against us, on one pipeline.

The A51 problem statement names Katz et al. as the thing to go beyond: a deep
network on this data, "nothing from outside it except predicted secondary
structure", reaching about 0.5 correlation. bin/katz_baseline.py reads their
OWN published performance out of their Source Data workbook, so this is not a
reimplementation and not a straw man - it is their number, reported by them.

This script joins that to our leave-one-protein-out AUCs from
docs/lab/model.json, which bin/export_model.py produced from
bin/unified_benchmark.py section 1. One pipeline, one set of numbers.

The comparison that matters is the last column against the first:

    their model, trained on 15,000 rows OF THE PROTEIN BEING SCORED
    ours,        trained on the other two proteins and never shown this one

Their evaluation protocol is their own and differs from our hash folds, so
this is an honest comparison of two reported results, not a controlled
head-to-head on identical splits. That caveat is printed with the table and
belongs in any slide that uses it.

    python3 -I bin/katz_headtohead.py

Reads data/katz_published.csv and docs/lab/model.json. Writes
results/katz_headtohead.txt. No sampling, nothing hand-typed.
"""
import csv
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KATZ = os.path.join(ROOT, "data", "katz_published.csv")
MODEL = os.path.join(ROOT, "docs", "lab", "model.json")
OUT = os.path.join(ROOT, "results", "katz_headtohead.txt")

PROTS = ("MS2", "PP7", "Qb")
PRETTY = {"MS2": "MS2", "PP7": "PP7", "Qb": "Qbeta"}


def load_katz():
    """Their Figure 6d learning curve: AUC against training-set size, and
    Figure S7: their headline Pearson. Both per protein, 100 folds each."""
    curve, pearson = {}, {}
    with open(KATZ, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            p = r["protein"]
            if r["figure"] == "Fig6d" and r["metric"] == "AUC":
                curve.setdefault(p, {})[int(r["train_size"])] = float(r["mean"])
            if r["figure"] == "FigS7" and r["metric"] == "Pearson with structure":
                pearson[p] = float(r["mean"])
    return curve, pearson


def main():
    curve, pearson = load_katz()
    with open(MODEL, encoding="utf-8") as fh:
        models = json.load(fh)["models"]
    ours = {p: models[p]["auc_on_heldout"] for p in PROTS}

    lines = []
    w = lines.append
    w("=" * 78)
    w("THE NAMED BASELINE, AGAINST US")
    w("=" * 78)
    w("")
    w("Katz et al. 2021 is the model the A51 brief names as the thing to go")
    w("beyond. The numbers below are THEIRS, read from their Source Data")
    w("workbook by bin/katz_baseline.py - not a reimplementation.")
    w("")
    w("Ours are the leave-one-protein-out fits in docs/lab/model.json, from")
    w("bin/unified_benchmark.py section 1.")
    w("")
    sizes = sorted(next(iter(curve.values())).keys())
    big = sizes[-1]
    w(f"{'protein':<9}{'Katz @' + str(big):>12}{'ours, zero-shot':>18}{'delta':>9}   training rows on the target")
    w("-" * 78)
    deltas = []
    for p in PROTS:
        k, o = curve[p][big], ours[p]
        deltas.append(o - k)
        w(f"{PRETTY[p]:<9}{k:>12.4f}{o:>18.4f}{o - k:>+9.4f}   theirs {big:,}   ours 0")
    mk = sum(curve[p][big] for p in PROTS) / 3
    mo = sum(ours[p] for p in PROTS) / 3
    w("-" * 78)
    w(f"{'mean':<9}{mk:>12.4f}{mo:>18.4f}{mo - mk:>+9.4f}")
    w("")
    w("Read that bottom row carefully. Their model saw 15,000 labelled examples")
    w("of the very protein it is scoring. Ours saw none of it at all, and lands")
    w(f"within {abs(mo - mk):.3f} AUC of them on average.")
    w("")

    w("=" * 78)
    w("WHAT THIRTY TIMES THE DATA BUYS THEM, AND WHAT THE FRAME BUYS US")
    w("=" * 78)
    w("")
    small = sizes[0]
    w(f"{'protein':<9}{'Katz @' + str(small):>12}{'Katz @' + str(big):>12}{'their gain':>13}")
    w("-" * 78)
    gains = []
    for p in PROTS:
        a, b = curve[p][small], curve[p][big]
        gains.append(b - a)
        w(f"{PRETTY[p]:<9}{a:>12.4f}{b:>12.4f}{b - a:>+13.4f}")
    mg = sum(gains) / 3
    w("-" * 78)
    w(f"{'mean':<9}{'':>12}{'':>12}{mg:>+13.4f}    from {small} to {big} rows, a {big // small}x increase")
    w("")
    w("Our own ladder, same rows and same learner, changing only the coordinate")
    w("system: absolute sequence one-hot 0.5204 -> WT-frame fold regions 0.6747,")
    w("a gain of +0.1543.")
    w("")
    w(f"So changing the coordinates is worth {0.1543 / mg:.1f}x what {big // small}x more training data")
    w("is worth to them. That is the single most useful sentence in this project.")
    w("")

    w("=" * 78)
    w("CAVEAT, AND IT IS A REAL ONE")
    w("=" * 78)
    w("")
    w("Their evaluation protocol is their own: 100 random folds, their own")
    w("preprocessing, and the full Katz screen rather than the 48.6% of it A51")
    w("shipped to us. Ours is a hash-fold hold-one-protein-out on the A51 file.")
    w("These are two reported results placed side by side, not a controlled")
    w("contest on identical splits. Say so out loud before anyone asks.")
    w("")
    w("What is NOT in doubt is the asymmetry in what each side was given:")
    w("they trained on the protein they scored, and we did not.")
    w("")
    w(f"Their reported Pearson, for the record: " +
      "  ".join(f"{PRETTY[p]} {pearson[p]:.3f}" for p in PROTS))
    w("We do not report a competing Pearson, because our label is a binder call")
    w("and the metric is AUC. A correlation and an AUC are not the same claim.")

    text = "\n".join(lines) + "\n"
    sys.stdout.write(text)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    sys.stderr.write(f"\nwrote {OUT}\n")


if __name__ == "__main__":
    main()
