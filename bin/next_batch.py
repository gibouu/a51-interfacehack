#!/usr/bin/env python3
"""How to spend the next 96 assay slots on a protein the model has never seen.

The improvement loop in this project does not learn from people using the page -
a click carries no label, and training on our own predictions would only
entrench them. It learns from MEASUREMENTS, and the scarce thing is assay slots,
not clicks. So the question worth answering is:

    given a budget of N hairpins we can afford to measure on a NEW target,
    which N should we measure?

This script answers it as a controlled experiment on data already in hand. For
each held-out protein we train on the other two, then buy a budget of N rows OF
THE HELD-OUT PROTEIN under three different buying rules, add them to training,
refit, and score on the held-out rows that were NOT bought. The test set is
always disjoint from everything bought, so nothing here is circular.

    random        pick N at random                       (the honest baseline)
    uncertainty   pick the N the model is least sure of  (textbook active learning)
    framegap      pick the N where the OBJECT-FRAME model and the ABSOLUTE
                  positional model disagree most

The third rule is the one specific to this project. Our whole claim is that the
coordinate frame carries the signal, so the rows that tell us the most are the
rows where the two frames make different predictions: each such measurement is a
vote between them. Rows where both frames agree teach us almost nothing about
the thing in dispute, and most random rows are rows where both frames agree.

    python3 -I bin/next_batch.py /path/to/interactions.csv
    python3 -I bin/next_batch.py /path/to/interactions.csv --capacity   # slow

Deterministic: the random arm is averaged over a fixed list of seeds. Writes
results/next_batch.txt. Pure standard library, no dependencies.
"""
import csv
import os
import random
import sys
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "next_batch.txt")

spec = importlib.util.spec_from_file_location("ub", os.path.join(HERE, "unified_benchmark.py"))
ub = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ub)

PROTS = ("Qb", "MS2", "PP7")
PRETTY = {"Qb": "Qbeta", "MS2": "MS2", "PP7": "PP7"}
BUDGETS = (0, 24, 48, 96, 192, 384)
SEEDS = (11, 22, 33, 44, 55, 66, 77, 88)
ABS_SEEDS = (11, 22, 33)        # the absolute arm is ~100x the cost per fit
ABS_BUDGETS = (0, 384)          # two points settle the capacity question
CAPACITY = "--capacity" in sys.argv   # off by default: see the note below
LAM = 15.0


def load(path):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            r["rscore"] = float(r["rscore"])
            r["mfe"] = float(r["mfe"])
            rows.append(r)
    cache = {db: ub.parse_hairpin(db) for db in {r["structure"] for r in rows}}
    usable = [r for r in rows if cache[r["structure"]][0] is not None]
    wt = [r for r in usable if len(r["aptamer_rna"]) == len(ub.WT[r["rbp"]][0])]
    for r in wt:
        r["y"] = 1.0 if r["rscore"] > ub.BINDER else 0.0
    return wt


def fit_score(train, test, feat):
    """Fit on `train`, return AUC on `test`, using feature fn `feat`."""
    mdl = ub.fit_lr([feat(r) for r in train], [r["y"] for r in train], lam=LAM)
    return ub.auc(ub.pred_lr([feat(r) for r in test], mdl), [r["y"] for r in test])


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        sys.exit("usage: next_batch.py <interactions.csv> [--capacity]")
    wt = load(args[0])
    obj = lambda r: ub.feat_wt_region_counts(r, "real")
    absf = ub.feat_abs_seq

    lines = []
    w = lines.append
    w("=" * 78)
    w("WHICH MEASUREMENTS TO BUY NEXT")
    w("=" * 78)
    w("")
    w("Train on two proteins, buy a budget of N rows of the third under three")
    w("buying rules, refit, and score on the held-out rows NOT bought. The test")
    w("set is disjoint from every bought row, so no rule can score itself.")
    w("")
    w("  random       N at random, averaged over %d fixed seeds" % len(SEEDS))
    w("  uncertainty  the N the object-frame model is least sure of")
    w("  framegap     the N where the object-frame and absolute-position")
    w("               models disagree most - each one is a vote between frames")
    w("")

    totals = {k: {n: [] for n in BUDGETS}
              for k in ("random", "uncertainty", "framegap", "abs_random")}

    for held in PROTS:
        base = [r for r in wt if r["rbp"] != held]
        pool = [r for r in wt if r["rbp"] == held]

        # the two frames, fitted on the two training proteins only, used to rank
        # the pool BEFORE anything is bought
        m_obj = ub.fit_lr([obj(r) for r in base], [r["y"] for r in base], lam=LAM)
        m_abs = ub.fit_lr([absf(r) for r in base], [r["y"] for r in base], lam=LAM)
        p_obj = ub.pred_lr([obj(r) for r in pool], m_obj)
        p_abs = ub.pred_lr([absf(r) for r in pool], m_abs)

        order_unc = sorted(range(len(pool)), key=lambda i: abs(p_obj[i] - 0.5))
        order_gap = sorted(range(len(pool)), key=lambda i: -abs(p_obj[i] - p_abs[i]))

        w("-" * 78)
        w("held out %s   pool %d rows   %.1f%% binders" %
          (PRETTY[held], len(pool), 100.0 * sum(r["y"] for r in pool) / len(pool)))
        w("-" * 78)
        w("%8s %14s %14s %14s %14s"
          % ("budget", "random", "uncertainty", "framegap", "abs(random)"))

        for n in BUDGETS:
            row = {}
            if n == 0:
                a = fit_score(base, pool, obj)
                row = {"random": a, "uncertainty": a, "framegap": a}
                if CAPACITY and n in ABS_BUDGETS:
                    row["abs_random"] = fit_score(base, pool, absf)
            else:
                # random arm, averaged over fixed seeds
                accs, accs_abs = [], []
                for sd in SEEDS:
                    rnd = random.Random(sd)
                    idx = set(rnd.sample(range(len(pool)), n))
                    bought = [pool[i] for i in idx]
                    rest = [pool[i] for i in range(len(pool)) if i not in idx]
                    accs.append(fit_score(base + bought, rest, obj))
                    if CAPACITY and n in ABS_BUDGETS and sd in ABS_SEEDS:
                        accs_abs.append(fit_score(base + bought, rest, absf))
                row["random"] = sum(accs) / len(accs)
                if accs_abs:
                    row["abs_random"] = sum(accs_abs) / len(accs_abs)
                for name, order in (("uncertainty", order_unc), ("framegap", order_gap)):
                    idx = set(order[:n])
                    bought = [pool[i] for i in idx]
                    rest = [pool[i] for i in range(len(pool)) if i not in idx]
                    row[name] = fit_score(base + bought, rest, obj)
            for k in row:
                totals[k][n].append(row[k])
            w("%8s %14.4f %14.4f %14.4f %14s"
              % (n, row["random"], row["uncertainty"], row["framegap"],
                 ("%.4f" % row["abs_random"]) if "abs_random" in row else "-"))
        w("")

    w("=" * 78)
    w("MEAN OVER THE THREE HELD-OUT PROTEINS")
    w("=" * 78)
    w("%8s %14s %14s %14s %14s" % ("budget", "random", "uncertainty", "framegap", "abs(random)"))
    def mean(k, n):
        v = totals[k][n]
        return sum(v) / len(v) if v else None
    for n in BUDGETS:
        a = mean("abs_random", n)
        w("%8s %14.4f %14.4f %14.4f %14s" %
          (n, mean("random", n), mean("uncertainty", n), mean("framegap", n),
           ("%.4f" % a) if a is not None else "-"))
    w("")
    if not CAPACITY:
        w("CAPACITY CONTROL not run. Pass --capacity to also fit the 100-feature")
        w("absolute model on the bought rows, which answers whether a model with")
        w("more room could absorb measurements the 9-feature one cannot. It costs")
        w("roughly 100x per fit in pure Python, so it is opt-in.")
        text = "\n".join(lines) + "\n"
        sys.stdout.write(text)
        os.makedirs(os.path.dirname(OUT), exist_ok=True)
        with open(OUT, "w", encoding="utf-8") as fh:
            fh.write(text)
        sys.stderr.write("\nwrote %s\n" % OUT)
        return
    w("CAPACITY CONTROL. Can a higher-capacity model absorb the measurements the")
    w("9-feature one cannot? Same bought rows, same test rows, only the feature")
    w("set changes: 9 object-frame features against 100 absolute one-hot ones.")
    w("")
    lo, hi = ABS_BUDGETS[0], ABS_BUDGETS[-1]
    w("%26s %12s %12s %12s" % ("", "budget " + str(lo), "budget " + str(hi), "gain"))
    for k, name in (("random", "object frame (9 feat)"), ("abs_random", "absolute (100 feat)")):
        a, b_ = mean(k, lo), mean(k, hi)
        w("%26s %12.4f %12.4f %+12.4f" % (name, a, b_, b_ - a))
    w("")
    w("Read the last column. It is what the buying rule is worth at that budget,")
    w("in AUC, against spending the same money at random.")
    w("")
    w("CAVEATS, because they decide how much this is worth:")
    w("  * The pool here is one protein's screen, so 'a new target' is simulated")
    w("    by hiding a protein we do in fact have. A genuinely new family could")
    w("    behave differently and that is the whole point of measuring one.")
    w("  * Buying rows shrinks the test set, so a budget of 384 is scored on")
    w("    fewer rows than a budget of 24. Compare rules WITHIN a budget row,")
    w("    never across budgets.")
    w("  * The framegap rule needs both frames fitted, which costs nothing here")
    w("    and is already in bin/unified_benchmark.py.")

    text = "\n".join(lines) + "\n"
    sys.stdout.write(text)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    sys.stderr.write("\nwrote %s\n" % OUT)


if __name__ == "__main__":
    main()
