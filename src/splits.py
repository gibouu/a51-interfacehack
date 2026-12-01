"""Splits, and the class each one can actually reach.

Park & Marcotte (Nature Methods 9:1134-1136, 2012) partition test pairs by
component overlap with training: C1 both sides seen, C2 one, C3 neither. For a
pair whose two sides are different kinds of object they prescribe four numbers
rather than three but never name them; the four-cell partition is set out
formally by Stock et al., Neural Computation 30(8):2245-2283, 2018, as
Settings A-D. C2a / C2b below are this repo's labels.

Measured on this dataset: a random split over rows reaches 0.0% C3, and a
group split by aptamer reaches 0.0% C3. Only holding out a protein AND a set
of aptamers gets there, at a cost of 54% of the table.
"""
import random
from collections import Counter


def classify(test, train):
    seen_a = {r["aptamer_id"] for r in train}
    seen_p = {r["rbp"] for r in train}
    c = Counter()
    for r in test:
        a, p = r["aptamer_id"] in seen_a, r["rbp"] in seen_p
        c["C1" if (a and p) else "C2a" if a else "C2b" if p else "C3"] += 1
    return c


def random_rows(rows, frac=0.2, seed=0):
    rng = random.Random(seed)
    sh = list(rows)
    rng.shuffle(sh)
    cut = round(frac * len(sh))
    return sh[:cut], sh[cut:]


def by_aptamer(rows, frac=0.2, seed=0):
    rng = random.Random(seed)
    ids = sorted({r["aptamer_id"] for r in rows})
    rng.shuffle(ids)
    hold = set(ids[:max(1, int(frac * len(ids)))])
    return ([r for r in rows if r["aptamer_id"] in hold],
            [r for r in rows if r["aptamer_id"] not in hold])


def hold_out_protein(rows, protein):
    """Fully deterministic. No sampling. This is the transfer test."""
    return ([r for r in rows if r["rbp"] == protein],
            [r for r in rows if r["rbp"] != protein])


def protein_and_aptamers(rows, protein, frac=0.2, seed=0):
    """The only split that reaches C3: unseen protein AND unseen aptamer."""
    rng = random.Random(seed)
    ids = sorted({r["aptamer_id"] for r in rows})
    rng.shuffle(ids)
    hold = set(ids[:max(1, int(frac * len(ids)))])
    return ([r for r in rows if r["rbp"] == protein and r["aptamer_id"] in hold],
            [r for r in rows if r["rbp"] != protein and r["aptamer_id"] not in hold])
