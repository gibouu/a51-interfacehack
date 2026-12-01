#!/usr/bin/env python3
"""THE GO/NO-GO: can a protein's neighbour be chosen from SEQUENCE?

Protein conditioning is worth about +0.09 to +0.13 AUC on RNAcompete, and a
top-k similarity-weighted ensemble captures most of it -- but in that
measurement the neighbour was picked using the held-out protein's own measured
values. That is an oracle. For zero-shot it has to be picked from the protein
alone.

This asks exactly that. Protein similarity comes from RBPZoo's peptide 5-mer
profiles of the RNA-binding domain -- sequence only, no measurements of the
held-out protein anywhere. Each held-out protein's probes are then scored by
the measured values of its k most sequence-similar training proteins.

PRE-REGISTERED, from the design that proposed it:
  SUCCESS   top-20 mean AUC >= 0.76
  KILL      <= 0.73, i.e. no better than protein-agnostic pooling, in which
            case protein conditioning here is homology retrieval and the
            zero-shot protein side is dead.

Deterministic: cosine similarity and ranked averaging, no sampling, no seed.
"""
import gzip, os, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.metrics import auc, mean


def load_peptides(path):
    """protein -> sparse L2-normalised peptide 5-mer vector."""
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        names = hdr[1:]
        vec = [defaultdict(float) for _ in names]
        n = 0
        for line in fh:
            f = line.rstrip("\n").split(",")
            if len(f) != len(hdr):
                continue                      # the truncated final row
            for j, v in enumerate(f[1:]):
                if v and v != "0":
                    try:
                        x = float(v)
                    except ValueError:
                        continue
                    if x:
                        vec[j][n] = x
            n += 1
    out = {}
    for nm, d in zip(names, vec):
        norm = sum(x * x for x in d.values()) ** .5
        if norm > 0:
            out[nm] = {k: x / norm for k, x in d.items()}
    return out, n


def cosine(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(x * b.get(k, 0.0) for k, x in a.items())


def load_scores(S, stride):
    scores, probes, pos_of = {}, [], {}
    for name in ("full_244.txt.gz", "norm_176.txt.gz"):
        p = os.path.join(S, name)
        if not os.path.exists(p):
            continue
        with gzip.open(p, "rt", errors="replace") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            exps = hdr[3:]
            for e in exps:
                scores.setdefault(e, {})
            seen = 0
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) != len(hdr):
                    continue
                seen += 1
                if seen % stride:
                    continue
                pid = f[2]
                if pid not in pos_of:
                    pos_of[pid] = len(probes); probes.append(pid)
                k = pos_of[pid]
                for e, v in zip(exps, f[3:]):
                    try:
                        x = float(v)
                    except ValueError:
                        continue
                    if x == x:
                        scores[e][k] = x
    return scores, probes


def main():
    S = sys.argv[1]
    stride = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    pep, npep = load_peptides(os.path.join(S, "peptide_profiles.csv"))
    print("peptide profiles: %d proteins over %d 5-mers" % (len(pep), npep))
    scores, probes = load_scores(S, stride)
    scores = {k: v for k, v in scores.items() if len(v) >= 300 and k in pep}
    print("proteins with both a profile and enough probes: %d\n" % len(scores))

    names = sorted(scores)
    thr = {}
    for e in names:
        v = sorted(scores[e].values())
        thr[e] = v[int(len(v) * 0.95)]

    # protein-protein similarity from SEQUENCE ONLY
    sim = {}
    for i, a in enumerate(names):
        row = []
        for b in names:
            if b != a:
                row.append((cosine(pep[a], pep[b]), b))
        row.sort(reverse=True)
        sim[a] = row
        if (i + 1) % 100 == 0:
            print("  similarity: %d/%d" % (i + 1, len(names)), flush=True)

    med = sorted(sim[a][0][0] for a in names)[len(names)//2]
    print("\nmedian best-neighbour sequence similarity: %.3f\n" % med)

    def evaluate(pick):
        out = []
        for held in names:
            src = pick(held)
            if not src:
                continue
            acc = defaultdict(float); cnt = defaultdict(int)
            for s in src:
                for k, v in scores[s].items():
                    acc[k] += v; cnt[k] += 1
            sc, y = [], []
            for k, v in scores[held].items():
                if cnt.get(k):
                    sc.append(acc[k] / cnt[k]); y.append(v >= thr[held])
            if len(sc) >= 100 and any(y) and not all(y):
                out.append(auc(sc, y))
        return out

    print("%-34s %8s %9s %9s" % ("neighbour chosen by", "n", "mean AUC", "median"))
    print("-" * 64)
    res = {}
    for label, pick in (
        ("ALL training proteins (pooled)", lambda h: [n for n in names if n != h]),
        ("sequence, top 1",   lambda h: [sim[h][0][1]]),
        ("sequence, top 5",   lambda h: [b for _s, b in sim[h][:5]]),
        ("sequence, top 20",  lambda h: [b for _s, b in sim[h][:20]]),
        ("sequence, top 50",  lambda h: [b for _s, b in sim[h][:50]]),
    ):
        v = evaluate(pick)
        if not v:
            continue
        res[label] = mean(v)
        sv = sorted(v)
        print("%-34s %8d %9.3f %9.3f" % (label, len(v), mean(v), sv[len(sv)//2]))
    print("-" * 64)

    pooled = res.get("ALL training proteins (pooled)")
    best = max((v for k, v in res.items() if k.startswith("sequence")), default=None)
    t20 = res.get("sequence, top 20")
    if pooled and t20:
        print("\ntop-20 minus pooled: %+.3f" % (t20 - pooled))
        print("\nPRE-REGISTERED VERDICT (threshold 0.76 success, 0.73 kill):")
        if t20 >= 0.76:
            print("  PASS. Sequence alone picks useful neighbours. The zero-shot")
            print("  protein side is alive and this is the route to build.")
        elif t20 <= 0.73:
            print("  KILL. Sequence-chosen neighbours are no better than pooling.")
            print("  Protein conditioning here is homology retrieval, and the")
            print("  zero-shot protein side is dead. Report it and stop.")
        else:
            print("  INCONCLUSIVE: %.3f sits between the two thresholds." % t20)


if __name__ == "__main__":
    main()
