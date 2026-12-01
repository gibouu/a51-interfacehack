#!/usr/bin/env python3
"""The capacity arm that needs outside knowledge: a pretrained RNA model.

RUN THIS ON THE AWS NOTEBOOK, NOT A LAPTOP.
  - needs torch; the local machine has none and its Python 3.15 is too new for
    prebuilt wheels, which is an hour-eating trap on a hackathon clock
  - SageMaker notebook, lifecycle config claude-code-notebook, ml.g5.xlarge
  - raise the notebook disk above the 5 GB default before pulling weights

WHY IT IS BUILT THIS WAY. The point is not "what does a big model score". It
is whether outside knowledge closes the cross-protein gap that extra capacity
does not. So this uses THE SAME fold assignment and THE SAME two tests as
bin/benchmark_exact.py -- md5(aptamer_id) mod 5, out-of-fold within protein,
and hold-one-protein-out across. Any difference is the representation, not
the evaluation.

LICENCES, checked rather than assumed:
  ml4bio/RNA-FM code is MIT. Its official HF repo is not publicly readable;
  the Taykhoom/RNA-FM mirror carries license: mit (the mirror-maker's claim).
  The multimolecule/* mirrors are the easiest install and are AGPL-3.0, which
  differs from upstream -- fine for a weekend, a real decision if anything is
  hosted. RiNALMo is Apache-2.0 code with CC BY 4.0 weights, the cleanest
  story, but its official install wants flash-attn==2.3.2 which builds from
  source and can take an hour or fail. Do not put that on the critical path.

  pip install torch transformers        # then MODEL below
"""
import csv, hashlib, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.data import load, usable, wt_length_only, BINDER, WT
from src.metrics import auc, spearman, mean

# Verified 1 Dec 2026 against the HF API, not assumed:
#   ml4bio/RNA-FM        HTTP 401, official repo is NOT publicly readable
#   Taykhoom/RNA-FM      HTTP 200, license mit, 99,521,305 params, 398 MB
#                        self-contained: ships configuration/modeling/tokenization
#                        .py, so plain transformers + trust_remote_code works and
#                        NO extra package is needed.  <-- chosen
#   multimolecule/rnafm  HTTP 200 but AGPL-3.0, and its config has no auto_map,
#                        so it needs `pip install multimolecule` (also AGPL, pulls
#                        chanfig/danling/datasets/matplotlib). Heavier, copyleft.
#   multimolecule/rinalmo HTTP 401, not readable
#   cuhkaih/rnafm        apache-2.0 but raw .pth with no config.json, not loadable
#                        through transformers
# The remote code was read before being trusted: 588 lines, pure model definition,
# no network, no subprocess, no pickle, no eval. os/open appear only in the
# tokenizer for reading and writing its vocab file.
MODEL = os.environ.get("A51_MODEL", "Taykhoom/RNA-FM")
CACHE = os.environ.get("A51_EMB", "embeddings.tsv")
K = 5
fold = lambda i: int(hashlib.md5(i.encode()).hexdigest(), 16) % K


def embed(seqs):
    """Mean-pooled embedding per sequence. Cached to disk: compute once."""
    if os.path.exists(CACHE):
        out = {}
        with open(CACHE) as fh:
            for line in fh:
                k, v = line.rstrip("\n").split("\t", 1)
                out[k] = [float(x) for x in v.split(",")]
        missing = [s for s in seqs if s not in out]
        if not missing:
            print(f"embeddings: {len(out)} loaded from {CACHE}")
            return out
        print(f"embeddings: {len(out)} cached, {len(missing)} to compute")
        seqs = missing
    else:
        out = {}
    import torch
    from transformers import AutoTokenizer, AutoModel
    tok = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
    mdl = AutoModel.from_pretrained(MODEL, trust_remote_code=True).eval()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    mdl = mdl.to(dev)
    print(f"model {MODEL} on {dev}")
    B = 64
    with torch.no_grad():
        for i in range(0, len(seqs), B):
            batch = seqs[i:i + B]
            enc = tok(batch, return_tensors="pt", padding=True).to(dev)
            h = mdl(**enc).last_hidden_state
            mask = enc["attention_mask"].unsqueeze(-1).float()
            pooled = (h * mask).sum(1) / mask.sum(1)
            for s, v in zip(batch, pooled.cpu().tolist()):
                out[s] = v
            if i % (B * 20) == 0:
                print(f"  {i}/{len(seqs)}")
    with open(CACHE, "w") as fh:
        for k, v in out.items():
            fh.write(k + "\t" + ",".join(f"{x:.5f}" for x in v) + "\n")
    print(f"embeddings cached to {CACHE}")
    return out


def ridge(X, y, lam=1.0):
    """Closed-form ridge. Normal equations, no solver, no seed."""
    n, d = len(X), len(X[0])
    Xb = [row + [1.0] for row in X]
    d += 1
    A = [[0.0] * d for _ in range(d)]
    b = [0.0] * d
    for row, t in zip(Xb, y):
        for i in range(d):
            ri = row[i]
            if ri:
                b[i] += ri * t
                Ai = A[i]
                for j in range(i, d):
                    Ai[j] += ri * row[j]
    for i in range(d):
        for j in range(i):
            A[i][j] = A[j][i]
        A[i][i] += lam
    for c in range(d):                      # Gaussian elimination
        piv = max(range(c, d), key=lambda r: abs(A[r][c]))
        A[c], A[piv] = A[piv], A[c]
        b[c], b[piv] = b[piv], b[c]
        p = A[c][c]
        if abs(p) < 1e-12:
            continue
        for r in range(c + 1, d):
            f = A[r][c] / p
            if f:
                for k2 in range(c, d):
                    A[r][k2] -= f * A[c][k2]
                b[r] -= f * b[c]
    w = [0.0] * d
    for c in range(d - 1, -1, -1):
        if abs(A[c][c]) < 1e-12:
            continue
        w[c] = (b[c] - sum(A[c][k2] * w[k2] for k2 in range(c + 1, d))) / A[c][c]
    return w


def predict(X, w):
    return [sum(a * b for a, b in zip(row + [1.0], w)) for row in X]


if __name__ == "__main__":
    rows = usable(load(sys.argv[1] if len(sys.argv) > 1 else None))
    E = embed(sorted({r["aptamer_rna"] for r in rows}))
    rows = [r for r in rows if r["aptamer_rna"] in E]
    print(f"{len(rows)} rows, {len(E)} embeddings, dim {len(next(iter(E.values())))}\n")

    print("WITHIN PROTEIN — same folds as the hand-built benchmark")
    print(f"{'protein':<8}{'AUC':>9}{'Spearman':>11}")
    for p in ("MS2", "Qb", "PP7"):
        sub = [r for r in rows if r["rbp"] == p]
        oof = {}
        for f in range(K):
            tr = [r for r in sub if fold(r["aptamer_id"]) != f]
            te = [r for r in sub if fold(r["aptamer_id"]) == f]
            if not te:
                continue
            w = ridge([E[r["aptamer_rna"]] for r in tr],
                      [1.0 if r["rscore"] > BINDER else 0.0 for r in tr])
            for r, v in zip(te, predict([E[r["aptamer_rna"]] for r in te], w)):
                oof[id(r)] = v
        s = [oof[id(r)] for r in sub if id(r) in oof]
        y = [r["rscore"] for r in sub if id(r) in oof]
        print(f"{p:<8}{auc(s,[v>BINDER for v in y]):>9.3f}{spearman(s,y):>11.3f}")

    print("\nACROSS PROTEINS — the test Andrea named. Deterministic, three folds.")
    same = wt_length_only(rows)
    print(f"{'held out':<10}{'AUC':>9}")
    vals = []
    for held in ("Qb", "MS2", "PP7"):
        tr = [r for r in same if r["rbp"] != held]
        te = [r for r in same if r["rbp"] == held]
        w = ridge([E[r["aptamer_rna"]] for r in tr],
                  [1.0 if r["rscore"] > BINDER else 0.0 for r in tr])
        v = auc(predict([E[r["aptamer_rna"]] for r in te], w),
                [r["rscore"] > BINDER for r in te])
        vals.append(v)
        print(f"{held:<10}{v:>9.3f}")
    print(f"{'mean':<10}{mean(vals):>9.3f}")
    print("\nCompare against bin/benchmark_exact.py on the same folds:")
    print("  hand-built sequence features, ~400 of them : 0.522 mean across")
    print("  anatomy, 8 features                        : 0.649 mean across")
    print("\nIf the pretrained model beats 0.649 across proteins, outside knowledge")
    print("is the lever and our claim needs revising. If it lands near the sequence")
    print("models, the claim holds and now has its strongest control.")
