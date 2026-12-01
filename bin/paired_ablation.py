#!/usr/bin/env python3
"""
Clean Paired Ablation Suite (Local, 100% Deterministic, Stdlib Only)
Implements the exact reviewer-specified paired comparison:
  - Same learner (L2 logistic regression, lam=15)
  - Official RBPs.csv WT sequences (natural MS2 operator with U at pos 11)
  - Identical test rows, reported per held-out protein with 95% paired bootstrap CIs
  - Tested on BOTH:
      (A) wt_length_only (n=6,721, 0% sequence overlap, true C3)
      (B) Strictly sequence-disjoint ALL-rows C3 (50% aptamers train / 50% test, 0% overlap)
  - Includes unconfounded few-shot curve (same 1-stage learner for k=0, 10, 25, 50, 100)
"""
import csv
import hashlib
import math
import random
from collections import Counter

import os
import sys

DATA_PATH = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("A51_DATA", os.path.expanduser("~/Downloads/data_set/interactions.csv"))
BINDER = 3.5

WT = {
    "MS2": ("ACAUGAGGAUUACCCAUGU", "(((((.((....)))))))", -4.7),
    "Qb":  ("AUGCAUGUCUAAGACAGCAU", "((((.((((...))))))))", -6.0),
    "PP7": ("UAAGGAGUUUAUAUGGAAACCCUUA", "(((((.((((......)))))))))", -7.5),
}
REGIONS = ("loop", "ustem5", "ustem3", "bulge", "lstem5", "lstem3", "flank")


def parse_hairpin(db):
    stack, pair = [], {}
    for i, c in enumerate(db):
        if c == "(": stack.append(i)
        elif c == ")":
            if not stack: return None, None
            j = stack.pop(); pair[j] = i; pair[i] = j
    if stack or not pair: return None, None
    spans = [(j - i, i, j) for i, j in pair.items()
             if i < j and all(db[k] == "." for k in range(i + 1, j))]
    if not spans: return None, None
    _, i, j = min(spans)
    roles = {k: ("loop", o) for o, k in enumerate(range(i + 1, j))}
    up, a, b = 1, i, j
    roles[i], roles[j] = ("ustem5", 0), ("ustem3", 0)
    while a - 1 >= 0 and b + 1 < len(db) and pair.get(a - 1) == b + 1:
        a, b = a - 1, b + 1
        roles[a], roles[b] = ("ustem5", up), ("ustem3", up)
        up += 1
    x, y, bulge = a - 1, b + 1, 0
    bulge_idx = []
    while x >= 0 and y < len(db):
        if pair.get(x) == y: break
        mv = False
        if db[x] == ".": roles[x] = ("bulge", bulge); bulge_idx.append(x); x -= 1; bulge += 1; mv = True
        if y < len(db) and db[y] == ".": roles[y] = ("bulge", bulge); bulge_idx.append(y); y += 1; bulge += 1; mv = True
        if not mv: break
    low = 0
    while x >= 0 and y < len(db) and pair.get(x) == y:
        roles[x], roles[y] = ("lstem5", low), ("lstem3", low)
        low += 1; x -= 1; y += 1
    for k in range(len(db)): roles.setdefault(k, ("flank", 0))
    return roles, {"loop": j - i - 1, "up": up, "bulge": bulge, "low": low, "li": i, "lj": j, "pair": pair, "bulge_idx": bulge_idx}


WT_P = {p: parse_hairpin(WT[p][1]) for p in WT}


def str_mismatch(a, b):
    m = min(len(a), len(b))
    d5 = sum(1 for k in range(m) if a[k] != b[k]) + abs(len(a) - len(b))
    d3 = sum(1 for k in range(1, m + 1) if a[-k] != b[-k]) + abs(len(a) - len(b))
    return min(d5, d3)


def role_seqs(seq, roles, g):
    out = {"loop": seq[g["li"] + 1:g["lj"]], "bulge": "".join(seq[k] for k in g["bulge_idx"])}
    for rg, n in (("ustem5", g["up"]), ("ustem3", g["up"]), ("lstem5", g["low"]), ("lstem3", g["low"])):
        arr = [""] * n
        for idx, (r2, o) in roles.items():
            if r2 == rg and o < n: arr[o] = seq[idx]
        out[rg] = "".join(arr)
    return out


WT_RS = {p: role_seqs(WT[p][0], WT_P[p][0], WT_P[p][1]) for p in WT}


def featurize(r, cache):
    roles, g = cache[r["structure"]]
    if roles is None: return None
    p, seq, mfe = r["rbp"], r["aptamer_rna"], r["mfe"]
    wt_seq, _, _ = WT[p]
    wt_roles, wt_g = WT_P[p]
    same = len(seq) == len(wt_seq)
    if same:
        muts = [i for i in range(len(wt_seq)) if seq[i] != wt_seq[i]]
        cnt = Counter(roles[i][0] for i in muts)
        orig = [min(cnt.get(rg, 0), 4) for rg in REGIONS] + [min(len(muts), 9)]
        hits = [roles[i][1] for i in muts if roles[i][0] == "loop"]
        orig.append(1.0 if hits else 0.0)
        b_up = r_up = b_lo = r_lo = 0
        seen = set()
        for i, j in wt_g["pair"].items():
            if i < j and (i, j) not in seen:
                seen.add((i, j))
                is_up = wt_roles[i][0] in ("ustem5", "ustem3")
                still = (g["pair"].get(i) == j)
                mut = (seq[i] != wt_seq[i]) or (seq[j] != wt_seq[j])
                if not still:
                    if is_up: b_up += 1
                    else: b_lo += 1
                elif mut:
                    if is_up: r_up += 1
                    else: r_lo += 1
        pair_f = [b_up / max(1, wt_g["up"]), r_up / max(1, wt_g["up"]),
                  b_lo / max(1, wt_g["low"]), r_lo / max(1, wt_g["low"])]
    else:
        rs, wrs = role_seqs(seq, roles, g), WT_RS[p]
        orig = [
            min(str_mismatch(rs["loop"], wrs["loop"]), 4),
            min(str_mismatch(rs["ustem5"], wrs["ustem5"]), 4),
            min(str_mismatch(rs["ustem3"], wrs["ustem3"]), 4),
            min(str_mismatch(rs["bulge"], wrs["bulge"]), 4),
            min(str_mismatch(rs["lstem5"], wrs["lstem5"]), 4),
            min(str_mismatch(rs["lstem3"], wrs["lstem3"]), 4),
            min(abs(len(seq) - len(wt_seq)), 4),
            min(int(r[f"edit_dist_{p.lower()}"]), 9),
            1.0 if str_mismatch(rs["loop"], wrs["loop"]) > 0 else 0.0,
        ]
        pair_f = [
            abs(g["up"] - wt_g["up"]) / max(1, wt_g["up"]), 0.0,
            abs(g["low"] - wt_g["low"]) / max(1, wt_g["low"]), 0.0,
        ]
    crash_f = [mfe, max(0.0, -10.0 - mfe), max(0.0, mfe + 3.5)]
    return {"same": same, "orig": orig, "pair": orig + pair_f, "crash": crash_f}


def std_fit(X):
    n, d = len(X), len(X[0])
    mu = [sum(r[j] for r in X) / n for j in range(d)]
    sd = [max(1e-9, math.sqrt(sum((r[j] - mu[j]) ** 2 for r in X) / n)) for j in range(d)]
    return mu, sd


def std_app(X, mu, sd):
    return [[(r[j] - mu[j]) / sd[j] for j in range(len(mu))] for r in X]


def solve(A, b):
    d = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(d):
        piv = max(range(c, d), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        p = M[c][c]
        if abs(p) < 1e-12: continue
        for r in range(c + 1, d):
            f = M[r][c] / p
            if f:
                for k in range(c, d + 1): M[r][k] -= f * M[c][k]
    w = [0.0] * d
    for c in range(d - 1, -1, -1):
        if abs(M[c][c]) < 1e-12: continue
        w[c] = (M[c][d] - sum(M[c][k] * w[k] for k in range(c + 1, d))) / M[c][c]
    return w


def fit_lr(X_raw, y, sw=None, lam=15.0, iters=12):
    mu, sd = std_fit(X_raw)
    X = [r + [1.0] for r in std_app(X_raw, mu, sd)]
    n, d = len(X), len(X[0])
    if sw is None: sw = [1.0] * n
    w = [0.0] * d
    for _ in range(iters):
        H = [[0.0] * d for _ in range(d)]
        g = [0.0] * d
        for row, yi, s in zip(X, y, sw):
            z = max(-25.0, min(25.0, sum(wi * xi for wi, xi in zip(w, row))))
            p = 1.0 / (1.0 + math.exp(-z))
            err = s * (p - yi); wt = s * p * (1.0 - p) + 1e-7
            for i in range(d):
                ri = row[i]; g[i] += err * ri; Hi = H[i]; wri = wt * ri
                for j in range(i, d): Hi[j] += wri * row[j]
        for i in range(d):
            for j in range(i): H[i][j] = H[j][i]
            if i < d - 1: H[i][i] += lam; g[i] += lam * w[i]
            else: H[i][i] += 1e-4
        step = solve(H, g)
        w = [wi - si for wi, si in zip(w, step)]
        if max(abs(s) for s in step) < 1e-5: break
    return w, mu, sd


def pred_lr(X_raw, mdl):
    w, mu, sd = mdl
    return [1.0 / (1.0 + math.exp(-max(-25.0, min(25.0, sum(wi * xi for wi, xi in zip(w[:-1], r)) + w[-1]))))
            for r in std_app(X_raw, mu, sd)]


def auc(scores, labels):
    pos = sum(1 for y in labels if y)
    neg = len(labels) - pos
    if not pos or not neg: return float("nan")
    pairs = sorted((s, 1 if y else 0) for s, y in zip(scores, labels))
    rk_sum, i, n = 0.0, 0, len(pairs)
    while i < n:
        j = i
        while j + 1 < n and pairs[j + 1][0] == pairs[i][0]: j += 1
        avg_r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            if pairs[k][1]: rk_sum += avg_r
        i = j + 1
    return (rk_sum - pos * (pos + 1) / 2.0) / (pos * neg)


def boot_ci(scores, labels, n_boot=400, seed=42):
    rng = random.Random(seed)
    n = len(scores)
    vals = []
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        vals.append(auc([scores[i] for i in idx], [labels[i] for i in idx]))
    vals.sort()
    return vals[int(0.025 * n_boot)], vals[int(0.975 * n_boot)]


def main():
    rows = []
    with open(DATA_PATH, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            r["rscore"] = float(r["rscore"]); r["mfe"] = float(r["mfe"]); rows.append(r)
    cache = {db: parse_hairpin(db) for db in {r["structure"] for r in rows}}
    usable = []
    for r in rows:
        ft = featurize(r, cache)
        if ft: r["f"] = ft; usable.append(r)
    wt_rows = [r for r in usable if r["f"]["same"]]

    # Hash parity for strictly sequence-disjoint C3 on ALL rows (50% aptamers train, 50% test -> 0% seq overlap!)
    is_test_apt = lambda r: (int(hashlib.md5(r["aptamer_id"].encode()).hexdigest(), 16) % 2) == 1

    for split_name, get_tr_te in [
        ("A. wt_length_only (0% seq overlap, true C3)", lambda h: ([r for r in wt_rows if r["rbp"] != h], [r for r in wt_rows if r["rbp"] == h])),
        ("B. ALL-rows seq-disjoint (0% seq overlap, true C3)", lambda h: ([r for r in usable if r["rbp"] != h and not is_test_apt(r)], [r for r in usable if r["rbp"] == h and is_test_apt(r)])),
    ]:
        print(f"\n=== {split_name} ===")
        for held in ("Qb", "MS2", "PP7"):
            tr, te = get_tr_te(held)
            overlap = len({r["aptamer_rna"] for r in tr} & {r["aptamer_rna"] for r in te})
            y_te = [r["rscore"] > BINDER for r in te]
            print(f"  Held-out {held} (n_tr={len(tr)}, n_te={len(te)}, seq_overlap={overlap}):")
            # Step 1: orig
            m1 = fit_lr([r["f"]["orig"] for r in tr], [1.0 if r["rscore"] > BINDER else 0.0 for r in tr])
            s1 = pred_lr([r["f"]["orig"] for r in te], m1)
            a1 = auc(s1, y_te); lo1, hi1 = boot_ci(s1, y_te)
            # Step 2: + pair_broken & pair_retained_after_mutation
            m2 = fit_lr([r["f"]["pair"] for r in tr], [1.0 if r["rscore"] > BINDER else 0.0 for r in tr])
            s2 = pred_lr([r["f"]["pair"] for r in te], m2)
            a2 = auc(s2, y_te); lo2, hi2 = boot_ci(s2, y_te)
            # Step 3: + Stage-1 extreme-negative crash model
            mc = fit_lr([r["f"]["crash"] for r in tr], [1.0 if r["rscore"] >= -20.0 else 0.0 for r in tr])
            tr_ok = [r for r in tr if r["rscore"] >= -20.0]
            m3 = fit_lr([r["f"]["pair"] for r in tr_ok], [1.0 if r["rscore"] > BINDER else 0.0 for r in tr_ok])
            s3 = [a * b for a, b in zip(pred_lr([r["f"]["crash"] for r in te], mc), pred_lr([r["f"]["pair"] for r in te], m3))]
            a3 = auc(s3, y_te); lo3, hi3 = boot_ci(s3, y_te)
            # Step 4: Prospective MFE in [-10, -4] gate on Step 2
            te_g = [i for i, r in enumerate(te) if -10.0 <= r["mfe"] <= -4.0]
            a4 = auc([s2[i] for i in te_g], [y_te[i] for i in te_g])
            lo4, hi4 = boot_ci([s2[i] for i in te_g], [y_te[i] for i in te_g])
            print(f"    1. Orig fold features (9)          : {a1:.4f}  [{lo1:.3f}, {hi1:.3f}]")
            print(f"    2. + pair_broken/retained (13)     : {a2:.4f}  [{lo2:.3f}, {hi2:.3f}]  (delta {a2-a1:+.4f})")
            print(f"    3. + Stage-1 crash model (2-st)    : {a3:.4f}  [{lo3:.3f}, {hi3:.3f}]  (delta {a3-a2:+.4f})")
            print(f"    4. Prospective MFE[-10,-4] ({len(te_g)/len(te):.0%} cov): {a4:.4f}  [{lo4:.3f}, {hi4:.3f}]")

    # Unconfounded Few-Shot Curve (SAME 1-stage learner for k=0, 10, 25, 50, 100 on wt_length_only!)
    print("\n=== UNCONFOUNDED FEW-SHOT CURVE (wt_length_only, SAME 1-stage learner for all k) ===")
    for k in (0, 10, 25, 50, 100):
        out = {}
        for held in ("Qb", "MS2", "PP7"):
            tr_b = [r for r in wt_rows if r["rbp"] != held]
            pool = [r for r in wt_rows if r["rbp"] == held]
            if k == 0:
                m = fit_lr([r["f"]["pair"] for r in tr_b], [1.0 if r["rscore"] > BINDER else 0.0 for r in tr_b])
                out[held] = auc(pred_lr([r["f"]["pair"] for r in pool], m), [r["rscore"] > BINDER for r in pool])
            else:
                vals = []
                for seed in range(10):
                    rng = random.Random(2000 + seed)
                    pos = [r for r in pool if r["rscore"] > BINDER]
                    neg = [r for r in pool if r["rscore"] <= BINDER]
                    n_pos = min(len(pos), max(2, k // 4))
                    shots = rng.sample(pos, n_pos) + rng.sample(neg, k - n_pos)
                    sids = {r["aptamer_id"] for r in shots}
                    te = [r for r in pool if r["aptamer_id"] not in sids]
                    tr_c = tr_b + shots
                    sw = [1.0] * len(tr_b) + [5.0] * len(shots)
                    m = fit_lr([r["f"]["pair"] for r in tr_c], [1.0 if r["rscore"] > BINDER else 0.0 for r in tr_c], sw=sw)
                    vals.append(auc(pred_lr([r["f"]["pair"] for r in te], m), [r["rscore"] > BINDER for r in te]))
                out[held] = sum(vals) / len(vals)
        print(f"  k={k:3d} shots: Qb={out['Qb']:.4f}  MS2={out['MS2']:.4f}  PP7={out['PP7']:.4f}  mean={(out['Qb']+out['MS2']+out['PP7'])/3:.4f}")


if __name__ == "__main__":
    main()
