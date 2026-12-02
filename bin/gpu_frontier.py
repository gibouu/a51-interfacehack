#!/usr/bin/env python3
"""
AWS 96GB Blackwell GPU Pretraining & Fine-Tuning Frontier Suite
Tests 5 strictly leak-free C3 cross-protein transfer arms on identical wt_length_only splits (0% seq overlap):
  Arm 1: Frozen Mean-Pooled RNA-FM (99.5M params) [reproduces baseline]
  Arm 2: Frozen WT-Relative Role-Pooled Delta-RNA-FM (per-region embedding shift from WT)
  Arm 3: End-to-End Fine-Tuned RNA-FM (standard sequence classifier, top 3 layers unfrozen)
  Arm 4: End-to-End Fine-Tuned Siamese Delta-RNA-FM ([h(var), h(WT), h(var)-h(WT), h(var)*h(WT)])
  Arm 5: Hybrid Frozen Delta-RNA-FM + Contiguous Fold + Pair-Broken/Retained Features
Plus prospective input-only MFE[-10, -4] gate and per-protein 95% bootstrap CIs.
"""
import csv
import math
import os
import random
import time
from collections import Counter

import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
from transformers import AutoTokenizer, AutoModel

import sys

DATA_PATH = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("A51_DATA", "/home/ubuntu/interactions.csv")
# Third-party mirror. The upstream ml4bio/RNA-FM CODE is MIT; its official
# weights repo is not publicly readable, so this mirror's "license: mit" tag is
# the mirror maintainer's claim and we cannot verify it upstream. Declared in
# the README. Nothing in the headline result depends on this comparison.
MODEL_NAME = "Taykhoom/RNA-FM"
BINDER = 3.5

WT = {
    "MS2": ("ACAUGAGGAUUACCCAUGU", "(((((.((....)))))))", -4.7),
    "Qb":  ("AUGCAUGUCUAAGACAGCAU", "((((.((((...))))))))", -6.0),
    "PP7": ("UAAGGAGUUUAUAUGGAAACCCUUA", "(((((.((((......)))))))))", -7.5),
}
REGIONS = ("loop", "ustem5", "ustem3", "bulge", "lstem5", "lstem3", "flank")


def set_seed(s=42):
    random.seed(s)
    np.random.seed(s)
    torch.manual_seed(s)
    torch.cuda.manual_seed_all(s)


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
    while x >= 0 and y < len(db):
        if pair.get(x) == y: break
        mv = False
        if db[x] == ".": roles[x] = ("bulge", bulge); x -= 1; bulge += 1; mv = True
        if y < len(db) and db[y] == ".": roles[y] = ("bulge", bulge); y += 1; bulge += 1; mv = True
        if not mv: break
    low = 0
    while x >= 0 and y < len(db) and pair.get(x) == y:
        roles[x], roles[y] = ("lstem5", low), ("lstem3", low)
        low += 1; x -= 1; y += 1
    for k in range(len(db)): roles.setdefault(k, ("flank", 0))
    return roles, {"loop": j - i - 1, "up": up, "bulge": bulge, "low": low, "pair": pair}


WT_P = {p: parse_hairpin(WT[p][1]) for p in WT}


def hand_features(r, cache):
    roles, g = cache[r["structure"]]
    if roles is None: return None
    p, seq = r["rbp"], r["aptamer_rna"]
    wt_seq = WT[p][0]
    if len(seq) != len(wt_seq): return None
    wt_roles, wt_g = WT_P[p]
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
    return np.array(orig + pair_f, dtype=np.float32)


def boot_ci(y_true, y_score, n_boot=400, seed=42):
    rng = np.random.RandomState(seed)
    n = len(y_true)
    vals = []
    for _ in range(n_boot):
        idx = rng.randint(0, n, n)
        if len(np.unique(y_true[idx])) < 2: continue
        vals.append(roc_auc_score(y_true[idx], y_score[idx]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def extract_per_token_embeddings(seqs, tok, mdl, dev):
    """Return dict: seq -> np.ndarray of shape (len(seq), D) for nucleotide tokens only."""
    mdl.eval()
    out = {}
    B = 128
    with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16):
        for i in range(0, len(seqs), B):
            batch = seqs[i:i + B]
            enc = tok(batch, return_tensors="pt", padding=True).to(dev)
            h = mdl(**enc).last_hidden_state.float().cpu().numpy()
            for k, s in enumerate(batch):
                # RNA-FM adds <cls> at 0 and <eos> at len(s)+1
                L = len(s)
                if h.shape[1] >= L + 2:
                    tok_h = h[k, 1:L + 1, :]
                else:
                    tok_h = h[k, :L, :]
                out[s] = tok_h
    return out


def delta_role_features(r, tok_emb, cache):
    """Compute WT-relative RNA-FM representation shifts globally and per contiguous fold region."""
    p, seq = r["rbp"], r["aptamer_rna"]
    wt_seq = WT[p][0]
    h_var = tok_emb[seq]          # (L, D)
    h_wt = tok_emb[wt_seq]        # (L, D)
    wt_roles, _ = WT_P[p]

    # Global mean-pooled shift
    m_var = h_var.mean(axis=0)
    m_wt = h_wt.mean(axis=0)
    g_l2 = float(np.linalg.norm(m_var - m_wt))
    g_cos = float(np.dot(m_var, m_wt) / (np.linalg.norm(m_var) * np.linalg.norm(m_wt) + 1e-8))

    # Per-token L2 shift summary
    tok_diff = np.linalg.norm(h_var - h_wt, axis=1)  # (L,)
    feats = [g_l2, g_cos, float(tok_diff.mean()), float(tok_diff.max())]

    # Per-region L2 shift and cosine similarity
    for rg in REGIONS:
        idxs = [i for i in range(len(wt_seq)) if wt_roles[i][0] == rg]
        if idxs:
            rv = h_var[idxs].mean(axis=0)
            rw = h_wt[idxs].mean(axis=0)
            r_l2 = float(np.linalg.norm(rv - rw))
            r_cos = float(np.dot(rv, rw) / (np.linalg.norm(rv) * np.linalg.norm(rw) + 1e-8))
            r_max = float(tok_diff[idxs].max())
        else:
            r_l2, r_cos, r_max = 0.0, 1.0, 0.0
        feats.extend([r_l2, r_cos, r_max])
    return np.array(feats, dtype=np.float32)


class FinetuneRNAFM(nn.Module):
    def __init__(self, base_model, siamese=False, unfreeze_layers=3):
        super().__init__()
        self.encoder = base_model
        self.siamese = siamese
        # Freeze all, then unfreeze last N transformer layers
        for param in self.encoder.parameters():
            param.requires_grad = False
        # Find encoder layers list
        layers = None
        for attr_path in (("encoder", "layer"), ("encoder", "layers"), ("layers",)):
            obj = self.encoder
            for a in attr_path:
                obj = getattr(obj, a, None)
                if obj is None:
                    break
            if obj is not None and isinstance(obj, nn.ModuleList):
                layers = obj
                break
        if layers is not None:
            for layer in layers[-unfreeze_layers:]:
                for param in layer.parameters():
                    param.requires_grad = True
        else:
            # Fallback: unfreeze all parameters if layer list not found
            for param in self.encoder.parameters():
                param.requires_grad = True
        dim = getattr(self.encoder.config, "hidden_size", getattr(self.encoder.config, "embed_dim", 640))
        in_dim = dim * 4 if siamese else dim
        self.head = nn.Sequential(
            nn.LayerNorm(in_dim),
            nn.Dropout(0.2),
            nn.Linear(in_dim, 128),
            nn.GELU(),
            nn.Dropout(0.2),
            nn.Linear(128, 1),
        )

    def encode_pool(self, input_ids, attention_mask):
        h = self.encoder(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state
        mask = attention_mask.unsqueeze(-1).float()
        return (h * mask).sum(1) / mask.sum(1).clamp(min=1.0)

    def forward(self, ids_v, mask_v, ids_w=None, mask_w=None):
        hv = self.encode_pool(ids_v, mask_v)
        if self.siamese:
            hw = self.encode_pool(ids_w, mask_w)
            feat = torch.cat([hv, hw, hv - hw, hv * hw], dim=-1)
        else:
            feat = hv
        return self.head(feat).squeeze(-1)


def run_finetune_lopo(wt_rows, tok, dev, siamese=False, epochs=5, lr=1e-4, batch_size=64):
    res_scores = {}
    for held in ("Qb", "MS2", "PP7"):
        set_seed(42)
        tr = [r for r in wt_rows if r["rbp"] != held]
        te = [r for r in wt_rows if r["rbp"] == held]

        tr_v = tok([r["aptamer_rna"] for r in tr], return_tensors="pt", padding=True)
        te_v = tok([r["aptamer_rna"] for r in te], return_tensors="pt", padding=True)
        tr_w = tok([WT[r["rbp"]][0] for r in tr], return_tensors="pt", padding=True)
        te_w = tok([WT[r["rbp"]][0] for r in te], return_tensors="pt", padding=True)
        y_tr = torch.tensor([1.0 if r["rscore"] > BINDER else 0.0 for r in tr], dtype=torch.float32)

        pos_w = (len(y_tr) - y_tr.sum()) / y_tr.sum().clamp(min=1.0)
        ds = TensorDataset(tr_v["input_ids"], tr_v["attention_mask"], tr_w["input_ids"], tr_w["attention_mask"], y_tr)
        dl = DataLoader(ds, batch_size=batch_size, shuffle=True)

        base = AutoModel.from_pretrained(MODEL_NAME, trust_remote_code=True)
        net = FinetuneRNAFM(base, siamese=siamese, unfreeze_layers=3).to(dev)
        opt = torch.optim.AdamW([p for p in net.parameters() if p.requires_grad], lr=lr, weight_decay=0.01)
        loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_w.to(dev))

        net.train()
        for ep in range(epochs):
            for iv, mv, iw, mw, y in dl:
                iv, mv, iw, mw, y = iv.to(dev), mv.to(dev), iw.to(dev), mw.to(dev), y.to(dev)
                opt.zero_grad()
                with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                    logits = net(iv, mv, iw, mw)
                    loss = loss_fn(logits, y)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
                opt.step()

        net.eval()
        preds = []
        with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16):
            for i in range(0, len(te), 128):
                iv = te_v["input_ids"][i:i + 128].to(dev)
                mv = te_v["attention_mask"][i:i + 128].to(dev)
                iw = te_w["input_ids"][i:i + 128].to(dev)
                mw = te_w["attention_mask"][i:i + 128].to(dev)
                preds.append(torch.sigmoid(net(iv, mv, iw, mw)).float().cpu().numpy())
        res_scores[held] = np.concatenate(preds)
        del net, base
        torch.cuda.empty_cache()
    return res_scores


def eval_linear_lopo(wt_rows, X_all, C=0.1):
    scores = {}
    for held in ("Qb", "MS2", "PP7"):
        tr_idx = [i for i, r in enumerate(wt_rows) if r["rbp"] != held]
        te_idx = [i for i, r in enumerate(wt_rows) if r["rbp"] == held]
        sc = StandardScaler()
        X_tr = sc.fit_transform(X_all[tr_idx])
        X_te = sc.transform(X_all[te_idx])
        y_tr = np.array([1 if wt_rows[i]["rscore"] > BINDER else 0 for i in tr_idx])
        clf = LogisticRegression(C=C, max_iter=1000)
        clf.fit(X_tr, y_tr)
        scores[held] = clf.predict_proba(X_te)[:, 1]
    return scores


def report_arm(name, wt_rows, scores_by_p):
    aucs = []
    parts = []
    for p in ("Qb", "MS2", "PP7"):
        te = [r for r in wt_rows if r["rbp"] == p]
        y = np.array([1 if r["rscore"] > BINDER else 0 for r in te])
        s = scores_by_p[p]
        a = roc_auc_score(y, s)
        lo, hi = boot_ci(y, s)
        aucs.append(a)
        parts.append(f"{p}={a:.4f}[{lo:.3f},{hi:.3f}]")
    print(f"  {name:<42s}  " + "  ".join(parts) + f"  MEAN={np.mean(aucs):.4f}")

    # Also report prospective input-only MFE[-10, -4] gate
    g_aucs = []
    for p in ("Qb", "MS2", "PP7"):
        te = [r for r in wt_rows if r["rbp"] == p]
        mask = np.array([-10.0 <= r["mfe"] <= -4.0 for r in te])
        y = np.array([1 if r["rscore"] > BINDER else 0 for r in te])[mask]
        s = scores_by_p[p][mask]
        g_aucs.append(roc_auc_score(y, s))
    print(f"    -> Prospective MFE[-10,-4] gate (79%):   Qb={g_aucs[0]:.4f}  MS2={g_aucs[1]:.4f}  PP7={g_aucs[2]:.4f}  MEAN={np.mean(g_aucs):.4f}")


def main():
    t0 = time.time()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {dev} ({torch.cuda.get_device_name(0) if dev == 'cuda' else 'cpu'})")

    rows = []
    with open(DATA_PATH, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            r["rscore"] = float(r["rscore"])
            r["mfe"] = float(r["mfe"])
            rows.append(r)

    cache = {db: parse_hairpin(db) for db in {r["structure"] for r in rows}}
    wt_rows = []
    X_hand = []
    for r in rows:
        hf = hand_features(r, cache)
        if hf is not None:
            wt_rows.append(r)
            X_hand.append(hf)
    X_hand = np.stack(X_hand)
    print(f"Loaded {len(wt_rows)} wt_length_only rows (0% seq overlap across proteins)")

    tok = AutoTokenizer.from_pretrained(MODEL_NAME, trust_remote_code=True)
    mdl = AutoModel.from_pretrained(MODEL_NAME, trust_remote_code=True).to(dev)

    uniq_seqs = sorted({r["aptamer_rna"] for r in wt_rows} | {WT[p][0] for p in WT})
    print(f"Extracting per-nucleotide RNA-FM embeddings for {len(uniq_seqs)} sequences...")
    tok_emb = extract_per_token_embeddings(uniq_seqs, tok, mdl, dev)
    del mdl
    torch.cuda.empty_cache()
    print(f"Embeddings extracted in {time.time() - t0:.1f}s")

    X_mean = np.stack([tok_emb[r["aptamer_rna"]].mean(axis=0) for r in wt_rows])
    X_delta = np.stack([delta_role_features(r, tok_emb, cache) for r in wt_rows])
    X_hybrid = np.concatenate([X_hand, X_delta], axis=1)

    print("\n=== GPU + PRETRAINED C3 CROSS-PROTEIN BENCHMARK (0% Seq Overlap, Official RBPs.csv WT) ===")
    report_arm("0. Hand-built 13-feat (fold+pair, CPU)", wt_rows, eval_linear_lopo(wt_rows, X_hand, C=0.1))
    report_arm("1. Frozen Mean-Pooled RNA-FM (99.5M)", wt_rows, eval_linear_lopo(wt_rows, X_mean, C=0.05))
    report_arm("2. Frozen Role-Delta RNA-FM (25-d)", wt_rows, eval_linear_lopo(wt_rows, X_delta, C=0.1))
    report_arm("5. Hybrid Role-Delta RNA-FM + Fold+Pair", wt_rows, eval_linear_lopo(wt_rows, X_hybrid, C=0.05))

    print("\nRunning End-to-End Fine-Tuning of RNA-FM (top 3 layers + head, 5 epochs x 3 folds)...")
    t1 = time.time()
    ft_std = run_finetune_lopo(wt_rows, tok, dev, siamese=False, epochs=5, lr=1e-4)
    report_arm("3. Fine-Tuned RNA-FM (Std Sequence)", wt_rows, ft_std)
    print(f"  (Standard FT finished in {time.time() - t1:.1f}s)")

    t2 = time.time()
    ft_siam = run_finetune_lopo(wt_rows, tok, dev, siamese=True, epochs=5, lr=1e-4)
    report_arm("4. Fine-Tuned Siamese Delta-RNA-FM", wt_rows, ft_siam)
    print(f"  (Siamese FT finished in {time.time() - t2:.1f}s)")

    print(f"\nTotal GPU benchmark runtime: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
