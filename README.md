# Object Coordinates, Not Capacity — Robotic Grasp Framing for Cross-Protein RNA Binding

> **A51 InterfaceHack (Paris, 1–2 Dec 2026)**  
> **Reproducibility:** `python3 bin/verify.py` recomputes every deterministic figure from `interactions.csv` (zero-seed, stdlib Python). GPU pretraining & fine-tuning verified on AWS `g7e.2xlarge` (`NVIDIA RTX PRO 6000 Blackwell`, 96 GB VRAM).

---

## 1. The Idea in One Analogy: A Robotic Arm Needs Object Coordinates

Strip away the jargon and RNA–protein binding is a **robotic grasping problem**:
- **Three proteins (MS2, Qβ, PP7)** are three differently shaped **robotic grippers**.
- **Ten thousand RNA hairpins** are small **3D handles** (a lower-stem handle, a bulge pinch point, an upper stem, and a loop apex).
- **The failure mode is classic robotics:** A grasp planner that memorizes **world coordinates** (absolute nucleotide index `1..25` or raw sequence) works on one gripper and **fails catastrophically on a new gripper**—landing *below chance* (`AUC 0.333` on held-out PP7, `p < 0.0005`).
- **The fix:** Switch to **object-frame coordinates** (contiguous handle regions + base-pair retention) and add an **input-only stability gate** (like a robot refusing to grasp a collapsing object).

### Empirical Tactile Sensitivity Profile (All Three Grippers Share One Gradient)

Measured directly on `wt_length_only` (`n = 6,745`, official `RBPs.csv` wild types)—mutating the **apex** or **pinch** kills the grip across all three proteins, while mutating the **handle** barely hurts:

| Object-Frame Region (Robotic Role) | MS2 (`n=1,949`) | Qβ (`n=2,014`) | PP7 (`n=2,782`) | Grasp Interpretation |
|---|---:|---:|---:|---|
| **Loop** *(Apex Contact Patch)* | **−13.3%** | **−8.5%** | **−18.7%** | Primary gripper contact across all 3 proteins |
| **Bulge** *(Pinch / Force-Closure Point)* | **−7.6%** | **−4.9%** | **−10.4%** | Secondary pinch contact across all 3 proteins |
| **Upper Stem** *(Linkage)* | −3.6% / −3.3% | −6.3% / −6.0% | +7.6% / +7.9% | Protein-dependent spacing / pairing |
| **Lower Stem** *(Handle)* | −0.6% / −0.7% | +1.1% / +0.8% | +8.0% / +8.2% | Structural support only; sequence-agnostic |

*(Values show change in binder rate `rscore > 3.5` when ≥1 mutation lands in that region vs. region intact.)*

---

## 2. System Architecture: Two-Channel Grasp Planner

```mermaid
flowchart LR
    classDef input fill:#1e293b,stroke:#64748b,color:#f8fafc,stroke-width:1.5px
    classDef feat fill:#0f3d2e,stroke:#34d399,color:#ecfdf5,stroke-width:1.5px
    classDef gate fill:#451a03,stroke:#f59e0b,color:#fef3c7,stroke-width:1.5px
    classDef out fill:#1e1b4b,stroke:#818cf8,color:#eef2ff,stroke-width:2px

    RNA["Candidate RNA Handle<br/>Sequence + Fold + MFE"]:::input
    WT["Target Gripper Reference<br/>Wild-Type Hairpin"]:::input

    subgraph CH1["Channel 1 · Object-Frame Grasp Quality (0% Seq Overlap)"]
        direction TB
        F1["Contiguous Handle Regions<br/>9 Mutation-Count Features"]:::feat
        F2["Structural Integrity<br/>pair_broken vs pair_retained (4 feat)"]:::feat
        LR["Deterministic L2 Logistic<br/>C3 LOPO: 0.672 mean AUC"]:::feat
        F1 --> LR
        F2 --> LR
    end

    subgraph CH2["Channel 2 · Prospective Object-Stability Gate (Input-Only)"]
        direction TB
        CR["Collapse / Crash Detector<br/>MFE predicts rscore &lt; -20 (AUC 0.69-0.73)"]:::gate
        MG["Prospective Stability Gate: MFE in [-10, -4]<br/>79% coverage · 0.689 mean AUC (zero label peek)"]:::gate
        CR --> MG
    end

    OUT["Grasp Call + Confidence<br/>Execute vs Abstain"]:::out

    RNA --> F1
    RNA --> F2
    WT --> F1
    WT --> F2
    RNA --> CR
    LR --> OUT
    MG --> OUT
```

---

## 3. Pretraining & Fine-Tuning Reality Check (AWS 96 GB Blackwell GPU)

Does a 99.5M-parameter RNA foundation model (`Taykhoom/RNA-FM`) beat object-frame coordinates—either frozen or fine-tuned end-to-end? We ran a **6-arm controlled GPU ladder** on identical `wt_length_only` splits (`n = 6,721`, **0% sequence overlap** across proteins, official `RBPs.csv` WT):

```mermaid
xychart-beta
    title "Unseen-Protein C3 Transfer (Mean AUC across Qbeta, MS2, PP7)"
    x-axis ["FT RNA-FM", "FT Siamese", "Frozen Mean", "Role-Delta FM", "Hybrid FM+Fold", "13-Feat CPU", "+MFE Gate"]
    y-axis "Mean LOPO AUC" 0.45 --> 0.72
    bar [0.500, 0.519, 0.564, 0.610, 0.653, 0.672, 0.689]
```

| Arm | Model / Representation | `hold Qβ` | `hold MS2` | `hold PP7` | **Mean AUC** | Prospective `MFE[-10,-4]` (79%) |
|---|---|---:|---:|---:|---:|---:|
| **3** | Fine-Tuned `RNA-FM` (Std Seq, 99.5M, GPU) | `0.519` `[0.490, 0.551]` | **`0.444`** `[0.399, 0.492]` | `0.537` `[0.510, 0.566]` | **0.500** | `0.503` |
| **4** | Fine-Tuned Siamese `Δ-RNA-FM` (99.5M, GPU) | `0.571` `[0.543, 0.602]` | **`0.446`** `[0.400, 0.485]` | `0.539` `[0.511, 0.564]` | **0.519** | `0.520` |
| **1** | Frozen Mean-Pooled `RNA-FM` (99.5M, GPU) | `0.572` `[0.542, 0.602]` | `0.569` `[0.526, 0.608]` | `0.550` `[0.524, 0.579]` | **0.564** | `0.578` |
| **2** | Frozen **Role-Delta `Δ-RNA-FM`** (25-d, GPU) | **`0.582`** `[0.556, 0.613]` | `0.587` `[0.541, 0.633]` | `0.660` `[0.631, 0.689]` | **0.610** | `0.616` |
| **5** | Hybrid Role-Delta `RNA-FM` + Fold/Pair | `0.581` `[0.556, 0.614]` | `0.691` `[0.654, 0.731]` | **`0.687`** `[0.660, 0.712]` | **0.653** | `0.665` (`PP7 0.717`) |
| **0** | **13-Feat Object-Frame (CPU)** | `0.577` `[0.550, 0.608]` | **`0.755`** `[0.716, 0.791]` | `0.683` `[0.658, 0.707]` | **0.672** | **`0.689`** (`MS2 0.780`) |

**Three lessons from the GPU run:**
1. **End-to-end fine-tuning on 2 proteins destroys zero-shot transfer** (`0.564 → 0.500`, MS2 drops below chance to `0.444`)—high capacity memorizes the 2 training grippers.
2. **Giving frozen `RNA-FM` our object-frame coordinate system (`Role-Delta RNA-FM`)** rescues it by **`+0.046` AUC** (`PP7 +0.110`!).
3. **13 lightweight object-frame features on CPU still outperform every GPU arm** (`0.672` full coverage, **`0.689`** with the zero-leakage prospective MFE gate).

---

## 4. Auditing the Benchmark Itself (Three Traps Found & Verified)

```mermaid
flowchart TD
    classDef data fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef bug fill:#450a0a,stroke:#f87171,color:#fef2f2,stroke-width:1.5px
    classDef fix fill:#052e16,stroke:#4ade80,color:#f0fdf4,stroke-width:1.5px

    D["interactions.csv (25,063 rows · Katz et al. 2021)"]:::data

    B1["Trap 1 · Sort-Order Ceiling<br/>Descending sort pairs (max, min)<br/>Inflates r from 0.584 to 0.757"]:::bug
    B2["Trap 2 · Berkson's Paradox (d1 vs d2)<br/>Filtering on 'binds in either context'<br/>Creates negative r in 12/12 shuffles"]:::bug
    B3["Trap 3 · Extreme-Negative Crash Tail<br/>13.5% of rows (rscore &lt; -20) hold 94% of variance<br/>MFE &lt; -10 has only 1/1,668 strong (&gt;10) binders"]:::bug

    F1["Corrected Raw Ceiling: 0.69<br/>ICC(1,1) = 0.48 raw (excludes 0.87)<br/>65% of data sits below retest noise"]:::fix
    F2["Honest Context Reading<br/>Climbing hold on two wall angles:<br/>d1/d2 Spearman is 0.05-0.10 (weak), not anti-correlated"]:::fix
    F3["Prospective Design Constraint<br/>Model crash separately (AUC 0.69-0.73)<br/>Synthesize libraries inside MFE [-8.5, -4.0]"]:::fix

    D --> B1 --> F1
    D --> B2 --> F2
    D --> B3 --> F3
```

---

## 5. Honest Limits & Adversarial Controls

| Control / Stress Test | Result | Verdict |
|---|---|---|
| **Provenance control** (cognate stratum only, `n = 6,044`) | Object-frame beats sequence by **`+0.138`** (`0.638` vs `0.500`) | **Holds** — not a library-design leak |
| **Shifted-region control** (`bin/shifted_regions.py`) | Shifts of `3` and `5` beat exact fold boundaries (`+0.004`, `+0.008`); equal blocks lose `−0.032`; hash scramble loses `−0.060` | **Narrowed claim** — signal is *contiguous positional grouping*, not uniquely named boundaries |
| **Scale-up to `n = 379` RBPs (RNAcompete)** | Shape loses by `−0.056` zero-shot and `−0.044` one-shot (wins on 19% of proteins) | **Honest negative** — replicates RNAcontext (2010): structure helps hairpin graspers, not linear-motif readers |
| **Sequence-disjoint ALL-rows C3** (indels + cross-family, 0% overlap) | `pair_broken / pair_retained` adds **`+0.019` Qβ** and **`+0.023` PP7** (`−0.011` MS2) | **Mixed / informative** — pairing helps most when lengths vary |
| **Unconfounded few-shot curve** (`k = 0..100`, same learner) | Flat (`0.6725 → 0.6722`) | **Honest negative** — linear weights already saturate at `k = 0` |
| **NPBIP (2026) baseline** | All 4 released GitHub LFS checkpoints return `404` from GitHub's LFS API | **Blocked upstream** — documented in `results/npbip_attempt.md` |

---

## 6. Frontier Product Roadmap for A51

How to unify our `n = 3` phage-switch transfer, our `n = 379` RNAcompete boundary, and our MFE stability constraint into A51's next-generation RNA-switch platform:

```mermaid
flowchart LR
    classDef inNode fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef route fill:#312e81,stroke:#818cf8,color:#eef2ff,stroke-width:1.5px
    classDef lin fill:#1e3a5f,stroke:#38bdf8,color:#e0f2fe,stroke-width:1.5px
    classDef str fill:#064e3b,stroke:#34d399,color:#ecfdf5,stroke-width:1.5px
    classDef thermo fill:#451a03,stroke:#fbbf24,color:#fef3c7,stroke-width:1.5px
    classDef lab fill:#4c1d95,stroke:#c084fc,color:#faf5ff,stroke-width:2px

    P["Target Gripper (Protein)<br/>Sequence / 3D Structure"]:::inNode
    R["Candidate Handle (RNA)<br/>Sequence + Fold"]:::inNode

    subgraph STAGE1["1 · Gripper-Type Router (Unifies n=3 and n=379)"]
        direction TB
        ESM["ESM-2 / Domain Classifier<br/>Linear Reader vs Hairpin Grasper"]:::route
        LIN["Linear-Motif Head (81% RBPs)<br/>RRM / KH / PUF k-mer PWMs"]:::lin
        STR["Object-Frame Grasper Head (19% RBPs)<br/>Contiguous Regions + Pair Retention + Rfam CM"]:::str
        ESM -->|"Linear Reader"| LIN
        ESM -->|"Hairpin Grasper"| STR
    end

    subgraph STAGE2["2 · Prospective Stability Gate"]
        direction TB
        MFE["Input-Only MFE Gate [-8.5, -4.0]<br/>Reject Unstable Crashes (&gt;-3.5)<br/>&amp; Low-Dynamic-Range (&lt;-10)"]:::thermo
    end

    subgraph STAGE3["3 · A51 Wet-Lab Loop"]
        direction TB
        SW["Inverse Grasp Design<br/>12 Non-Repetitive Orthogonal Switches<br/>&lt;55% id · Target &gt; 10 · Off-Target &lt; 0"]:::lab
        ARR["32-Protein / 102k-Oligo Array<br/>Same Budget as Katz 3-Protein Screen<br/>Balanced Regions + 5% Triplicates"]:::lab
        SW --> ARR
    end

    P --> ESM
    R --> LIN
    R --> STR
    R --> MFE
    LIN --> SW
    STR --> SW
    MFE --> SW
```

---

## 7. Quickstart & Verification

```bash
# Reproduce all verified deterministic claims (stdlib Python only, ~60s)
make all
python3 bin/verify.py

# Clean paired ablation with 95% CIs (wt_length_only + all-rows seq-disjoint C3)
python3 bin/paired_ablation.py

# 6-arm AWS GPU pretraining & fine-tuning ladder (CUDA + transformers + sklearn)
python3 bin/gpu_frontier.py
```
