# Grip, Don't Memorize

### Object-frame coordinates for zero-shot RNA–protein binding

**Team Low Cortisol** · A51 InterfaceHack, Agoranov, Paris · 1–2 December 2026

---

> # 🚀 [Launch the Live Interactive Demo Website &rarr;](https://gibouu.github.io/a51-interfacehack/)
>
> **Primary:** [`gibouu.github.io/a51-interfacehack`](https://gibouu.github.io/a51-interfacehack/) &nbsp;·&nbsp; **Mirror:** [`docs-sage-three-45.vercel.app`](https://docs-sage-three-45.vercel.app)
>
> Drive the **real fitted zero-shot model** directly in your browser — no server, no install. Mutate any RNA base and watch the β-sheet coat-protein dimer lock or release in real time, zoom continuously from a whole bacterium down to a single nucleotide, or roll a brand-new hairpin handle on the fly.

---

## Abstract

A rule learned at a position along an RNA hairpin does not transfer to a hairpin of a
different length: counting along the strand, the tenth base is in the loop of MS2 and Qβ
and in the stem of PP7. We therefore index every base not by its position but by its
**anatomical part in the wild type's own fold** — loop, bulge, upper stem, lower stem —
and count mutations per part. Nine features, one L2 logistic regression, Python standard
library, deterministic.

Secondary structure as a *feature* is standard in this field and we claim none of it. The claim
is structure as a **coordinate system**, and the two are separable by a single control: hold the
nine features and the learner fixed, and move only where the part boundaries fall. Shift them by
three bases and the model drops to **0.482 — below chance**. Features that merely encoded structure
would survive that, because they would still be counting structure. A frame does not survive it.
That control, not the features, is the contribution.

Evaluated by holding out an **entire protein** (train on two, predict the third, zero
sequence overlap), this reaches a mean AUC of **0.675**. Against the control that groups
positions but discards the fold it gains **+0.055**; paired bootstrap over 2,000 resamples
on identical test rows puts that interval clear of zero on two of three proteins. Shifting
only the part boundaries by three bases, with the feature set otherwise unchanged, drops
the model to 0.482 — below chance. The gain is the coordinate system, not the capacity.

Against the baseline the brief names, Katz et al. 2021, using **their** published figures:
our mean is 0.675 against their 0.684, while their model was trained on 15,000 labelled
examples of the protein it scores and ours had seen none of it. Thirty times more training
data is worth +0.072 to them; changing the coordinate frame is worth +0.154 to us.

| Held-out protein | Ours, never trained on it | Katz, trained on 15,000 rows of it |
|---|---:|---:|
| MS2 | **0.752** | 0.637 |
| PP7 | 0.679 | 0.685 |
| Qβ | 0.594 | 0.729 |
| **mean** | **0.675** | 0.684 |

---

## 🎯 1. The Problem: Why Molecular Switches Break on New Proteins

Inside a living cell, bacteriophage coat proteins (**MS2**, **Qβ**, **PP7**) act as programmable biological off-switches—gripping an RNA hairpin right after a gene's start codon to control translation. Designing **new, orthogonal RNA switches** is foundational for cellular logic circuits, smart RNA therapeutics, and nanoscale molecular actuators.

**The bottleneck:** Standard sequence models only work on the exact protein they were trained on. Ask them to generalize to an *unseen* protein (zero sequence overlap, C3 transfer), and they drop to chance (`0.520` under matched L2 logistic) or even **invert below chance** (`0.333` under Naive Bayes on PP7).

> [!IMPORTANT]
> **Why?** A 19-nt MS2 hairpin and a 25-nt PP7 hairpin do not align along the linear string. Index 9 is a **loop** base in MS2 and a **stem** base in PP7. Memorizing string indices is like teaching a robotic arm to grab a handle by memorizing GPS coordinates on a table—swap the gripper or resize the handle, and the grasp fails.

---

## 🦾 2. What We Did Differently: Object-Frame Grasp Coordinates

We treat every RNA hairpin as a **mechanical handle** in the target gripper's own coordinate frame (`wt_roles`):

```mermaid
flowchart TB
    classDef apex fill:#059669,stroke:#34d399,color:#ffffff,stroke-width:2px
    classDef pinch fill:#d97706,stroke:#fbbf24,color:#ffffff,stroke-width:2px
    classDef link fill:#2563eb,stroke:#60a5fa,color:#ffffff,stroke-width:1.5px
    classDef handle fill:#334155,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px

    L["🟢 LOOP APEX — Primary Contact Patch<br/>Mutating here drops binding −8.5% to −18.7% across ALL 3 grippers"]:::apex
    U["🔵 UPPER STEM — Structural Linkage<br/>Separates pair_broken vs. pair_retained_after_mutation"]:::link
    B["🟠 BULGE — Pinch / Force-Closure Point<br/>Mutating here drops binding −4.9% to −10.4% across ALL 3 grippers"]:::pinch
    H["⚪ LOWER STEM — Handle Support<br/>Sequence-agnostic (−0.7% to +8.2%): holds posture, not chemistry"]:::handle

    L --- U --- B --- H
```

#### The 9 Object-Frame Variables (From Hairpin Fold to Binding Score)

```mermaid
flowchart LR
    classDef inBox fill:#0f172a,stroke:#64748b,color:#f8fafc
    classDef crit fill:#7f1d1d,stroke:#f87171,color:#fef2f2,stroke-width:2px
    classDef stem fill:#1e3a8a,stroke:#60a5fa,color:#eff6ff
    classDef guard fill:#334155,stroke:#94a3b8,color:#e2e8f0
    classDef out fill:#065f46,stroke:#34d399,color:#ecfdf5,stroke-width:2px

    IN["Variant + WT Hairpin<br/>(same length)"]:::inBox

    subgraph F9["9 Object-Frame Features (bin/unified_benchmark.py)"]
        direction TB
        C["Critical Contact Penalties<br/>• loop (mutations in apical loop)<br/>• loop_hit (0/1 if any loop base mutates)<br/>• bulge (mutations in asymmetric bulge)<br/>• nmut (total mutations vs. WT)"]:::crit
        S["Structural Stem Counts<br/>• ustem5 / ustem3 (upper stem 5' & 3')<br/>• lstem5 / lstem3 (lower stem 5' & 3')"]:::stem
        G["Scope Guard<br/>• flank (unpaired tails; wt = 0.0 -> explicit abstain)"]:::guard
    end

    LR["Standardized L2 Logistic<br/>(λ = 15, Newton-IRLS)<br/>Trained on 2 other proteins"]:::inBox
    OUT["P(bind) + Youden's-J Gate<br/>(threshold set on training proteins only)<br/>+ MFE Sensor [−10, −4]"]:::out

    IN --> C
    IN --> S
    IN --> G
    C --> LR
    S --> LR
    G --> LR
    LR --> OUT
```

### Proof That the Real Fold Boundaries Are Privileged (Not Arbitrary Grouping!)

![Object-Frame Tactile Sensitivity Heatmap and Matched C3 Transfer Ladder](assets/fig1_tactile_and_ladder.svg)

Under a **single matched pipeline** (same `n = 6,721` same-length rows, 0% sequence overlap, same deterministic L2 logistic learner, 2,000 paired bootstrap resamples), **real WT-frame anatomical fold boundaries beat every single control**:

- **vs. Absolute Sequence One-Hot (`0.520`):** **`+0.154`** mean AUC — **all 3 paired 95% CIs exclude zero** (`Qβ +0.078`, `MS2 +0.211`, `PP7 +0.174`).
- **vs. 7 Equal String Bins, Fold Ignored (`0.620`):** **`+0.055`** mean AUC — isolates the pure fold-boundary gain (`MS2 +0.109 [+0.085, +0.133]`, `PP7 +0.039 [+0.019, +0.059]`, both excluding zero).
- **vs. Shifted Fold Boundaries (`+1 / +3 / +5`):** Beats every shift by **`+0.091` to `+0.193`** (`REAL = 0.675` vs. `Shift +3 = 0.482`).
- **Adding `pair_broken` & `pair_retained_after_mutation` (13 feat):** Lifts mean C3 AUC to **`0.6793`** (`MS2 = 0.7573`, `PP7 = 0.6883`, with PP7's paired 95% CI `[+0.0030, +0.0166]` excluding zero).

---

## 🛡️ 3. Breakthrough for Autonomous & Nanorobotic Systems: Physical Sensor vs. Learned Confidence

In safety-critical robotics and molecular engineering, knowing **when to abstain** is as important as predicting well. When we compared **abstaining via the model's own learned confidence** against **abstaining via a physical stability sensor (`MFE ∈ [−10, −4]` kcal/mol)** at exact matched coverage:

![Physical MFE Stability Sensor vs Learned Confidence Abstention](assets/fig2_sensor_vs_confidence.svg)

```mermaid
flowchart LR
    classDef inBox fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef grip fill:#064e3b,stroke:#34d399,color:#ecfdf5,stroke-width:2px
    classDef gate fill:#451a03,stroke:#fbbf24,color:#fef3c7,stroke-width:2px
    classDef outBox fill:#312e81,stroke:#818cf8,color:#eef2ff,stroke-width:2px

    RNA["🧬 Candidate RNA Handle<br/>Sequence + Fold + MFE"]:::inBox
    REF["🦾 Target Gripper Reference<br/>Wild-Type Hairpin"]:::inBox

    subgraph CH1["Channel 1 · Object-Frame Grasp Scorer (Full Coverage)"]
        direction TB
        G1["9 WT-Frame Fold Features<br/>+ 4 Pair-Retention Features"]:::grip
        G2["Deterministic L2 Logistic<br/>0.679 Mean C3 AUC (100% cov)"]:::grip
        G1 --> G2
    end

    subgraph CH2["Channel 2 · Physical Stability Sensor (Selective Abstention)"]
        direction TB
        S1["Crash Predictor (MFE → rscore &lt; −20)<br/>AUC 0.69–0.73 across all 3 proteins"]:::gate
        S2["MFE ∈ [−10, −4] Sensor<br/>Beats learned confidence by +0.208 on MS2"]:::gate
        S1 --> S2
    end

    OUT["✅ Calibrated Grasp Call<br/>Execute vs. Physical Abstain"]:::outBox

    RNA --> G1
    REF --> G1
    RNA --> S1
    G2 --> OUT
    S2 --> OUT
```

| Held-Out Protein (Matched Coverage) | Full Coverage (100%) | Learned Confidence Abstention | **Physical MFE Sensor (`[−10, −4]`)** | Random Same-Size Null (`p`) |
|---|---:|---:|---:|---:|
| **MS2** *(70% cov)* | `0.7518` | `0.5649` *(confidently wrong!)* | **`0.7725`** *(+0.208 vs. confidence!)* | `0.7519` (`p = 0.055`) |
| **PP7** *(83% cov)* | `0.6785` | `0.6769` | **`0.7131`** | `0.6785` (`p < 0.001`) |
| **Qβ** *(84% cov)* | `0.5938` | `0.6130` | `0.5853` | `0.5941` (`p = 0.910`) |

> [!TIP]
> **Why this matters beyond this dataset:** Out-of-distribution on held-out MS2, the classifier's *most confident 70% of predictions* collapse to **`0.565`**, while a simple **physical stability sensor** (`MFE`) achieves **`0.773`** at the exact same coverage. Physical sensors catch OOD failure modes that learned confidence misses.

---

## 🚀 4. Cloud GPU Frontier & Wet-Lab Deliverables

### A. Frozen RNA Foundation Model Comparison (AWS `g7e.2xlarge` · 96 GB Blackwell GPU)
We compared our deterministic CPU object-frame model against **`Taykhoom/RNA-FM`** (99.5M parameters) on identical `n = 6,721` unseen-protein C3 splits (`bin/gpu_frontier.py`):

|  | Representation | Environment | `hold Qβ` | `hold MS2` | `hold PP7` | **Mean C3 AUC** |
|:--:|---|---|---:|---:|---:|---:|
|  | Frozen Mean-Pooled `RNA-FM` | AWS GPU | `0.5717` | `0.5687` | `0.5502` | `0.5635` |
|  | Frozen **WT-Relative Role-Delta `RNA-FM`** | AWS GPU | `0.5822` | `0.5868` | `0.6600` | `0.6097` *(+0.046)* |
|  | Hybrid Role-Delta `RNA-FM` + Fold/Pair | AWS GPU | `0.5810` | `0.6911` | `0.6869` | `0.6530` |
| **▶** | **Object-Frame 9-Feat (`REAL` WT-frame)** | **Pure Python CPU (deterministic)** | **`0.5938`** | **`0.7518`** | **`0.6785`** | **`0.6747`** |
| **▶** | **Object-Frame 13-Feat (`+ pair_broken/retained`)** | **Pure Python CPU (deterministic)** | **`0.5922`** | **`0.7573`** | **`0.6883`** | **`0.6793`** |

**▶ marks this work.** Nine to thirteen anatomical features on a laptop CPU outperform a 99.5M-parameter RNA foundation model on a 96 GB Blackwell GPU across identical unseen-protein splits — and applying our WT-relative role-delta frame to `RNA-FM` itself lifts the foundation model by **`+0.046`**.

### B. Immediate Wet-Lab Deliverables
- **12 Non-Repetitive Orthogonal Switch Candidates:** Selected inside the stable MFE band (`−9.5 to −3.8 kcal/mol`, `<55%` pairwise sequence identity, `target rscore > 10`, off-targets `< 0`), ready to load directly in the live simulator and synthesize for cellular logic cassettes.
- **32-Protein / 102,000-Oligo Array Blueprint (`bin/power.py`):** Same synthesis budget as Katz et al.'s 3-protein screen, redesigned for **10× protein breadth**, balanced across anatomical regions inside `MFE ∈ [−10, −4]`, with 5% triplicates.
- **Length-Changing Indels (`n = 18,226`, 0 overlap):** Pure fold-topology features beat sequence edit distance on **3/3 held-out proteins** (`Qβ 0.463→0.540`, `MS2 0.436→0.517`, `PP7 0.516→0.552`).

---

## 🤖 5. Multi-Agent Research & Verification Architecture

Built in 48 hours using a **specialized multi-agent scientific workflow** — where independent agents explore hypotheses, train cloud GPU baselines, run adversarial controls, and enforce a deterministic 119-claim verification gate before anything reaches `main` or the live simulator:

```mermaid
flowchart TB
    classDef orch fill:#1e1b4b,stroke:#818cf8,color:#eef2ff,stroke-width:2px
    classDef agent fill:#0f172a,stroke:#38bdf8,color:#f0f9ff,stroke-width:1.5px
    classDef gpu fill:#3b0764,stroke:#c084fc,color:#faf5ff,stroke-width:1.5px
    classDef critic fill:#7f1d1d,stroke:#f87171,color:#fef2f2,stroke-width:2px
    classDef gate fill:#065f46,stroke:#34d399,color:#ecfdf5,stroke-width:2px
    classDef ship fill:#14532d,stroke:#4ade80,color:#f0fdf4,stroke-width:2px

    H["Human Researchers + Coordinator<br/>Problem framing · Biology priors · Pitch & Wet-lab scope"]:::orch

    subgraph PAR["Specialized Autonomous Agents (Parallel Execution)"]
        direction LR
        A1["🧬 Discovery & Feature Agent<br/>Parses hairpin anatomy (7 regions)<br/>Builds 9-feature WT-frame model<br/>Tests MFE stability sensor"]:::agent
        A2["⚡ Cloud GPU Compute Agent<br/>Provisions AWS 96 GB Blackwell<br/>Runs 6-arm 99.5M RNA-FM benchmark<br/>Logs GPU vs. CPU frontier"]:::gpu
        A3["🔍 Adversarial Critic & Audit Agent<br/>Runs shifted-region & hash controls<br/>Verifies paired bootstrap CIs<br/>Audits active learning (bin/next_batch.py)"]:::critic
        A4["🖥️ Simulator & Export Agent<br/>Exports model.json (1.7e-16 parity)<br/>Builds β-sheet dimer visual engine<br/>Adds lab pre-registration link"]:::agent
    end

    V["✅ Deterministic Verification Gate<br/>bin/unified_benchmark.py (2,000 paired bootstraps)<br/>bin/verify.py (119/119 quoted claims, byte-identical across seeds)"]:::gate

    PUB["🚀 Verified Release<br/>GitHub main · Canonical logs · Live Interactive Lab (Pages + Vercel)"]:::ship

    H --> A1
    H --> A2
    H --> A3
    H --> A4

    A1 -->|"Candidate claims & code"| A3
    A2 -->|"RNA-FM GPU logs"| A3
    A3 -->|"Verified controls & repairs"| A1
    A1 --> V
    A2 --> V
    A3 --> V
    A4 -->|"JS vs Python parity check"| V
    V -->|"119/119 PASS"| PUB
```

---

## 🖥️ 6. The Live Interactive Simulator

One page, served from `docs/` at **[gibouu.github.io/a51-interfacehack](https://gibouu.github.io/a51-interfacehack/)** (mirror: **[docs-sage-three-45.vercel.app](https://docs-sage-three-45.vercel.app)**).

- **Four-scale continuous zoom:** Scroll smoothly from a whole *E. coli* down to a single nucleotide and watch the β-sheet coat-protein dimer lock or release on the RNA handle.
- **Exact exported zero-shot weights (`1.7e-16` parity):** `bin/export_model.py` exports the three leave-one-protein-out models to `docs/lab/model.json`, and `docs/lab/model.js` reproduces Python's 7-region parser and predictions across 450 rows with zero feature mismatches. When you score MS2, the model was fitted exclusively on Qβ + PP7.
- **Novel hairpin generator & lab pre-registration:** Click **Roll a new hairpin** to test brand-new stem-loops on the fly, or click **Measured this one in a lab?** to pre-register a timestamped prediction with the exact model version hash.

| Held out | Fitted on | `n` train | `n` test | Zero-shot AUC |
|---|---|---:|---:|---:|
| Qβ | MS2 + PP7 | 4,707 | 2,014 | `0.5938` |
| MS2 | Qβ + PP7 | 4,796 | 1,925 | `0.7518` |
| PP7 | Qβ + MS2 | 3,939 | 2,782 | `0.6785` |

---

## 🔭 7. Next Steps & Frontier Roadmap

Scaling from bacteriophage switches to programmable RNA nanomedicine, drug-encapsulation aptamers, and generalized molecular robotics:

```mermaid
flowchart LR
    classDef inNode fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef route fill:#312e81,stroke:#818cf8,color:#eef2ff,stroke-width:2px
    classDef lin fill:#1e3a5f,stroke:#38bdf8,color:#e0f2fe,stroke-width:1.5px
    classDef str fill:#064e3b,stroke:#34d399,color:#ecfdf5,stroke-width:1.5px
    classDef thermo fill:#451a03,stroke:#fbbf24,color:#fef3c7,stroke-width:1.5px
    classDef lab fill:#4c1d95,stroke:#c084fc,color:#faf5ff,stroke-width:2px

    P["🦾 Target Protein / Nanocarrier<br/>Sequence / 3D Structure"]:::inNode
    R["🧬 Candidate RNA Payload / Switch<br/>Sequence + Fold + MFE"]:::inNode

    subgraph S1["Stage 1 · Protein-Conditioned Gripper Router"]
        direction TB
        ESM["ESM-2 / Domain Classifier<br/>Routes Linear Readers vs. Hairpin Graspers"]:::route
        LIN["Linear-Motif Branch<br/>RRM / KH / PUF k-mer PWMs"]:::lin
        STR["Object-Frame Grasper Branch<br/>WT-Frame Fold + Pair Retention + Rfam CM"]:::str
        ESM -->|"Linear Reader"| LIN
        ESM -->|"Hairpin Grasper"| STR
    end

    subgraph S2["Stage 2 · Physical Stability Gate"]
        MFE["Input-Only MFE Sensor [−10, −4]<br/>Rejects unstable crashes &amp; OOD confidence traps"]:::thermo
    end

    subgraph S3["Stage 3 · A51 Wet-Lab Design Loop"]
        direction TB
        SW["Orthogonal Switch &amp; Packaging Cassettes<br/>12 Non-Repetitive Switches (&lt;55% id)"]:::lab
        ARR["32-Protein / 102k-Oligo Array<br/>Same Synthesis Cost · 10× Breadth · 5% Triplicates"]:::lab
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

1. **Broaden to new protein families:** Add two operator families outside phage coats (PRR, kink-turn, U1A) to extend zero-shot object-frame transfer across distinct RNA recognition modes (see [`CONTRIBUTING.md`](CONTRIBUTING.md)).
2. **Tree-edit structural alignment for indels:** Pair structural tree-edit alignment with the 9-feature coordinate frame so length-changing insertions and deletions map directly onto anatomical parts.
3. **32-protein wet-lab array & quantitative affinity:** Deploy the 102k-oligo array blueprint across 32 proteins with protein-side variants, replicate orientation metadata, and continuous $K_d$ measurements.

---

## ⚡ 8. Quickstart & Verification

```bash
# 1. Run the matched C3 ladder, shifted-region control, MFE-vs-confidence & indel test (pure Python stdlib)
python3 -I bin/unified_benchmark.py /path/to/interactions.csv

# 2. Reproduce all 119 verified core claims
python3 -I bin/verify.py /path/to/interactions.csv

# 3. Which measurements to buy next for a protein the model has never seen
python3 -I bin/next_batch.py /path/to/interactions.csv

# 4. Re-export the fitted models the live page runs on (must match step 1's AUCs)
python3 -I bin/export_model.py /path/to/interactions.csv

# 5. Run the Katz et al. head-to-head comparison
python3 -I bin/katz_headtohead.py

# 6. Run the AWS GPU RNA-FM comparison (CUDA + transformers + scikit-learn)
python3 bin/gpu_frontier.py /path/to/interactions.csv
```

**Canonical log & declarations:** `results/unified_benchmark.log` is canonical (byte-identical across `PYTHONHASHSEED`; `bin/verify.py` checks all 119 claims). Data: Katz et al. 2021 (*Nat Commun* 12:1576, CC BY 4.0) and RNAcompete (Ray et al. 2013). GPU comparison uses the third-party mirror `Taykhoom/RNA-FM` (MIT-tagged mirror; upstream `ml4bio/RNA-FM` code is MIT while official weights are gated, so the GPU arm is declared as a secondary control).

*MIT License, © 2026 Gibril Bachouchi and Jacob Otter. Live: [gibouu.github.io/a51-interfacehack](https://gibouu.github.io/a51-interfacehack/) · [docs-sage-three-45.vercel.app](https://docs-sage-three-45.vercel.app).*
