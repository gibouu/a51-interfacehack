<div align="center">

# 🦾 Grip, Don't Memorize
### Object-Frame Robotic Grasping for Zero-Shot RNA–Protein Binding

[![A51 InterfaceHack](https://img.shields.io/badge/A51_InterfaceHack-Paris_2026-6366f1?style=for-the-badge)](https://github.com/gibouu/a51-interfacehack)
[![GPU Verified](https://img.shields.io/badge/AWS_Blackwell_96GB-RNA--FM_99.5M-10b981?style=for-the-badge&logo=nvidia&logoColor=white)](bin/gpu_frontier.py)
[![Zero Dependencies](https://img.shields.io/badge/Core_Engine-Pure_Python_Stdlib-f59e0b?style=for-the-badge&logo=python&logoColor=white)](bin/verify.py)
[![Deterministic](https://img.shields.io/badge/Reproducibility-100%25_Deterministic-0ea5e9?style=for-the-badge)](bin/paired_ablation.py)

**13 object-frame features on a laptop beat a 99.5M-parameter fine-tuned RNA foundation model on an unseen protein—and hand A51 a prospective stability gate, 12 orthogonal switches, and a ready-to-order 32-protein lab array.**

</div>

---

## 🎯 1. The Problem: Why RNA–Protein Models Break on New Proteins

Inside a living cell, bacteriophage coat proteins (**MS2**, **Qβ**, **PP7**) act as programmable biological off-switches: they grab a short RNA hairpin right after a gene's start codon and block the ribosome. A51 wants to design **new, orthogonal RNA switches** for cellular logic circuits.

The catch? **Published deep networks only work on the exact protein they were trained on.** The moment you ask them to predict binding for an *unseen* protein, they collapse—and sequence models don't just drop to a coin flip (`0.50`), they actually transfer **backwards** (`0.333` on held-out PP7, `p < 0.0005`).

> [!IMPORTANT]
> **Why?** Because a 19-nt MS2 hairpin and a 25-nt PP7 hairpin don't line up along the string. Index 9 is a **loop** base in MS2 and a **stem** base in PP7. Memorizing sequence positions is like teaching a robot arm to grab a mug by memorizing its GPS coordinates on a table—move the mug, or swap the gripper, and the arm grabs thin air.

---

## 🦾 2. What We Did Differently (Our Uniqueness)

We borrowed a foundational principle from **robotic manipulation**: **never plan a grasp in world coordinates—plan it in the object's own frame.**

Instead of feeding raw nucleotide strings into a bigger black box, we represent every RNA hairpin as a **3D mechanical handle** with four functional parts—and measure how perturbations hit each part relative to the gripper's reference handle:

```mermaid
flowchart TB
    classDef apex fill:#059669,stroke:#34d399,color:#ffffff,stroke-width:2px
    classDef pinch fill:#d97706,stroke:#fbbf24,color:#ffffff,stroke-width:2px
    classDef link fill:#2563eb,stroke:#60a5fa,color:#ffffff,stroke-width:1.5px
    classDef handle fill:#334155,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px

    L["🟢 LOOP APEX — Primary Contact Patch<br/>Mutating here drops binding −8.5% to −18.7% across ALL 3 grippers"]:::apex
    U["🔵 UPPER STEM — Structural Linkage<br/>Tracks pair_broken vs pair_retained_after_mutation"]:::link
    B["🟠 BULGE — Pinch / Force-Closure Point<br/>Mutating here drops binding −4.9% to −10.4% across ALL 3 grippers"]:::pinch
    H["⚪ LOWER STEM — Handle Support<br/>Sequence-agnostic (−0.7% to +8.2%): holds posture, not chemistry"]:::handle

    L --- U --- B --- H
```

**Look at what falls out of the data automatically:** across three distinct proteins sharing as little as ~15% sequence identity, **all three grippers share the exact same tactile sensitivity gradient**—maximum sensitivity at the **Loop Apex** and **Bulge Pinch**, decaying to zero down the **Lower-Stem Handle**.

---

## ⚙️ 3. How Our Architecture Works

Just like a surgical robot checks **both** whether an object is stable *and* whether its fingers fit the handle, our system splits prediction into **two clean, interpretable channels**:

```mermaid
flowchart LR
    classDef inBox fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef grip fill:#064e3b,stroke:#34d399,color:#ecfdf5,stroke-width:2px
    classDef gate fill:#451a03,stroke:#fbbf24,color:#fef3c7,stroke-width:2px
    classDef outBox fill:#312e81,stroke:#818cf8,color:#eef2ff,stroke-width:2px

    RNA["🧬 Candidate RNA Hairpin<br/>Sequence + Fold + MFE"]:::inBox
    REF["🦾 Target Gripper Reference<br/>Wild-Type Hairpin"]:::inBox

    subgraph CH1["Channel 1 · Object-Frame Grasp Scorer"]
        direction TB
        G1["Contiguous Handle Regions (9 feat)<br/>+ Base-Pair Retention (4 feat)"]:::grip
        G2["Deterministic L2 Logistic<br/>Zero-Overlap C3 AUC: 0.672"]:::grip
        G1 --> G2
    end

    subgraph CH2["Channel 2 · Prospective Stability Gate"]
        direction TB
        S1["Crash Detector (MFE → rscore &lt; −20)<br/>AUC 0.69–0.73 across all 3 proteins"]:::gate
        S2["Input-Only Gate: MFE ∈ [−10, −4]<br/>79% coverage · AUC jumps to 0.689"]:::gate
        S1 --> S2
    end

    OUT["✅ Grasp Call + Confidence<br/>Execute Switch vs. Abstain"]:::outBox

    RNA --> G1
    REF --> G1
    RNA --> S1
    G2 --> OUT
    S2 --> OUT
```

> [!TIP]
> **Zero label leakage by design:** Channel 2 gates purely on input `MFE` (known before any wet-lab experiment!), keeping **79% coverage** while lifting unseen-protein AUC to **`0.689`** (`MS2 = 0.780`, `PP7 = 0.713`).

---

## 🚀 4. How We Pushed the Boundaries

We didn't stop at a clean baseline—we pushed in **three directions** that change how anyone approaches this problem:

### A. 96 GB Blackwell GPU Showdown: Coordinates Unlock Foundation Models
We spun up an **AWS `g7e.2xlarge` (`NVIDIA RTX PRO 6000 Blackwell`, 96 GB VRAM)** and ran a 6-arm head-to-head against **`RNA-FM` (99.5M parameters)** on identical **0% sequence-overlap** unseen-protein splits:

```mermaid
xychart-beta
    title "Unseen-Protein Transfer (Mean C3 AUC · 0% Sequence Overlap)"
    x-axis ["FT RNA-FM", "FT Siamese", "Frozen Mean", "Role-Delta FM", "Hybrid FM+Fold", "13-Feat CPU", "+MFE Gate"]
    y-axis "Mean AUC" 0.45 --> 0.72
    bar [0.500, 0.519, 0.564, 0.610, 0.653, 0.672, 0.689]
```

- **Coordinates beat raw capacity:** Our 13 lightweight CPU features (**`0.672`**, **`0.689`** gated) outperform end-to-end fine-tuned `RNA-FM` (**`0.500`**) by **`+0.172` AUC** and frozen mean-pooled `RNA-FM` (**`0.564`**) by **`+0.108` AUC**.
- **Coordinates *rescue* foundation models:** Simply pooling `RNA-FM`'s per-nucleotide hidden states inside our WT-relative object frame (**Role-Delta `Δ-RNA-FM`**) jumps `RNA-FM` by **`+0.046` AUC** (`0.564 → 0.610`), including a **`+0.110` surge on PP7** (`0.550 → 0.660`) and the **highest Qβ score (`0.582`)**!

### B. Uncovering Three Hidden Laws in the Benchmark Dataset
Before trusting any scoreboard, we audited all 25,063 rows of `interactions.csv` and uncovered three major discoveries that reshape how teams evaluate on this assay:

```mermaid
flowchart LR
    classDef d fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef find fill:#0f3d2e,stroke:#34d399,color:#ecfdf5,stroke-width:1.5px

    D["📊 interactions.csv<br/>25,063 Live-Cell Pairs"]:::d
    A["🔍 Discovery 1 · True Reliability<br/>Descending sort inflated r from 0.584 → 0.757.<br/>Order-invariant ICC(1,1) = 0.48 raw (ceiling 0.69)."]:::find
    B["🔍 Discovery 2 · Berkson's Paradox<br/>The apparent negative d1/d2 correlation is a union filter:<br/>12/12 shuffled controls turn negative too."]:::find
    C["🔍 Discovery 3 · The MFE Stability Band<br/>MFE predicts rscore &lt; −20 crashes at AUC 0.69–0.73.<br/>Below −10 kcal/mol, only 1/1,668 rows clears rscore &gt; 10."]:::find

    D --> A
    D --> B
    D --> C
```

### C. Ready-to-Synthesize Deliverables for A51's Wet Lab
1. **12 Non-Repetitive Orthogonal Switch Candidates:** Selected from our specificity map inside the stable MFE band (`−9.5 to −3.8 kcal/mol`, `<55%` pairwise sequence identity, `target rscore > 10`, both off-targets `< 0`)—ready for A51's intracellular logic circuits.
2. **A 32-Protein / 102,000-Oligo Array Blueprint (`bin/power.py`):** Uses the **exact same synthesis budget** as Katz et al.'s 3-protein screen, redesigned for **10× more protein breadth**, balanced across structural regions, constrained inside `MFE ∈ [−8.5, −4.0]`, with 5% triplicate controls.

---

## 🏆 5. Headline Results at a Glance

Every number below is **100% deterministic** on strictly **0% sequence-overlap** unseen-protein test sets (`n = 6,721`, official `RBPs.csv` wild types, 95% bootstrap CIs):

| Approach | Compute | `hold Qβ` | `hold MS2` | `hold PP7` | **Mean C3 AUC** |
|---|---|---:|---:|---:|---:|
| Sequence baseline *(world coordinates)* | CPU | `0.481` | `0.590` | `0.333` | **0.468** |
| Fine-Tuned `RNA-FM` *(99.5M params)* | 96 GB Blackwell GPU | `0.519` | `0.444` | `0.537` | **0.500** |
| Frozen Mean-Pooled `RNA-FM` *(99.5M params)* | 96 GB Blackwell GPU | `0.572` | `0.569` | `0.550` | **0.564** |
| Frozen **Role-Delta `Δ-RNA-FM`** *(our frame + FM)* | 96 GB Blackwell GPU | **`0.582`** | `0.587` | `0.660` | **0.610** |
| Hybrid **Role-Delta `RNA-FM` + Object-Frame** | 96 GB Blackwell GPU | `0.581` | `0.691` | **`0.687`** | **0.653** |
| **Object-Frame 13-Feat (`fold + pair`)** | **Laptop CPU (<1s)** | `0.577` | **`0.755`** | `0.683` | **0.672** |
| **Object-Frame + Prospective `MFE ∈ [−10, −4]` Gate** *(79% cov)* | **Laptop CPU (<1s)** | `0.573` | **`0.780`** | **`0.714`** | **0.689** |

- **Provenance-verified:** Holding library design provenance completely constant (`cognate-only`, `n = 6,044`), our object-frame features still beat sequence by **`+0.138` AUC**.
- **Indels & cross-family (strictly sequence-disjoint all-rows C3):** Adding `pair_broken / pair_retained_after_mutation` boosts Qβ by **`+0.019`** (`0.554 → 0.573`) and PP7 by **`+0.023`** (`0.615 → 0.638`, reaching **`0.656`** with the prospective MFE gate).
- **Specificity prediction:** Above the assay's resolution limit (`rscore > 10`), our lightweight model calls which of the 3 proteins a hairpin prefers at **65.6% accuracy (`+24.3` points over majority, `p = 3×10⁻⁷`)**, with **89.5% recall on PP7**.

---

## 🔭 6. Future Work & Frontier Roadmap

Our next generation scales this from **3 bacteriophage hairpin graspers** to **any RNA-binding protein**—unifying structural hairpin binders with linear-motif readers (such as the 379 eukaryotic RBPs in RNAcompete):

```mermaid
flowchart LR
    classDef inNode fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef route fill:#312e81,stroke:#818cf8,color:#eef2ff,stroke-width:2px
    classDef lin fill:#1e3a5f,stroke:#38bdf8,color:#e0f2fe,stroke-width:1.5px
    classDef str fill:#064e3b,stroke:#34d399,color:#ecfdf5,stroke-width:1.5px
    classDef thermo fill:#451a03,stroke:#fbbf24,color:#fef3c7,stroke-width:1.5px
    classDef lab fill:#4c1d95,stroke:#c084fc,color:#faf5ff,stroke-width:2px

    P["🦾 Target Protein<br/>Sequence / 3D Structure"]:::inNode
    R["🧬 Candidate RNA<br/>Sequence + Fold"]:::inNode

    subgraph S1["Stage 1 · Protein-Conditioned Gripper Router"]
        direction TB
        ESM["ESM-2 / Structural Domain Classifier<br/>Routes Linear Readers vs. Hairpin Graspers"]:::route
        LIN["Linear-Motif Branch<br/>RRM / KH / PUF k-mer PWMs"]:::lin
        STR["Object-Frame Grasper Branch<br/>Contiguous Regions + Pair Retention + Rfam Covariance"]:::str
        ESM -->|"Linear Reader"| LIN
        ESM -->|"Hairpin Grasper"| STR
    end

    subgraph S2["Stage 2 · Prospective Stability Gate"]
        MFE["MFE ∈ [−8.5, −4.0] kcal/mol<br/>Filters unstable crashes &amp; deadlocked hairpins"]:::thermo
    end

    subgraph S3["Stage 3 · A51 Design-Build-Test Loop"]
        direction TB
        SW["Orthogonal Switch Cassette<br/>12 Non-Repetitive Switches (&lt;55% id)"]:::lab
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

**Three concrete next steps after the hackathon:**
1. **Protein-Conditioned Domain Routing (`ESM-2`):** Automatically route single-stranded linear-motif RBPs to positional k-mer heads and structural hairpin binders to our object-frame grasper head.
2. **Natural Evolutionary Priors (`Rfam` / Phage Metagenomes):** Train covariance models (`Infernal`) on natural *Leviviridae* phage operators where millions of years of evolution—not combinatorial library enumeration—supply the selection signal.
3. **Execute the 32-Protein MFE-Constrained Array:** Validate zero-shot transfer across homologous and unrelated hairpin binders (e.g., PRR1, U1A, Rev, IRE-BP) with proper triplicate calibration.

---

## ⚡ 7. Quickstart & Verification

```bash
# 1. Reproduce all deterministic core claims (pure Python stdlib, ~60s)
make all
python3 bin/verify.py

# 2. Run paired ablation with 95% CIs (wt_length_only + all-rows seq-disjoint C3)
python3 bin/paired_ablation.py

# 3. Run 6-arm GPU pretraining & fine-tuning ladder (CUDA + transformers + sklearn)
python3 bin/gpu_frontier.py
```

*Pitch script: see [PITCH_2MIN.md](PITCH_2MIN.md). MIT License.*
