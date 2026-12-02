# Grip, Don't Memorize

### Object-frame coordinates for zero-shot RNA–protein binding

**Team Low Cortisol** · A51 InterfaceHack, Agoranov, Paris · 1–2 December 2026

---

> # [Open the interactive page &rarr;](https://gibouu.github.io/a51-interfacehack/)
>
> ### gibouu.github.io/a51-interfacehack
>
> Everything in this README is also something you can drive. Mutate a hairpin base by
> base and watch the **real fitted model** — these exact weights, running in your browser,
> no server — decide whether the arm can close on it. Zoom from a whole bacterium down to
> a single nucleotide and back. Roll a hairpin nobody has ever measured, and watch the
> model tell you it refuses to score it.
>
> Nothing to install, nothing to sign into, no server to wake up. One page, one scroll,
> works on a phone.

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

Two findings fell out that are about the assay rather than our model. First, a rule written
about the *identity* of a loop base agrees between MS2 and Qβ at **r = −0.98** — it inverts —
while the same rule written about the *count* of loop mutations agrees at **r = +0.97**.
Second, the reliability figure of r ≈ 0.76 commonly quoted for this screen is reproduced exactly
(0.7572) by correlating the first two replicates **as they appear in the file**. Randomise which
of the two occupies which column — same pairs, same values — and it falls to **0.590**; a random
pair with random orientation gives 0.543. It is not a best-pair effect: the genuinely closest
pair gives 0.748, and in only one large group is the first-two pair the closest one. ICC(1,1),
orientation-invariant by construction, is **0.48** raw and 0.68 clipped. If that is right, the
headroom above published performance is smaller than it appears.

## What we did not establish

- **Indels.** The result covers same-length point mutants: 6,721 rows, 27% of usable rows.
  On the 18,226 length-changing variants, fold topology reaches only 0.52–0.55.
- **A protein you know nothing about.** The model has no protein input. It needs the target's
  wild-type operator. "Unseen protein" means never trained on, not unknown.
- **NPBIP**, the baseline a reviewer would most likely cite, did not run here. The reasons are
  documented in [`results/npbip_attempt.md`](results/npbip_attempt.md) rather than omitted.
- **RNA-binding proteins in general.** On RNAcompete's 420 held-out proteins the anatomical
  features score 0.560 against 0.615 for positional ones. That probe pool was designed not to
  fold, so there is little anatomy to read, but we lose there and report it.
- **Cross-assay transfer.** We could not clear it, and we think the bar is mis-stated: the
  *same* screen, one base apart, agrees with itself at Pearson 0.158 / 0.001 / 0.175 — about
  the r = 0.17 quoted between this screen and an in-vitro one.
- **Qβ** is weak at 0.594. Our best guess, untested: the signal is concentrated in the loop,
  and Qβ has the smallest one — 3 bases, 15% of the molecule, against 21% and 24%.

## The data that would raise this number

The frame is cheap. What it lacks is breadth, and each gap below is a specific, orderable
experiment rather than a wish. They are ordered by what we think the gain per sample is.

- **A fourth and fifth operator family.** Everything here rests on three proteins from one
  structural class — a hairpin-binding phage coat protein recognising a bulged stem-loop. Two
  more wild types with published operators and a mutational series around each (PRR, L7Ae/kink-turn,
  U1A) would turn "train on two, predict the third" from a three-point result into a real
  leave-one-out curve, and would tell us whether the frame generalises across recognition modes
  or only inside this one. **This is the single highest-value addition.**
- **Length-changing variants, with a structural alignment to score them against.** Indels are 73%
  of the usable rows. The nine-feature model cannot touch them at all — it indexes a variant
  position by position against its wild type, and an insertion destroys that correspondence, so it
  declines. What *does* run on them is a separate, length-independent set of fold-topology features
  (`feat_indel_topology` in `bin/unified_benchmark.py`), comparing loop and stem sizes rather than
  positions, and it reaches only **0.517–0.552**. So coarse fold descriptors are not enough. The
  untried thing is a real alignment over the structure — tree edit distance between the variant's
  fold and the wild type's, giving a base-to-part mapping even when the lengths differ. That needs
  the folds, not new wet-lab work, and it is the cheapest real win on this list.
- **Replicates with their orientation recorded.** Discovery 1 in this repo shows that the r ≈ 0.76
  figure usually quoted as this assay's noise ceiling is partly an artefact of how replicate pairs
  are ordered in the file; randomising the pairing drops it to 0.590. Publishing replicate identity
  (which flask, which day, which direction) with each row would let anyone compute the real ceiling,
  and the figure is currently being quoted without the one piece of information that decides what it
  means. The 0.757 does reproduce from the file exactly as shipped; what nobody can check is whether
  the pairing that produces it is the right one.
- **Protein-side variation.** The model has no protein input at all: it reads the RNA against a
  wild-type operator and nothing about the coat protein. A mutational series on the *protein* — even
  a dozen single substitutions in the RNA-binding face, screened against the same RNA library —
  would let a model carry information across targets instead of needing each target's wild type
  handed to it. This is the gap between "unseen protein" and "unknown protein", and it is the one
  that matters for an actual design tool.
- **Concentration or affinity, not a binder call.** The label here is a binarised reporter score.
  A Kd, or even three concentrations, would turn a ranking problem into a regression one and make
  the operating points in `docs/lab/model.json` unnecessary — the page would report a strength
  rather than a threshold crossing.
- **An in-vitro arm of the same library.** The cross-assay result above is ambiguous because the
  in-cell screen does not agree with *itself* much above the cross-assay bar. The same RNA library
  measured both ways, same constructs, would settle whether cross-assay transfer is hard or whether
  the bar is mis-stated. We think it is the latter and we would like to be checked.

Rows alone will not help much: Katz's own learning curve flattens, and 30× more training data is
worth **+0.072** to them, while moving from absolute sequence coordinates to object-frame ones is
worth **+0.154** to us — of which **+0.055** is attributable to the fold boundaries alone, once the
wild-type reference is held fixed in both arms. Either way the constraint is **variety of
recognition modes**, not sample count.

## The improvement loop, and what it can and cannot learn

The obvious version of "it improves as people use it" would make this model
worse, so it is worth saying plainly what the loop is.

**Usage produces no labels.** Someone mutating a hairpin on the page and reading
the prediction has produced a question, not an answer. Training on the model's
own output is the one change guaranteed to degrade it: it would converge on its
existing biases while the measured AUC went *up*, because the test set would be
made of its own opinions. There is no write path from the page into training
data and there will not be one. Nothing a visitor does moves a weight.

**What usage does produce** is a distribution over questions, which is worth
having:

- **Where it refuses.** Every abstention is a scope boundary hit by a real
  person. Today there are two: a length change (73% of the screen) and a
  mutation in a region that never varied in training. A histogram of refusals is
  a prioritised build list written by users instead of by us.
- **A pre-registered prediction.** The page's *Measured this one in a lab?* link
  files a report carrying the hairpin, the prediction, and the `version` hash of
  the exact fit that made it, timestamped **before** any result exists. Over time
  that accumulates genuine out-of-sample predictions, which is a stronger claim
  than any retrospective split we could construct for ourselves.

**Labels come from measurements**, and the scarce resource is assay slots, not
clicks. So the question worth answering is: given a budget of N hairpins a lab
can afford to measure on a new target, which N? [`bin/next_batch.py`](bin/next_batch.py)
answers it as a controlled experiment on data already in hand — train on two
proteins, buy N rows of the third under competing buying rules, refit, and score
only on rows that were never bought, so no rule can score itself.

Mean over the three held-out proteins, from [`results/next_batch.txt`](results/next_batch.txt):

| Measurements bought | random | uncertainty | framegap |
|---|---:|---:|---:|
| 0 | 0.6747 | 0.6747 | 0.6747 |
| 24 | 0.6748 | 0.6617 | 0.6731 |
| 48 | 0.6755 | 0.6519 | 0.6721 |
| 96 | 0.6759 | 0.6599 | 0.6740 |
| 192 | 0.6751 | 0.6550 | 0.6683 |
| 384 | 0.6765 | 0.6092 | 0.6683 |

**The clever rule loses.** `framegap` buys the rows where the object-frame and
absolute-position models disagree most, each measurement a vote between the two
frames. It is *worse* than spending the same money at random, at every budget.
Textbook uncertainty sampling is worse still, and collapses to 0.609 at 384. We
built this expecting the opposite and are reporting what happened.

**And random barely helps either.** 384 extra measurements of the held-out
protein move the mean from 0.6747 to 0.6765. That is the finding worth keeping,
because it agrees with everything else here: Katz's own learning curve flattens,
30× their training data is worth +0.072 to them, and a few hundred rows of a
protein you already have is worth roughly nothing to us under any selection
rule. **More of the same data is not the improvement path.**

Our best guess as to why — and it is a guess, not a result — is capacity. Nine
features generalise to an unseen protein *because* they are few, and being few
is also why they have nowhere to put target-specific information. If that is
right, the 100-feature absolute model should absorb bought rows that the
object-frame model cannot. The control is implemented and opt-in, because it
costs about 100× per fit in pure Python:

```bash
python3 -I bin/next_batch.py /path/to/interactions.csv --capacity
```

We have not run it to completion and the README will say so until we have.

So the loop only moves if a contribution brings a **new recognition mode** — a
protein family outside the phage-coat class — which is why
[`CONTRIBUTING.md`](CONTRIBUTING.md) asks for that first and in that order.

And the loop has to be able to kill the claim rather than inflate it.
Contributed data is a **test set before it is a training set**: the current model
is scored on it and that number is published whatever it says, before the data
joins training. If the object-frame idea is real, mean leave-one-protein-out AUC
holds roughly flat as families arrive. If it is an artefact of phage coat
proteins, it falls toward 0.5 on family four. That is the experiment, and we
would rather lose it on someone else's data than never run it.


## Reproducing

```bash
python3 -I bin/unified_benchmark.py  /path/to/interactions.csv   # the ladder, CIs, gate, indels
python3 -I bin/verify.py             /path/to/interactions.csv   # recompute 119 quoted claims
python3 -I bin/katz_headtohead.py                                # the named baseline, head to head
```

**`results/unified_benchmark.log` is canonical.** It is one matched pipeline and every figure above
comes from it. `results/benchmark_exact.txt` is an earlier, wider survey kept for the record: it
uses a different feature implementation and reports a cross-protein mean of 0.649 where the matched
pipeline reports 0.675. Where the two disagree, the matched one is the claim.

A rerun under a different `PYTHONHASHSEED` is byte-identical. `bin/verify.py` recomputes every
number quoted above from the raw data and fails on drift; the noise-ceiling claims are `CEIL-1`
through `CEIL-11` and `ICC-1`.

### Outside data and weights, declared

Katz et al. 2021 (Nat Commun 12:1576), CC BY 4.0, is the source of the screen, of the published
baseline figures, and of the second-spacer condition used for the cross-assay test. RNAcompete
(Ray et al. 2013; Sasse et al. 2026) is openly downloadable. For the foundation-model comparison
in §4 we loaded RNA-FM weights from the third-party mirror `Taykhoom/RNA-FM`, which carries an
MIT tag applied by the mirror's maintainer; the upstream `ml4bio/RNA-FM` **code** is MIT, but its
official weights repository is not publicly readable, so we cannot verify the weight licence
upstream. We are declaring that rather than resting a claim on it: the RNA-FM comparison is a
secondary result and the headline does not depend on it.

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

## 🚀 4. Pushing the Boundaries: AWS GPU Comparison & Benchmark Discoveries

### A. Frozen RNA Foundation Model Comparison (AWS `g7e.2xlarge` · 96 GB Blackwell GPU)
We compared our deterministic CPU object-frame model against **`Taykhoom/RNA-FM`** on identical `n = 6,721` unseen-protein C3 splits (`bin/gpu_frontier.py`):

|  | Representation | Environment | `hold Qβ` | `hold MS2` | `hold PP7` | **Mean C3 AUC** |
|:--:|---|---|---:|---:|---:|---:|
|  | Frozen Mean-Pooled `RNA-FM` | AWS GPU (non-deterministic) | `0.5717` | `0.5687` | `0.5502` | 0.5635 |
|  | Frozen **WT-Relative Role-Delta `RNA-FM`** | AWS GPU (non-deterministic) | `0.5822` | `0.5868` | `0.6600` | 0.6097 *(+0.046)* |
|  | Hybrid Role-Delta `RNA-FM` + Fold/Pair | AWS GPU (non-deterministic) | `0.5810` | `0.6911` | `0.6869` | 0.6530 |
| **▶** | **Object-Frame 9-Feat (`REAL` WT-frame)** | **Pure Python CPU (deterministic)** | **`0.5938`** | **`0.7518`** | **`0.6785`** | **`0.6747`** |
| **▶** | **Object-Frame 13-Feat (`+ pair_broken/retained`)** | **Pure Python CPU (deterministic)** | **`0.5922`** | **`0.7573`** | **`0.6883`** | **`0.6793`** |

**▶ marks this work.** Both of our rows are a nine- or thirteen-feature logistic regression on a laptop CPU. Everything above them is a 99.5M-parameter RNA language model on a 96 GB GPU, on identical splits.

*(Note: we also ran untuned 5-epoch end-to-end fine-tuning of `RNA-FM` on 2 proteins without warmup/validation, which collapsed to `0.500–0.519`—confirming that naive high-capacity fine-tuning overfits to 2 training proteins; the frozen arms above are the clean foundation-model comparison.)*

### B. Three Benchmark Discoveries That Help Every Team Using This Assay

```mermaid
flowchart LR
    classDef d fill:#1e293b,stroke:#94a3b8,color:#f8fafc,stroke-width:1.5px
    classDef find fill:#0f3d2e,stroke:#34d399,color:#ecfdf5,stroke-width:1.5px

    D["📊 interactions.csv<br/>25,063 Live-Cell Pairs"]:::d
    A["🔍 Discovery 1 · True Reliability<br/>0.757 is the first two replicates as filed.<br/>Randomise the orientation → 0.590. Random pair → 0.543.<br/>ICC(1,1) = 0.48 raw, 0.68 clipped."]:::find
    B["🔍 Discovery 2 · Berkson's Paradox<br/>Filtering on 'binds in either d1/d2 context'<br/>creates negative r in 12/12 shuffled controls."]:::find
    C["🔍 Discovery 3 · Extreme-Negative MFE Regime<br/>MFE predicts rscore &lt; −20 crashes at AUC 0.69–0.73.<br/>Below −10 kcal/mol, only 1/1,668 rows clears rscore &gt; 10."]:::find

    D --> A
    D --> B
    D --> C
```

### C. Immediate Wet-Lab Deliverables for A51
- **What would falsify the cassette:** synthesise the twelve in this assay. We predict at least 9 of 12
  reach `rscore > 10` on their target and none exceeds `3.5` on either other protein. Fewer than 6 on
  target, or more than 2 cross-reacting, falsifies the **design procedure**. It would not falsify the
  coordinate frame, which rests on the held-out-protein result independently of these twelve.
- **12 Non-Repetitive Orthogonal Switch Candidates:** Selected inside the stable MFE band (`−9.5 to −3.8 kcal/mol`, `<55%` pairwise sequence identity, `target rscore > 10`, off-targets `< 0`) for cellular logic cassettes.
- **32-Protein / 102,000-Oligo Array Blueprint (`bin/power.py`):** Same synthesis budget as Katz's 3-protein screen, redesigned for **10× protein breadth**, balanced structural regions, constrained inside `MFE ∈ [−10, −4]`, with 5% triplicates.
- **Provenance & Scope Transparency:** Holding library provenance constant (`cognate-only`, `n = 6,044`), fold coordinates beat sequence by **`+0.138`**. The `0.6793` headline applies to same-length point mutants (`n = 6,721`, 27% of the screen); on length-changing indels (`n = 18,226`, strictly disjoint by `aptamer_rna`, 0 overlap), our pure fold-topology model beats edit distance on **3/3 proteins** (`Qβ 0.463→0.540`, `MS2 0.436→0.517`, `PP7 0.516→0.552`).

---

## 🔭 5. Future Work & Frontier Roadmap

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

**Three high-impact next frontiers:**
1. **Structural Alignment for Indels:** Replace fixed-length indexing with true RNA secondary-structure alignment (e.g., `LocARNA` / tree-edit distance) to lift length-changing variants (`n = 18,226`) from `0.537` toward the `0.68` point-mutant regime.
2. **Protein-Conditioned Domain Routing (`ESM-2` + `Rfam`):** Route linear-motif RBPs (like the majority of the 379 RNAcompete proteins) to k-mer heads and structural hairpin binders to object-frame grasper heads trained on natural *Leviviridae* evolutionary covariance.
3. **Execute the 32-Protein MFE-Constrained Array:** Test zero-shot transfer across homologous and unrelated hairpin binders (PRR1, U1A, Rev, IRE-BP) to power closed-loop RNA switch and nanocarrier design.

---

## 🖥️ 6. The Live Page

One page, served from `docs/` on GitHub Pages:
**[gibouu.github.io/a51-interfacehack](https://gibouu.github.io/a51-interfacehack/)**.

It opens on a **continuous zoom from a whole *E. coli* down to a single nucleotide** — four scales, no cut — then walks the argument, the controls, the baseline comparison and the limits, with the simulator in the middle of it.

### The browser runs the real model, not a mock-up

`bin/export_model.py` refits the three leave-one-protein-out models exactly as `bin/unified_benchmark.py` §1 does and writes their weights to `docs/lab/model.json`. It reproduces the logged AUCs to four decimals:

| held out | fitted on | n train | n test | AUC |
|---|---|---:|---:|---:|
| Qβ | MS2 + PP7 | 4,707 | 2,014 | `0.5938` |
| MS2 | Qβ + PP7 | 4,796 | 1,925 | `0.7518` |
| PP7 | Qβ + MS2 | 3,939 | 2,782 | `0.6785` |

`docs/lab/model.js` is a line-for-line port of the seven-region anatomy parser, the nine features and the prediction, cross-checked against 450 rows of Python output: **zero feature mismatches, zero probability mismatches, largest difference `1.7e-16`.** So when the page scores MS2, the number comes from a model fitted on Qβ and PP7 alone, and the panel says so.

Turning that probability into a yes or a no needs an operating point, and the page does not get to
pick one by looking at the answer. `bin/export_model.py` chooses it by Youden's J **on the training
proteins only** — 0.21 for the MS2 model, 0.19 for PP7, 0.17 for Qβ — and records what each achieves
on the protein it never saw (MS2 recall 0.78 at specificity 0.65; PP7 0.55 / 0.73; Qβ 0.50 / 0.66).

Driven over 24 real rows with known outcomes — the four strongest and four weakest binders of each
protein — the page agrees with the measurement on **20 and disagrees on 4**. Those are the easy end
of the screen by construction, so treat that as a wiring check and not an accuracy figure. The
accuracy figure is this: applying the same thresholds to **all 6,721** held-out rows, the model is
wrong on **2,248 of them — 33.4%, about one row in three.**

| Held out | Rows | Threshold | Wrong | Recall | Specificity | Binders in the set |
|---|---:|---:|---:|---:|---:|---:|
| MS2 | 1,925 | 0.21 | 33.7% | 0.78 | 0.65 | 10.8% |
| PP7 | 2,782 | 0.19 | 30.1% | 0.55 | 0.73 | 18.7% |
| Qβ | 2,014 | 0.17 | 37.8% | 0.50 | 0.66 | 20.8% |

That is what a mean AUC of 0.675 feels like from the inside, and the page says so next to the
simulator. **If you test it against a row whose answer you already know, expect it to be wrong
about one time in three.** AUC is a statement about ranking a whole screen, which is why we report
it and why a single row proves nothing in either direction.

### Roll a hairpin nobody has ever measured

The method needs the *handle*, not the protein — it has never seen an amino acid. **Roll a new hairpin** generates a stem-loop that exists in no dataset, and the model either scores it at once or says why it will not. The panel states that it was never measured and that there is no accuracy to quote for it.

One honest detail the export surfaced: the `flank` region never varies across the three real operators, so its training standard deviation is `1e-9`. A rolled hairpin can put a mutation there, and standardising it divides by `1e-9` — a feature value of order 10⁹ going into the model. In these three fits the L2 penalty has driven that coefficient to exactly zero, so the product is zero and the prediction happens to survive; but a model that answers only because one weight came out at zero is not answering, and nothing guarantees that zero on a refit. The export therefore **declines explicitly**, and names the region it was never fitted on, rather than relying on an accident of the fit.

---

## ⚡ 7. Quickstart & Verification

```bash
# 1. Run the matched C3 ladder, shifted-region control, MFE-vs-confidence & indel test (pure Python stdlib)
python3 -I bin/unified_benchmark.py /path/to/interactions.csv

# 2. Reproduce all 119 verified core claims
python3 -I bin/verify.py /path/to/interactions.csv

# 3. Which measurements to buy next for a protein the model has never seen
python3 -I bin/next_batch.py /path/to/interactions.csv

# 4. Re-export the fitted models the live page runs on (must match step 1's AUCs)
python3 -I bin/export_model.py /path/to/interactions.csv

# 5. Run the AWS GPU RNA-FM comparison (CUDA + transformers + scikit-learn)
python3 bin/gpu_frontier.py /path/to/interactions.csv
```

*MIT License, © 2026 Gibril Bachouchi and Jacob Otter. Live: [gibouu.github.io/a51-interfacehack](https://gibouu.github.io/a51-interfacehack/).*
