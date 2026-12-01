# 2-Minute Video & Live Pitch Script — A51 InterfaceHack

**Target length:** 115–120 seconds (~290 words at calm, clear pace).  
**Core hook:** *Robotic Grasping (Object Coordinates vs. World Coordinates) + Double Benchmark Audit + 96GB Blackwell GPU Proof + A51 Wet-Lab Blueprint.*

---

### Beat 1 · 0:00–0:25 — The Robotic Arm Hook (Visual: `figure_grip.svg` + Tactile Profile)
> "Strip away the biology and RNA–protein binding is a **robotic grasping problem**. MS2, Qβ, and PP7 are three differently shaped grippers; ten thousand RNA hairpins are small handles—a loop apex, a bulge pinch, and a stem handle.
>
> Robotics settled this decades ago: a grasp planner that memorizes **world coordinates** fails on a new gripper. On an unseen protein, sequence features don't just fail—they transfer **backwards**, scoring **0.333 on PP7** (`p < 0.0005`). Switching to **object-frame coordinates**—contiguous handle regions and base-pair retention—recovers the exact same tactile sensitivity gradient across all three grippers and jumps unseen-protein transfer to **0.672 AUC**."

---

### Beat 2 · 0:25–0:55 — The AWS GPU Reality Check (Visual: Mermaid `xychart-beta` GPU Ladder)
> "We tested the obvious objection on an AWS **96-gigabyte Blackwell GPU**: doesn't a 99.5-million-parameter RNA foundation model (`RNA-FM`) just win?
>
> **No.** End-to-end fine-tuning `RNA-FM` on two proteins *destroys* transfer—dropping to **0.500**, with held-out MS2 below chance at **0.444**, because high capacity memorizes the two training grippers. Frozen mean-pooled `RNA-FM` scores **0.564**. When we give frozen `RNA-FM` our WT-relative object-frame coordinates, it jumps **+0.046 to 0.610**—and 13 lightweight features on a laptop still lead at **0.672**, or **0.689** with an input-only stability gate."

---

### Beat 3 · 0:55–1:30 — The Double Audit & Honest Limits (Visual: Double Audit Flowchart)
> "Before trusting any number, we audited the dataset and tried to break our own idea:
> 1. **Two statistical illusions in the brief:** the `0.87` ceiling is a sort-order artifact (`0.757 → 0.584`; raw ICC is `0.48`), and the 'negative correlation' between spacer contexts `d1` and `d2` is **Berkson's paradox**—reproduced in 12 of 12 shuffled controls.
> 2. **An MFE crash regime:** `MFE` predicts extreme negative scores (`< -20`) at **0.69–0.73 AUC**, and hairpins below `-10 kcal/mol` have only **1 strong binder in 1,668**.
> 3. **Honest boundaries:** our shifted-region control narrowed the claim to *contiguous positional grouping*, and scaling to 379 RNAcompete proteins failed (`-0.044`), because 81% of RBPs are linear-motif readers, not hairpin graspers."

---

### Beat 4 · 1:30–2:00 — What A51 Can Use Monday (Visual: Frontier Product Roadmap Diagram)
> "We leave A51 with three concrete deliverables:
> 1. **A 119-claim zero-dependency verification harness** (`bin/verify.py`) where every figure recomputes from raw data.
> 2. **A prospective stability gate (`MFE ∈ [-10, -4]`) + 12 non-repetitive orthogonal switch candidates** (`<55%` identity, `target > 10`, `off-targets < 0`).
> 3. **A power-analyzed 32-protein, 102,000-oligo array blueprint**—the exact same synthesis budget as Katz's 3-protein screen, constrained inside the stable MFE band with 5% triplicates—ready to feed a unified ESM-2 gripper-type router."
