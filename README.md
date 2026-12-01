# Coordinates, not capacity

**A51 InterfaceHack, Paris, 1–2 December 2026.**
Predicting RNA hairpin binding to the MS2, Qβ and PP7 coat proteins, on the
Katz et al. 2021 in-vivo screen.

Standard library only. No dependencies, no GPU, no pretrained weights.
`make all` reproduces every number below in about a minute.

---

## What we found

**1. Generalising to an unseen protein is possible, and the obstacle was the
coordinate system — not the model.**

Position 9 in a 19 nt MS2 site and position 9 in a 25 nt PP7 site are different
parts of different shapes, so a model trained on absolute offsets has nothing to
carry across. Index every base by its *role in the fold* — loop, upper stem 5′,
upper stem 3′, bulge, lower stem, flank, plus the offset within that role — and
all three proteins share one frame.

Train on two proteins, predict the third. Fully deterministic, three fixed folds:

| Feature set | hold Qβ | hold MS2 | hold PP7 | mean |
|---|---|---|---|---|
| mutation count | 0.508 | 0.548 | 0.537 | 0.531 |
| fold geometry | 0.454 | 0.535 | 0.522 | 0.504 |
| sequence | 0.481 | 0.590 | **0.333** | 0.468 |
| grammar (geometry + sequence) | 0.467 | 0.595 | 0.353 | 0.472 |
| + crystal contact maps | 0.456 | 0.641 | 0.357 | 0.484 |
| + anatomy | 0.551 | 0.704 | 0.502 | 0.585 |
| **anatomy only** | **0.563** | **0.712** | **0.671** | **0.649** |

The ordering is the result: **the less protein-specific the representation, the
better it transfers.** Stripping the absolute features out is worth +0.064 of
AUC. And sequence features on held-out PP7 give **0.333 — far below chance**.
They do not fail to transfer, they transfer *backwards*: what predicts binding
in a 19 nt site predicts non-binding in a 25 nt one.

The three test sets are disjoint by construction — each protein's variants match
its own wild-type length (19, 20, 25 nt) — so no hairpin appears in both halves.
We checked rather than assumed: 0 of 2008, 0 of 1920, 0 of 2769.

**2. The noise ceiling everyone is quoting is not a reliability.**

A51's README and TuringDB's starter repo both state that repeat pairs agree at
ρ = 0.757, so a perfect model would still only reach ≈ 0.87, and tell you to
report your correlation against that.

That number reproduces to six digits — as a **Pearson** *r* on the first two rows
of each replicate group after clipping. Because rows are stored in descending
order, every pair enters as (larger, smaller). Randomise the orientation and the
same pairs give **0.590**.

The order-invariant estimator, ICC(1,1), gives **0.48 raw** (95% CI 0.30–0.69)
and **0.68 clipped** (0.44–0.79). The rank ceiling is nearer **0.6–0.7**.

Worse for the published figure: **65% of the file sits inside |rscore| < 5**, and
there the retest error has SD 8.0 against a spread of SD 2.26. The measurement
is 3.6× larger than the differences it must resolve.

**3. Specificity is predictable exactly where the assay can resolve it.**

Asking *which* of the three proteins a hairpin prefers — A51's real design
question — gives, from fold geometry and loop sequence alone:

| sites kept | n | accuracy | majority | lift | 95% CI |
|---|---|---|---|---|---|
| all | 5,978 | 43.8% | 44.5% | −0.8 | −4.6 to +2.6 |
| best rscore > 3.5 | 1,922 | 48.3% | 49.3% | −1.0 | −8.1 to +7.0 |
| > 7 | 594 | 55.9% | 44.6% | +11.3 | −2.5 to +22.9 |
| **> 10** | **247** | **66.1%** | **36.2%** | **+29.9** | **+14.3 to +44.9** |

The curve is the point, not the endpoint. Specificity becomes learnable exactly
at the resolution limit found independently in (2). Two analyses, different
methods, same boundary.

Its errors recapitulate the biology: **PP7 is called at 89.5% recall** and
mistaken for MS2 39 times out of 4,005. All the confusion is between MS2 and Qβ
— the homologous pair that genuinely cross-react.

## What did not work, tested and reported

- **Crystal contact maps as a feature.** We extracted them properly (1ZDI
  biological assembly, 4L8H, 2QUX; 4 Å heavy-atom cutoff). In isolation the
  contact count looks strong, adding 3.6–4.9 points of explained variance over
  mutation count. In a model that already has sequence and fold features, over
  200 paired splits: **+0.003, +0.006, +0.021 AUC**. Only PP7 comes close, and
  its interval clips zero at −0.001.
- **Bridging to the Buenrostro 2014 in-vitro affinities.** The join exists —
  414 exact 19-mer matches via Katz's `ms2_LitGreenleaf` variants. But the
  correlation with rscore is **+0.29, the wrong sign**, and 386 of the 414 sit
  below 10 nM, so the overlap has no dynamic range to calibrate against. Do not
  fit this curve.
- **Ranking MS2 strength.** Spearman is zero or negative for all eight methods.
  Classifying an MS2 binder works at AUC 0.67; ordering them does not work at all.

## The contract

Every method is fed the same thing and must emit the same thing.

**Input** — one row of `interactions.csv`: `aptamer_id`, `rbp`, `aptamer_rna`,
dot-bracket `structure`, `site_length`, `mfe`, three edit distances, `rscore`.
Nothing else.
**Output** — one real number per (aptamer, protein) row, higher = more binding.
All four tasks consume that single column.

### Determinism

| Stage | Deterministic? |
|---|---|
| Feature extraction | **Yes** — dot-bracket parsed with a stack |
| Model fitting | **Yes** — naive Bayes, Laplace α=1, closed form, no seed |
| Cross-protein transfer | **Yes** — no sampling at all, three fixed folds |
| Within-protein tasks | Seeded. Seed `4242+k`; every method sees identical splits, so comparisons are paired. 60 splits, 95% intervals |

`make verify` recomputes 71 published figures from the data and exits non-zero
on any drift.

## Layout

```
src/anatomy.py   the shared coordinate system          <- the idea
src/data.py      loading, the input/output contract
src/model.py     naive Bayes log-odds, printable as rules
src/splits.py    split functions + Park & Marcotte classes
src/metrics.py   AUC, Spearman, ICC(1,1), bootstrap
bin/transfer.py  the headline result
bin/ceiling.py   what the measurement supports
bin/benchmark.py every method, every task, one scoreboard
bin/audit.py     every provider figure re-derived
bin/verify.py    regression harness over published numbers
```

```bash
make all                      # everything
make transfer                 # the headline, ~2 seconds
DATA=/path/to/interactions.csv make all
```

## Honest limits

- Three proteins is three folds. The transfer result is three numbers, not a
  distribution, and held-out Qβ at 0.563 is much weaker than MS2 at 0.712.
- The specificity result rests on 247 sites and a wide interval.
- The reliability estimate comes from 55 replicate groups covering 24 distinct
  sites, 21× enriched for wild types and controls. It is the best available and
  it is thin.
- We corrected two of our own claims mid-event after testing them properly. Both
  corrections are in the history rather than quietly removed.

## Sources and licences

- Data: Katz et al., *Nature Communications* **12**:1576 (2021), CC BY 4.0.
  Re-cut by A51; `ddg` removed, one spacer context kept.
- Park & Marcotte, *Nature Methods* **9**:1134–1136 (2012) — test-pair classes.
- Stock et al., *Neural Computation* **30**(8):2245–2283 (2018) — Settings A–D.
- Structures: PDB 1ZDI, 4L8H, 2QUX.
- Buenrostro et al., *Nature Biotechnology* (2014), doi 10.1038/nbt.2880 —
  affinities downloadable, Springer Nature all rights reserved, not redistributed here.
- `OrensteinLab/SynRBPbind`, the published baseline, carries **no licence file**.
  Cited, not vendored.

This repository: MIT.

— gib
