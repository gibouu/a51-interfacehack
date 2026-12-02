# Contributing measurements

This model gets better from **measurements**, not from usage. The distinction
matters enough to state it before the schema, because the obvious version of
"it learns as people play with it" would make it worse:

- A click carries no label. Someone mutating a hairpin and reading the
  prediction has produced a question, not an answer.
- Training on the model's own outputs is the one change guaranteed to degrade
  it. It would converge on its own existing biases and the AUC would go *up*
  on anything we measured it with, because the test set would be made of its
  own opinions.
- So there is no write endpoint from the page into training data, and there
  will not be one. Nothing a visitor does changes a weight.

What the page *is* allowed to do is help you file a measurement, and record
what the model predicted **before** the outcome existed. That is the loop.

## What we need, and why each field

One row per measured RNA-protein pair, CSV, UTF-8, header included.

| Column | Required | What it is |
|---|---|---|
| `rbp` | yes | The protein. A name we can look up, not an internal code. |
| `rbp_uniprot` | yes | UniProt accession, so "MS2" is unambiguous. |
| `wt_operator` | yes | The wild-type operator sequence this variant is a variant *of*. The model is useless without it: it indexes a variant against its reference. |
| `aptamer_rna` | yes | The measured sequence, 5'→3', `ACGU`. |
| `structure` | no | Dot-bracket. If you leave it blank we fold it and say so; if you provide it, say which program and version in `notes`. |
| `value` | yes | The measurement itself. A number. |
| `value_kind` | yes | What kind of number: `rscore`, `kd_nM`, `log2_enrichment`, `fraction_bound`, `other`. |
| `value_direction` | yes | `higher_binds` or `lower_binds`. Getting this backwards silently inverts a whole contribution, so it is explicit rather than inferred. |
| `assay` | yes | How it was measured, in words. `in_cell_reporter`, `emsa`, `spr`, `itc`, `rna_bind_n_seq`, or a description. |
| `replicate_id` | yes | Which replicate this row is. **See below — this is the one we most want.** |
| `replicate_group` | yes | Which pair or set of replicates it belongs to. |
| `measured_on` | yes | ISO date. |
| `contributor` | yes | Who to credit, and who to ask when a row looks odd. |
| `protocol_url` | no | A DOI, a preprint, a protocols.io link, a lab wiki page. |
| `notes` | no | Anything that would change how a careful person reads the row. |

### Why `replicate_id` and `replicate_group` are required

The figure usually quoted as this assay's noise ceiling, r ≈ 0.76, turns out to
depend on the order replicate pairs sit in the source file: randomise the
pairing and it falls to 0.590. The number reproduces exactly as shipped, but
nobody can check whether the pairing producing it is the right one, because
replicate identity was not published. Two extra columns fix that permanently
for anyone who uses your data afterwards.

## How a contribution is handled

1. **Open a pull request** adding `data/contributed/<contributor>-<date>.csv`.
   Not a web form. A measurement needs provenance, needs to be reviewable by a
   person, and needs to be attributable to whoever stands behind it. A form
   that accepts anonymous labels into a training set is a poisoning vector and
   would also produce unusable data.
2. **It is a test set before it is a training set.** New data goes onto a
   held-out shelf first. `bin/export_model.py` refits *without* it and reports
   how the existing model scores *on* it. That number is published whatever it
   says. Only after that does the data join training, and the headline result
   is then re-run leave-one-contributor-out.
3. **The headline never improves because the test got easier.** Every reported
   AUC names what was held out. If a contribution raises the number, the commit
   says which rows were excluded to produce it.

This ordering is not bureaucracy, it is the only arrangement in which an
outside contribution can *falsify* the claim rather than decorate it. If the
object-frame idea is real, mean leave-one-protein-out AUC should hold roughly
flat as new families arrive. If it is an artefact of phage coat proteins, it
will fall toward 0.5 on family four, and we would rather find that out from
your data than not find it out at all.

## What would help most

Ordered by what we think the gain per sample is. The reasoning and the numbers
behind this order are in the README, under *The data that would raise this
number*.

1. **A protein outside the phage-coat class** — PRR, a kink-turn binder, U1A.
   Everything here rests on three proteins of one structural class. Two more
   families turn a three-point result into a real curve. This is worth more
   than everything else on this list combined.
2. **A structural alignment for length-changing variants**, or the folds to
   build one. 73% of rows change length and the model declines on all of them.
3. **Replicates with their orientation recorded**, per above.
4. **Protein-side mutants** — the model has no protein input at all. A dozen
   substitutions in the RNA-binding face, against the same RNA library, is the
   difference between "a protein we never trained on" and "a protein we know
   nothing about."
5. **Affinities rather than a binarised call.** A Kd, or three concentrations,
   turns a ranking problem into a regression one and makes the operating
   points in `docs/lab/model.json` unnecessary.

## What we will not do with your data

- Re-license it. Contributed data keeps whatever licence you state in the PR;
  the code is MIT and the two are tracked separately.
- Quote a number from it without naming it as yours.
- Fold it into training without first publishing how the current model scored
  on it.
