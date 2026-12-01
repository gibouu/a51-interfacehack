# Running NPBIP as our baseline: attempted, blocked, and what it would take

NPBIP (Shimshoviz, Butto & Orenstein, *Bioinformatics* 2026) is the paper a
reviewer would most likely cite against this work. It reports mean Pearson
**0.414** across 88 entirely held-out RNA-binding proteins **using no RNA
secondary structure at all**. If shape features cannot beat it, our
contribution is interpretability rather than accuracy.

So we tried to run it on the A51 data. It did not run. Below is exactly how
far we got and exactly what would be needed, so the attempt is reproducible
and the claim "we have not run the baseline" is specific rather than vague.

## What we prepared, and it is all valid

- **Proteins.** The three coat protein sequences from UniProt, verified by
  name, organism and length: MS2 `P03612` (130 aa), Qβ `P03615` (133 aa),
  PP7 `P03630` (128 aa). Written as `RBPs.fasta`.
- **RNA.** 6,697 distinct variants from `interactions.csv`, restricted to
  their own protein's wild-type length so the three sets stay disjoint.
  MS2 1,920 / PP7 2,769 / Qβ 2,008. Written as `RNA.fasta`.
- **Ground truth.** `truth.csv`, one row per variant with its rscore and its
  binder call at the 3.5 threshold, ready to score predictions against.

These inputs are correct and are not the blocker.

## Blocker 1 — the shipped weights are placeholders

Every checkpoint in the repository is a 4 KB git-LFS pointer, not a model:

    models/NucProNet/NucProNet_RNA.pt     4.0K   "version https://git-lfs.github.com/spec/v1"
    models/SimBind/MultiRBP.pt            4.0K   "version https://git-lfs.github.com/spec/v1"

`git-lfs` is not installed here. This one is straightforwardly fixable.

## Blocker 2 — the protein encoder is ESM-2 15B, and it does not fit

`src/NucProNet/create_protein_embeddings.py` hardcodes:

    hf_model_name = "facebook/esm2_t48_15B_UR50D"

That checkpoint is **60.5 GB** across seven shards (9.6 to 10.0 GB each, plus
a 1.4 GB tail). This machine has **32 GB of RAM and 31 GB of free disk**, so
the download alone does not fit, let alone the model.

It is worse than a disk problem. The same file selects precision by device:

    torch_dtype=(torch.float16 if device.type=='cuda' else torch.float32)

On anything that is not CUDA — including Apple MPS, which is what we have —
it loads in **float32**, i.e. the full 60 GB resident. A CUDA GPU would at
least halve it. There is no non-CUDA path that fits.

We stopped the download at 553 MB and deleted it rather than fill the disk.

## An inconsistency worth noting

`src/NucProNet/train_NucProNet.py` carries

    #ESM_EMB_DIM: int = 1280            # info only

1280 is the hidden size of ESM-2 **650M**, not of the 15B model (5120). The
comment is marked "info only" and may be stale, but if the released NucProNet
weights were in fact trained on 650M embeddings then the inference path and
the training path disagree, and a 650M substitution would be both cheap and
correct. We could not check, because the weights are LFS pointers.

## What it would actually take

1. `brew install git-lfs && git lfs pull` in the NPBIP checkout.
2. A machine with ≥80 GB free disk and a **CUDA** GPU with enough memory for
   ESM-2 15B in fp16. Not this laptop, and not Apple MPS.
3. Then: three proteins and 6,697 RNAs through the pipeline, leave-one-coat-
   protein-out, AUC per held-out protein, placed against our 0.636.

Our own AWS route is a Workshop Studio sandbox whose granted services are
Bedrock, AgentCore and SageMaker, with no EC2 listed, so the GPU is not
reachable there either.

## The honest conclusion, and the contrast it draws

**We still have not run the baseline, and that remains the largest open
weakness in this work.** Nothing below changes that.

But the attempt measured something worth saying plainly. The published
zero-shot method reaches 0.414 by way of a **15-billion-parameter protein
language model, 60.5 GB of weights, and CUDA hardware**. Ours reaches 0.636
across nine directed transfers using **nine integer features and a table of
log-odds**, in standard-library Python with no NumPy, on a laptop, in under a
second.

That is not an argument that we are right and they are wrong — they solve a
harder problem, conditioning on protein identity, which ours cannot do at all.
It is a statement about cost, and it is the one honest thing this failed run
produced.
