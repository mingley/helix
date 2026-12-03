# Helix research guide

Use this index to find a study by question. The study pages explain what was counted or measured, list the input versions, and link the retained results and reproduction commands. Run shell examples from the repository root. [First CLI query](../README.md#try-the-toolkit) · [Research environment](../README.md#set-up-and-reproduce-the-study) · [Research objective](GOAL.md)

## Reference sequence and annotation

| Question | Evidence to open |
| --- | --- |
| How often does one base immediately follow another in a particular annotation or mask state? | The atlas counts 3,088,286,376 forward neighbors on 25 primary hg38 chromosomes. All 192 nuclear groups have fewer CpGs than predicted by their endpoint frequencies. Filter the retained counts by chromosome, annotation and mask at either end. [Study and schema](atlas-adjacency/README.md) · [Retained counts](atlas-adjacency/counts.json) |
| Which bases fall in genes, exons and coding sequence? | The curated RefSeq atlas joins 93,455 transcript models to 3,088,286,401 primary reference positions. It reports disjoint coverage, nucleotide totals and the raw source exons overlapping the single curated exonic N on chr21. [Coverage and composition](genome-atlas.md) · [Dataset and coordinates](../datasets/genome-atlas/README.md) · [Source checks](atlas-composition/source-check.json) |
| Which GC comparisons survive a change in the fraction of masked DNA? | A common masked share strictly between about 40.07% and 54.52% preserves all 72 adjacent class comparisons on the 24 nuclear chromosomes. The exact endpoints and five individual crossings are retained. [Study](atlas-soft-mask.md) · [Rational bounds](atlas-composition/soft-mask/gc-ordering.json) |
| Where do reference files or annotations disagree? | The chromosome 21 control compares the full NCBI genomic FASTA to the UCSC image. The chrM control intersects curated transcripts with GenBank coding and RNA features base by base. [Chromosome 21](atlas-composition/chr21-fasta-control.json) · [Mitochondrial comparison](atlas-composition/mitochondrial-control.json) · [Reference provenance](context-reference/README.md) |

Use `bash scripts/check_adjacency.sh` after expanding the checkout to repeat the study checks from retained counts. Use `bash scripts/check_adjacency.sh --full` to include the full reference and the independent genePred replay. The earlier soft-mask analysis also runs directly on retained integer counts.

```bash
cargo run --release --locked -p genome-atlas --example soft_mask_ordering -- \
  research/atlas-composition/soft-mask/summary.json
```

## Measured reporter activity

| Question | Result and sources |
| --- | --- |
| Does sequence composition predict part of reporter activity across three cell types? | On 55,276 elements in 2,761 groups, shared sequence features reduced held-out MSE from 0.729254 to 0.665083. The conditional 95% range for the MSE improvement was 0.0598440–0.0687169 over 2,000 paired component resamples. The endpoint is the published library-normalized log2(RNA/DNA) activity. [Study](context-activity-study.md) · [Retained fits and losses](results/context-activity-v3/README.md) · [Independent replay](independent-context-activity-replication/README.md) |
| Do those fits transfer to variant effects in a separate experiment? | Across 2,153 complete-case variants in 172 components, macro MSE was 0.2033556 for the fixed model and 0.2033201 for zero effect. This exploratory test retained the earlier failed source gate on an undocumented NA. [Transfer study](variant-transfer-v2-study.md) · [Results](results/variant-transfer-v2/README.md) · [Original gate](variant-transfer-study.md) |
| Can the published activity and specificity tables be related arithmetically? | Standardizing the published specificity scores on the model-table subset reproduces all 166,014 model-table cells. The initial 36 attempts to reconstruct specificity from activity failed, and that upstream transformation is still unresolved. [Endpoint recovery](context-endpoint-recovery.md) · [Independent arithmetic](independent-endpoint-recovery/README.md) · [Original specificity benchmark](context-specificity-study.md) |
| Did the earlier multi-promoter model generalize? | None of five nonconstant models beat the mean across nine held-out promoters. Independent numerical checks reproduced the continuous predictions and retained 26 failed exact-rank comparisons out of 240. [Regulatory study](regulatory-study.md) · [Rank review](rank-sensitivity-review.md) · [Snapshot](results/regulatory-v1/README.md) |

The independent activity replay passed all 258 comparison categories, including 829,140 predictions with a maximum absolute difference of 6.38 × 10⁻¹². To examine the frozen activity evidence without refitting the models, the package's integrity checker uses the Python standard library. [Activity package](results/context-activity-v3/README.md)

```bash
python3 scripts/package_context_activity.py --verify research/results/context-activity-v3
```

With the full research environment, `bash scripts/check_context_study.sh runs/context-review` and `bash scripts/check_study.sh runs/study-review` replay the earlier specificity and regulatory studies. Each returns status 2 for its documented scientific gate. A full external transfer replay additionally uses the two original Siraj workbooks in the configured source cache. [Specificity protocol](../experiments/context-specificity-v2.json) · [Regulatory protocol](../experiments/regulatory-prediction-v1.json) · [Transfer inputs](variant-transfer/source/README.md)

## What can the sequence models distinguish?

- **Position and locality.** The trimer/GC representation gives the same inputs for 745,052 of 32,502,288 examined interior single-base changes. Its ideal score has zero interaction for substitutions separated by three or more bases. These are properties of the representation under the stated assumptions. [Locality study](variant-locality-study.md) · [Lean proof](../proofs/VariantLocality.lean)
- **Distinct sequences with identical features.** Among 7,542 published four-construct design windows, 282 contain distinct sequences with identical model features. A separate reference audit matched all 7,542 reference inserts to hg19 and 7,480 after unique whole-insert mapping to hg38. The documents give the 58 mismatches and four missing mappings. [Design collisions](epistasis-feature-collisions-v1/README.md) · [Reference audit](epistasis-reference-audit/README.md)
- **A measured example.** Two opposite-strand fragments of one locus share all the model features yet have different reported activity labels in all three cells. Measurement uncertainty and shared locus matter when interpreting this pair. [Panel collision and observed errors](context-activity-feature-collisions-v1/README.md)
- **Exact constraints.** At fixed sequence length and boundary GC content, the model's GC feature is a linear combination of its trimer frequencies. A separate exact counting study quantifies distinct fragments with identical feature vectors. A separate proof shows which common activity levels are lost under ideal across-cell centering. [GC and trimer identity](variant-locality/gc-trimer-identity-v1/README.md) · [Trimer spectra](variant-locality/trimer-spectrum-v1/README.md) · [Identifiability](context-identifiability.md)

## HBB and clinical evidence

The HBB case study follows one named GRCh38 transcript through its exons, translated protein, curated ClinVar assertions and promoter-assay measurements. Read the checkpoint first, then use the audit for source and curation limitations or generate the HTML explorer to inspect individual records. [HBB checkpoint](RESULTS.md) · [Mechanism map](hbb-mechanisms.md) · [ClinVar audit](clinvar-audit.md) · [Run the explorer](../README.md#explore-the-hbb-mechanism-map)

## Follow the evidence into the repository

| To inspect | Directory or document |
| --- | --- |
| Which coordinate system, samples, units and source files a study used | [Dataset cards](../datasets) · [Reference source files](context-reference/README.md) |
| Which comparisons were specified before the run | [Study protocols](../experiments) |
| How published checks, counts, models and figures were retained | [Research result packages](results) |
| Which claims follow from formal assumptions | [Lean source files](../proofs) · [Architecture and trust boundaries](../docs/architecture.md) |
| What remains open and how to test it | [Research objective and standing rules](GOAL.md) |
