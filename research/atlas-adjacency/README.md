# Adjacent bases in the human reference

Across 24 nuclear hg38 chromosomes, a C followed by a G (CpG) occurs less often than the endpoint base frequencies predict in **all 192 chromosome and annotation/mask groups**. The association with soft masking depends on the annotation. In coding sequence, masked DNA has a higher CpG observed-to-expected ratio on 22 chromosomes. In exons outside coding sequence, masked DNA has a lower ratio on 23. These are measurements of the frozen reference and annotation. [Exact chromosome results](study.json) · [Reference and annotation sources](../../datasets/genome-atlas/README.md)

## Ask a first question

From the repository root, this command counts every C immediately followed by G in the linear mitochondrial reference. Look for **435** in `pair_counts.CG`. A release build and the bundled 117,601-byte report are enough to run the query.

```bash
cargo run --release --locked -p genome-cli --bin helix -- \
  adjacency-query --chromosome chrM --pair CG
```

Both endpoints can be filtered separately. To count every ordered base pair where a masked coding base is followed by an unmasked coding base, run the command below. Its `AT` entry is **1**. Omitting the chromosome pools all 25 primary chromosomes. [Sparse checkout instructions](../../README.md#try-the-toolkit) · [Source sequence for chrM](../context-reference/ucsc-api-chrM-0-16569.json)

```bash
target/release/helix adjacency-query --chromosome chrM \
  --left cds/masked --right cds/unmasked
```

| What you want | File |
| --- | --- |
| Integer counts for a new question | [Counts by chromosome and endpoint state](counts.json) |
| All 3,072 nuclear word comparisons, 96 masking comparisons, run counts and the rotation control | [Study output](study.json) |
| Source hashes and independent agreement counts | [Source replay](source-check.json) |
| Individual query timings and environment | [Paired benchmark](benchmark.json) |
| A different question or study | [Research guide](../README.md) |

## How consistent are the pair frequencies?

A **group** in this table is one nuclear chromosome and one of eight combinations of annotation and masking. Both bases must belong to that group. Each cell gives the number of groups, out of 192, in which the observed pair count exceeds the count predicted by the left and right base frequencies. Read the first base down the rows and the second across the columns.

| First base ↓ / second base → | A | C | G | T |
| --- | ---: | ---: | ---: | ---: |
| **A** | 188 | 0 | 192 | 3 |
| **C** | 191 | 191 | 0 | 192 |
| **G** | 82 | 163 | 187 | 0 |
| **T** | 0 | 71 | 192 | 189 |

Every comparison had positive opportunity and none tied. AC, CG, GT and TA were below expectation in every group. AG, CT and TG were above in every group. GA was above expectation in 82 and below in 110. [All words by chromosome and stratum](study.json)

### CpG and soft masking

The ratios below pool raw counts across all 24 nuclear chromosomes before division. A ratio of 0.473 means about 47 observed CpGs for every 100 predicted by the endpoint frequencies. The final two columns compare the masked and unmasked ratios separately on each chromosome.

| Endpoints in the same annotation | Unmasked ratio | Masked ratio | Usual direction in masked DNA | Chromosomes with the other direction |
| --- | ---: | ---: | --- | --- |
| Coding sequence | 0.4728 | 0.6052 | Higher on 22 of 24 | chr21, chrY |
| Exons outside coding sequence | 0.3838 | 0.3280 | Lower on 23 of 24 | chr21 |
| Transcript spans outside exons | 0.2241 | 0.2479 | Higher on 22 of 24 | chr21, chrY |
| Outside all curated transcript spans | 0.2147 | 0.2338 | Higher on 23 of 24 | chrY |

On chr19, fixing both endpoints to `exon_outside_cds/masked` gives **16,357 CpGs** among 885,460 called pairs. Its ratio is 0.3395. Change both endpoints to `exon_outside_cds/unmasked` and the ratio is 0.4318. The CLI returns the observed count, the two endpoint marginals and the exact fraction so the comparison can be checked directly.

```bash
target/release/helix adjacency-query --chromosome chr19 --pair CG \
  --left exon_outside_cds/masked --right exon_outside_cds/masked
```

Bird documented CpG deficiency in animal DNA in 1980. The result here quantifies how consistently depletion appears in these specific hg38 groups and where the masking comparison changes direction. UCSC derives the soft mask in this reference from RepeatMasker and Tandem Repeats Finder. Measuring methylation or mutation rates would require additional data. [Bird, 1980](https://doi.org/10.1093/nar/8.7.1499) · [UCSC hg38 sequence file notes](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/README.txt)

### What happens at annotation and mask boundaries?

Across 3,088,286,401 bases on the 25 primary chromosomes, the reference has **3,088,286,376 linear neighbor pairs**. “Called” means A, C, G or T. The scan counts all Ns and keeps both endpoints at every boundary.

| What changes between two neighboring bases | All pairs | Both called | At least one N |
| --- | ---: | ---: | ---: |
| Neither annotation nor masking | 3,079,764,781 | 2,929,133,690 | 150,631,091 |
| Annotation only | 550,337 | 550,337 | 0 |
| Masking only | 7,970,282 | 7,969,699 | 583 |
| Both | 976 | 976 | 0 |

There are 8,521,595 real state changes and 8,521,620 uninterrupted runs of a single state. Joining all runs of the same state within each chromosome would create **8,521,424 artificial neighboring positions**. The atlas follows physical neighbors. Two independent calculations recover the run total, one from incoming transitions and one from base counts minus within-state edges. [Counts by state](study.json) · [Independent calculation](verify_study.py)

After seeing the 976 joint changes, we asked how many would coincide if the mask-change pattern were shifted relative to the annotation-change pattern on each chromosome. Across all shifts, the summed within-chromosome mean is **1,464.466**. The observation is 0.6665 times that mean and falls below the chromosome-specific mean on 22 of 25 chromosomes. Chr1, chr22 and chrY are above. A chromosome with `A` annotation changes, `M` mask changes and `E` linear edge positions contributes the exact mean `A × M / E` because every annotation change meets every mask change once over the `E` rotations. Only the indicator vectors rotate. The genome counts still exclude end-to-start pairs. This post-hoc comparison describes spatial overlap. It supplies no significance test or mechanism. [Exact fractions by chromosome](study.json)

## Count definitions and file format

The scan follows the forward reference on chr1–22, chrX, chrY and chrM. A chromosome of length `L` contributes `max(L − 1, 0)` ordered pairs. TwoBit N-blocks and soft-mask blocks are independent, so a masked N retains both attributes. The four classes give coding exons first priority, followed by the rest of all exons, the rest of all curated transcript spans, and the remaining sequence. Priority is taken across both strands and all 93,455 transcript models. [Annotation construction](../genome-atlas.md) · [Previous single-base study](../atlas-soft-mask.md)

For a particular word `ab`, let `O` be its count and `T` the number of called-to-called pairs among the selected edges. Let `L_a` count those called pairs starting with `a`, and `R_b` count those ending with `b`. The reported observed-to-expected ratio is `O × T / (L_a × R_b)`. A zero marginal makes it undefined. The study uses exact integers to compare ratios and preserves exact fractions in its output. [Rust analysis](../../crates/genome-atlas/examples/adjacency_study.rs)

- `base_order` is `ACGTN`. `state_order` lists each of the four classes in priority order, unmasked then masked.
- Each `chromosomes[]` entry has 64 rows of 25 integer counts. Row `8 × left_state + right_state` and column `5 × left_base + right_base` select one cell. `total` gives the same 64 × 25 counts summed across chromosomes.
- `first` and `last` record the indexed state and base of the two physical ends. Summing outgoing edges and restoring the last base recovers the single-base counts. Incoming edges plus the first base give the same counts.
- `reference` and `atlas` identify the input file, assembly and frozen annotation manifest. The CLI checks the axes, chromosome scopes, totals, endpoints, and whether the nonempty counts on each chromosome can form one continuous walk. [Report reader](../../crates/genome-atlas/src/adjacency.rs) · [CLI filters](../../crates/genome-cli/src/adjacency_query.rs)

## Run it again

For these commands use a full checkout, or expand a sparse checkout with `git sparse-checkout disable`. The default check rebuilds the Rust analysis from the retained counts, compares its output byte for byte, independently calculates the statistics using the Python standard library and checks the worked mitochondrial and chr19 queries.

```bash
bash scripts/check_adjacency.sh
```

The full check additionally fetches or reuses the checksum-verified 835,393,456-byte hg38 twoBit file, reconstructs annotations from raw genePred records and counts the original case-preserved sequence in bounded windows. It verifies all **40,000** chromosome cells, **1,600** aggregate cells and **2,000** endpoint marginal counts. A separate scalar calculation on the retained mitochondrial sequence and GenBank annotation checks all 1,600 chrM cells. The previous single-base atlas had 1,000 chromosome cells. [Replay receipt](source-check.json) · [Independent source reader](verify.py)

```bash
bash scripts/check_adjacency.sh --full
```

### Query timings and checkout size

On a Linux hosted runner, the median of five warmed, alternating pairs of queries was **2.70 ms** for a saved report and **1.462 s** to rescan the reference and answer the same chr19 masked-exon CpG query. The measured ratio was **540×**. Both paths produced identical query output. The rescan included reference hashing and annotation loading. Installation, compilation and downloads were outside the timed commands. The individual measurements, runner and input digests are retained. [Benchmark record](benchmark.json) · [Benchmark program](benchmark.py) · [Measured run](https://github.com/mingley/helix/actions/runs/47181861730)

The sparse checkout used for the first query materializes about **1.51 MB** of tracked files. A full checkout materializes about **1.64 GB**. These sizes count materialized tracked files. Git metadata, dependencies, the toolchain, build products and the separately downloaded reference are excluded. CI runs the published example in a real sparse checkout and measures it with the same command used in a full checkout. [Quickstart check](check_quickstart.py) · [CI workflows](../../.github/workflows/ci.yml)

## Study design

The boundary tally, 16-word screen, within-class CpG comparisons and timing procedure were specified before the whole-reference run. The run-count audit was specified before the recorded whole-reference counts were available. The rotation comparison was added after inspecting the boundary totals. Nuclear comparisons include chrX and chrY. ChrM provides an independent control and contributes to the primary boundary totals. [Initial protocol](https://github.com/mingley/helix/blob/de380c027da3508e7639fe19a9cd1feecfc0c99d/research/atlas-adjacency/README.md) · [Run-count audit protocol](https://github.com/mingley/helix/blob/6ef18ead7bb410cdbeef77a73eb6bf40434929da/research/atlas-adjacency/README.md)
