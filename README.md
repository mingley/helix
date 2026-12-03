# Helix

Helix is a Rust toolkit for asking questions about the human reference genome. You can count adjacent bases by annotation and masking, inspect a genomic interval, or reproduce experiments that compare sequence features with measured reporter activity. Each study identifies its input data, coordinate conventions and checks.

| I want to… | Start here |
| --- | --- |
| Get a result from the checkout | [Run the first query](#try-the-toolkit) |
| Browse studies and their findings | [Research guide](research/README.md) |
| Count bases or pairs from a local genome file | [Reference commands](#query-a-whole-reference-from-rust) |
| Use the Rust libraries in an experiment | [Workspace and APIs](#workspace) |
| Reproduce a published-data analysis or run the tests | [Set up the research environment](#set-up-and-reproduce-the-study) |

## Try the toolkit

With Rust 1.90.0, Cargo and a C toolchain installed, you can query a saved result without downloading the full hg38 reference. The sparse checkout below selects the CLI source, its proof sources and the adjacency study. The first build can fetch locked Rust dependencies. [Measured checkout sizes and study scope](research/atlas-adjacency/README.md)

```bash
git clone --depth 1 --filter=blob:none --sparse https://github.com/mingley/helix.git
cd helix
git sparse-checkout set crates proofs research/atlas-adjacency
cargo run --release --locked -p genome-cli --bin helix -- \
  adjacency-query --chromosome chrM --pair CG
```

Look for **435** in `pair_counts.CG`. That is how often a C is immediately followed by a G in the forward hg38 mitochondrial reference. The chromosome has 16,569 bases and the linear scan visits 16,568 neighboring pairs. You can reproduce 435 directly from the retained sequence. [UCSC chrM source](research/context-reference/ucsc-api-chrM-0-16569.json)

The two positions in a pair can have different annotations or mask states. This query selects a masked coding base immediately followed by an unmasked coding base.

```bash
target/release/helix adjacency-query --chromosome chrM \
  --left cds/masked --right cds/unmasked --pair AT
```

The count is **1**. It is the first A of ND1 followed by T. Omit `--pair` for all 25 ordered pairs of A, C, G, T and N. Omit `--chromosome` to pool the 25 primary chromosomes. Use `--report PATH` to select a report explicitly. Run the examples from the repository root to use the bundled report. [Feature coordinates](research/atlas-composition/soft-mask/mitochondrial-control.json) · [Pair-count study and data format](research/atlas-adjacency/README.md)

## Current evidence

| Question | What the study establishes |
| --- | --- |
| Which bases lie next to each other on hg38? | On all 192 nuclear chromosome and annotation/mask groups, CpG occurs less often than the two endpoint frequencies predict. In coding sequence, masked DNA has a higher ratio on 22 of 24 chromosomes. In exons outside coding sequence it has a lower ratio on 23. [Adjacency atlas](research/atlas-adjacency/README.md) |
| Does GC content follow the same order across annotations? | Coding sequence, other exons, transcript spans outside exons, and sequence outside those spans show descending GC content on all 24 nuclear chromosomes. Within unmasked DNA the order holds on 20 of 24, and within masked DNA on 23 of 24. [GC and soft masking](research/atlas-soft-mask.md) |
| How well do short sequence features predict measured activity? | On 55,276 elements in three cell contexts they reduce held-out mean squared error by 8.80% beyond cell means. A separate variant-effect test found no observed advantage over predicting zero. [Activity study](research/context-activity-study.md) · [External transfer](research/variant-transfer-v2-study.md) |

The [research guide](research/README.md) also covers source discrepancies, exact properties of the models, clinical annotation and independent calculations.

## Set up and reproduce the study

To work with the other studies and their original data, expand the quickstart checkout once with `git sparse-checkout disable`. A regular clone already includes those files. The full environment was tested on Linux x86-64 with Rust 1.90.0, Lean 4.19.0 and CPython 3.12. Run these commands from the repository root with Bash, curl, a C toolchain and Python with `venv` support.

```bash
bash scripts/setup.sh
bash scripts/setup_research.sh
source scripts/research-env.sh
bash scripts/check.sh
```

Setup installs the pinned toolchains and Python packages. The research environment uses `HELIX_TOOLS_DIR`, which defaults to `/workspace/.tools` in a workspace or `$XDG_DATA_HOME/helix` (usually `~/.local/share/helix`) elsewhere. Set it before setup to choose a cache. Setup requires network access. The bundled data are sufficient for the checks above. [Setup script](scripts/setup.sh) · [Python dependency lock](requirements/research.lock)

| Task | Command from the repository root |
| --- | --- |
| Check the adjacency study from the bundled counts | `bash scripts/check_adjacency.sh` |
| Rebuild the adjacency counts from the checksum-verified hg38 reference and replay the independent source calculation | `bash scripts/check_adjacency.sh --full` |
| Check the packaged activity evidence and its source bindings | `bash scripts/check_context_activity.sh --verify-published` |
| Refit the activity models and reproduce the independent comparisons and three figures | `bash scripts/check_context_activity.sh runs/activity-review` |
| Verify the retained external transfer analysis | `bash scripts/check_variant_transfer.sh --verify-published` |
| Check a theorem about centered three-cell measurements | `lean proofs/ContextIdentifiability.lean` |

Use a fresh output prefix for each replay. The activity replay uses the retained reference-validated reporter sequences. The full genome reference is a separate download for rescanning chromosomes. [Activity protocol](experiments/context-activity-v3.json) · [Independent replay](research/independent-context-activity-replication/README.md)

## Query a whole reference from Rust

After expanding the checkout, use the release binary from the first query and download the pinned 835,393,456-byte UCSC twoBit image (about 835 MB). The setup script verifies the file's size, MD5 and SHA-256 and reuses a verified local copy.

```bash
source scripts/env.sh
bash scripts/setup_reference.sh
reference="$HELIX_TOOLS_DIR/reference/hg38.2bit"
digest=1f67aaa17a77b327738fe750ab37430a85dddf73c7d9189385ad1839259acec0

target/release/helix reference --file "$reference" --assembly GRCh38 catalog
target/release/helix reference --file "$reference" --assembly GRCh38 \
  fetch chr11 5225000 5227500 --strand=- --masked
target/release/helix reference --file "$reference" --assembly GRCh38 \
  --expect-sha256 "$digest" summary --by-soft-mask
```

Coordinates are zero-based and half-open. For example, `[10,12)` includes positions 10 and 11. Contig names are literal and `fetch` defaults to the forward strand. Choose `--masked` to preserve the file's lowercase letters. `summary` covers every indexed contig, including alternates. The twoBit format stores sequence data without an assembly label, so each report records the caller's declaration and any verified reference digest. [Reference data and checksums](research/context-reference/README.md)

### Count reference bases by annotation

The atlas covers 25 primary chromosomes. At each position it uses the highest-priority curated annotation across both strands and all transcript models.

| Class used by `adjacency-query` | Positions counted |
| --- | --- |
| `cds` | In any coding exon |
| `exon_outside_cds` | In an exon, outside all coding sequence |
| `transcript_span_outside_exon` | In a transcript span, outside all exons |
| `outside_transcript_span` | Outside all curated transcript spans |

Each class has `masked` and `unmasked` strata. A masked N stays in the masked counts. To regenerate both reports, use the reference and digest from the preceding commands.

```bash
target/release/helix reference --file "$reference" --assembly GRCh38 \
  --expect-sha256 "$digest" atlas-composition --by-soft-mask > atlas-soft-mask.json
target/release/helix reference --file "$reference" --assembly GRCh38 \
  --expect-sha256 "$digest" atlas-adjacency > atlas-adjacency.json
target/release/helix adjacency-query --report atlas-adjacency.json --chromosome chrM --pair CG
```

Omit `--by-soft-mask` on `atlas-composition` to combine both strata. For GC among called bases, divide C + G by A + C + G + T where the denominator is positive. The atlas checks all primary contig names and lengths and identifies the frozen hg38 file by digest. [Verified composition](research/genome-atlas.md#reference-sequence-composition-by-annotation) · [Mask comparisons](research/atlas-soft-mask.md) · [Adjacency replay](research/atlas-adjacency/README.md)

## Explore the HBB mechanism map

Reconstruct the named 628-base HBB transcript and 147-residue protein, check its clinical annotations, and explore the evidence for each result. With the full environment active, choose a new directory.

```bash
cargo run --locked -- research --out runs/hbb-review
cargo run --locked -- audit runs/hbb-review
```

Open `runs/hbb-review/research.html` locally. The same directory holds JSON annotations, the source commitments, a revision ledger and scoped Lean proofs. The HBB study distinguishes measured reporter effects, transcript annotations and clinical assertions. [HBB results](research/RESULTS.md) · [Evidence audit](research/clinvar-audit.md) · [Reporter data](datasets/hbb-promoter-assay/README.md)

## Original clinical demo

```bash
cargo run --locked -- demo --out runs/clinical-review
cargo run --locked -- audit runs/clinical-review
```

The demo replays two previously explored partitions of 29 and 25 clinical records. Its earlier 96% versus 84% accuracy comparison yielded a paired p-value of 0.375 under the stated assumptions. Normal runs check the Lean proof. The optional `--skip-proof` flag records unverified status. [Scope of the evidence](research/clinvar-audit.md)

## Scientific contracts

| Evidence | What it checks |
| --- | --- |
| Reference and annotation counts | Exact counts conditional on the assembly, source snapshot and coordinate rules |
| Reporter measurements and held-out predictions | Performance on the named assay endpoint, cohort and split |
| Lean proof | A deduction from the specified definitions and premises |
| Independent implementation | Agreement of separately implemented computations using the stated inputs |
| Integrity audit | Whether the saved sources, artifacts and revision ledger match their recorded commitments |

Clinical assertions and reporter measurements answer different questions. The evidence registry records the source and context of each claim. Internal sequence intervals are zero-based and half-open. VCF uses one-based positions. [Architecture and trust boundaries](docs/architecture.md)

## Workspace

For direct interval access, open `genome_data::twobit::TwoBitReference` once and reuse it. For chromosome-wide summaries, `genome_atlas::Atlas` joins the reference to the curated interval runs. Generate searchable API documentation locally after the Rust build.

```bash
cargo doc --locked --no-deps -p genome-data -p genome-atlas
```

| Code | Entry point |
| --- | --- |
| Packed sequence, interval queries and counting | [genome-data](crates/genome-data/src/twobit.rs) |
| Primary-chromosome annotation and composition | [genome-atlas](crates/genome-atlas/src/lib.rs) |
| Commands and versioned JSON output | [genome-cli](crates/genome-cli/src/main.rs) |
| Deterministic research loop and claim revisions | [genome-agents](crates/genome-agents) · [genome-knowledge](crates/genome-knowledge) |
| Study design, statistical controls and formal reasoning | [All 17 crates by purpose](docs/architecture.md#rust-workspace) · [Lean proofs](proofs) · [Research guide](research/README.md) |

Code is MIT licensed. Datasets, literature and retained source code carry their own terms and attribution. [License](LICENSE) · [Dataset cards](datasets)
