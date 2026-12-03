# Which DNA pairs occur together in the human reference?

The previous atlas counted individual bases inside and outside the hg38 soft
mask. Two sequences with the same base counts can arrange their bases in
different orders. This study follows adjacent positions on the forward
reference and counts both ends of every pair. It uses the same frozen hg38
sequence, 93,455 curated RefSeq transcript models and four disjoint
annotation classes.
[Previous single-base study](../atlas-soft-mask.md)

## Questions and measurements

These comparisons were fixed before running the whole-reference adjacency
analysis. The earlier GC and mitochondrial results were already known.

1. How many adjacent pairs stay in one annotation class and mask state?
   Count pairs that cross only annotation, only masking, both, or neither.
   Each category includes separate totals for called pairs and pairs
   touching an N.
2. Which of the 16 ordered A/C/G/T words are overrepresented, tied or
   underrepresented given the base composition at the two ends? Compare
   all 16 words in eight same-state strata on each of the 24 nuclear
   chromosomes. This gives 3,072 comparisons. Record every outcome,
   including any with zero opportunity.
3. Does a C followed by a G have a higher observed-to-expected ratio in
   masked or unmasked sequence? Make the comparison within each of the
   four annotation classes on each nuclear chromosome. Also pool the raw
   counts over the 24 nuclear chromosomes for each stratum before taking
   a ratio.
4. How much faster is it to answer a specific question from retained counts?
   With one release binary, time an identical masked, exonic, chr19 CG
   query against a retained report and a freshly generated full report.
   Exclude installation, compilation and download. Alternate the two paths
   after warm-up and compare their median wall times on the same runner.

## What is counted

The scan covers chr1–22, chrX, chrY and chrM. On a chromosome of length
`L`, it counts `max(L − 1, 0)` forward pairs, including consecutive Ns.
It starts a new count at each chromosome. The linear chrM tally covers
16,568 pairs. Class and mask changes preserve the physical adjacency.
An endpoint keeps its own class, mask status and A/C/G/T/N symbol.

The four annotation classes are coding sequence, exons outside all CDS,
transcript spans outside all exons, and sequence outside all curated spans.
Classification takes the highest priority across strands and isoforms.
The eight endpoint states combine those four classes with the twoBit
unmasked or masked flag. A masked N keeps both attributes.

For the pair `ab` within a selected set of edges, let `O` be its observed
count, `T` the number of pairs with both ends called, `L_a` the number of
these pairs starting with `a`, and `R_b` the number ending with `b`.
The observed-to-expected ratio is `O × T / (L_a × R_b)`. A ratio below one
means fewer occurrences than predicted by the two endpoint marginals.
A zero marginal makes the ratio undefined. Exact integer comparisons
distinguish ties. This is a description of one reference and annotation.
The counts alone cannot identify a molecular mechanism.

### Run fragmentation

For a separate check on pooling, count the maximal contiguous runs of each
annotation and mask state on each chromosome. Concatenating `k` disjoint
runs end to end produces `k − 1` artificial neighbors when `k > 0`. Recover
the run count in two ways. Count incoming transitions plus an initial run
if the chromosome starts in that state. Independently subtract the number
of physical within-state edges from the state's retained single-base count.
This audit counts the artificial links a concatenation would create.

## Verification

The native scan produces 40,000 chromosome-level nucleotide-pair counts
(25 chromosomes × 8 left states × 8 right states × 25 ordered base pairs).
An independent implementation rebuilds the annotations from the original
genePred file and reads case-preserved DNA in bounded windows. Summing
outgoing pairs and restoring the last base recovers the prior single-base
atlas. Summing incoming pairs and restoring the first base gives a second
check. The retained UCSC chrM sequence provides a separate coordinate-level
control. Source hashes identify the exact inputs.
