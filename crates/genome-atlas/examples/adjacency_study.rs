//! Forward dinucleotide associations and boundary counts in the primary reference atlas.
//! Usage: adjacency_study COUNTS.json
use anyhow::{ensure, Context, Result};
use genome_atlas::adjacency::{AdjacencyState, AtlasAdjacency, CalledPairTable, STATE_COUNT};
use num_rational::BigRational;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{cmp::Ordering, collections::BTreeMap, env, fs::File, io::BufReader};

const CALLED: &[u8; 4] = b"ACGT";
const C: usize = 1;
const G: usize = 2;

#[derive(Deserialize)]
struct Report {
    schema_version: u32,
    operation: String,
    reference: Value,
    #[serde(flatten)]
    adjacency: AtlasAdjacency,
}

#[derive(Default, Serialize)]
struct WordDirections {
    depleted: usize,
    equal: usize,
    enriched: usize,
    undefined: usize,
    per_chromosome: String,
}

impl WordDirections {
    fn record(&mut self, ratio: Option<(u128, u128)>) {
        let symbol = match ratio.map(|(n, d)| n.cmp(&d)) {
            Some(Ordering::Less) => {
                self.depleted += 1;
                '<'
            }
            Some(Ordering::Equal) => {
                self.equal += 1;
                '='
            }
            Some(Ordering::Greater) => {
                self.enriched += 1;
                '>'
            }
            None => {
                self.undefined += 1;
                '?'
            }
        };
        self.per_chromosome.push(symbol);
    }
}

#[derive(Serialize)]
struct StateStudy {
    class: &'static str,
    masked: bool,
    words: BTreeMap<String, WordDirections>,
    pooled_nuclear_cg: Value,
    #[serde(skip)]
    chromosome_cg: Vec<Option<BigRational>>,
}

fn summarize_state<'a>(
    state: &AdjacencyState,
    rows: impl Iterator<Item = &'a [u64; 25]>,
) -> Result<StateStudy> {
    let mut words: [WordDirections; 16] = std::array::from_fn(|_| WordDirections::default());
    let mut pooled = [0u64; 25];
    let mut chromosome_cg = Vec::new();
    for row in rows {
        let table = CalledPairTable::new(row)?;
        for (i, word) in words.iter_mut().enumerate() {
            word.record(table.ratio(i / 4, i % 4));
        }
        let cg = table
            .ratio(C, G)
            .map(|(n, d)| BigRational::new(n.into(), d.into()));
        chromosome_cg.push(cg);
        for (sum, count) in pooled.iter_mut().zip(row) {
            *sum = sum.checked_add(*count).context("pooled cell exceeds u64")?;
        }
    }

    let table = CalledPairTable::new(&pooled)?;
    let fraction = table.ratio(C, G).map(|(n, d)| {
        json!({
            "numerator": n.to_string(),
            "denominator": d.to_string(),
        })
    });
    let pooled_nuclear_cg = json!({
        "observed": pooled[5 * C + G],
        "called_called": table.called_edges,
        "left_c": table.left[C],
        "right_g": table.right[G],
        "ratio": fraction,
    });
    let words = words
        .into_iter()
        .enumerate()
        .map(|(i, counts)| {
            let label = format!("{}{}", char::from(CALLED[i / 4]), char::from(CALLED[i % 4]));
            (label, counts)
        })
        .collect();
    Ok(StateStudy {
        class: state.class.name(),
        masked: state.masked,
        words,
        pooled_nuclear_cg,
        chromosome_cg,
    })
}

fn compare_masks(names: &[&str], unmasked: &StateStudy, masked: &StateStudy) -> Value {
    let mut higher = Vec::new();
    let mut lower = Vec::new();
    let mut equal = Vec::new();
    let mut undefined = Vec::new();
    for (i, &name) in names.iter().enumerate() {
        match (&masked.chromosome_cg[i], &unmasked.chromosome_cg[i]) {
            (Some(m), Some(u)) => match m.cmp(u) {
                Ordering::Greater => higher.push(name),
                Ordering::Less => lower.push(name),
                Ordering::Equal => equal.push(name),
            },
            _ => undefined.push(name),
        }
    }
    json!({
        "class": unmasked.class,
        "masked_higher": higher,
        "masked_lower": lower,
        "equal": equal,
        "undefined": undefined,
    })
}

#[derive(Clone, Copy, Default, Serialize)]
struct EdgeCounts {
    all: u64,
    called_called: u64,
    touching_n: u64,
}

impl EdgeCounts {
    fn add(&mut self, all: u64, called: u64) -> Result<()> {
        self.all = self.all.checked_add(all).context("edge mass exceeds u64")?;
        self.called_called += called;
        self.touching_n += all - called;
        Ok(())
    }
}

fn boundary_counts(matrix: &[[u64; 25]], expected: u64) -> Result<([EdgeCounts; 4], EdgeCounts)> {
    let mut groups = [EdgeCounts::default(); 4];
    let mut total = EdgeCounts::default();
    for (row, counts) in matrix.iter().enumerate() {
        let from = row / 8;
        let to = row % 8;
        let class_changes = usize::from(from / 2 != to / 2);
        let mask_changes = usize::from(from % 2 != to % 2);
        let all = counts
            .iter()
            .copied()
            .try_fold(0u64, u64::checked_add)
            .context("edge row exceeds u64")?;
        let called = CalledPairTable::new(counts)?.called_edges;
        groups[2 * class_changes + mask_changes].add(all, called)?;
        total.add(all, called)?;
    }
    ensure!(total.all == expected, "edges differ from contig lengths");
    Ok((groups, total))
}

fn primary_edges(matrix: &[[u64; 25]], expected: u64) -> Result<Value> {
    let (groups, total) = boundary_counts(matrix, expected)?;
    Ok(json!({
        "all": total.all,
        "called_called": total.called_called,
        "touching_n": total.touching_n,
        "by_boundary": {
            "neither": groups[0],
            "mask_only": groups[1],
            "annotation_only": groups[2],
            "both": groups[3],
        },
    }))
}

// Every marked mask slot visits every physical edge slot once across all
// rotations. Each marked annotation edge contributes M overlaps across E shifts.
fn rotation_mean(edge_slots: u64, annotation_changes: u64, mask_changes: u64) -> BigRational {
    if edge_slots == 0 {
        return BigRational::from_integer(0.into());
    }
    let product = u128::from(annotation_changes) * u128::from(mask_changes);
    BigRational::new(product.into(), edge_slots.into())
}

fn exact(value: &BigRational) -> Value {
    json!({"numerator": value.numer().to_string(), "denominator": value.denom().to_string()})
}

fn boundary_rotation_control(atlas: &AtlasAdjacency) -> Result<Value> {
    let zero = BigRational::from_integer(0.into());
    let mut expected = zero.clone();
    let mut edge_slots = 0u64;
    let mut annotation_changes = 0;
    let mut mask_changes = 0;
    let mut observed_both = 0;
    let mut chromosomes = Vec::with_capacity(atlas.chromosomes.len());
    for chromosome in &atlas.chromosomes {
        let slots = chromosome.length.saturating_sub(1);
        let (groups, _) = boundary_counts(&chromosome.pairs.counts, slots)?;
        let both = groups[3].all;
        let a = groups[2].all + both;
        let m = groups[1].all + both;
        let mean = rotation_mean(slots, a, m);
        let comparison = match BigRational::from_integer(both.into()).cmp(&mean) {
            Ordering::Less => "below",
            Ordering::Equal => "equal",
            Ordering::Greater => "above",
        };
        chromosomes.push(json!({
            "name": chromosome.name,
            "edge_slots": slots,
            "annotation_changes": a,
            "mask_changes": m,
            "observed_both": both,
            "expected_both": exact(&mean),
            "observed_vs_expected": comparison,
        }));
        edge_slots = edge_slots
            .checked_add(slots)
            .context("edge total exceeds u64")?;
        // Each indicator total is bounded by the sum of edge slots.
        annotation_changes += a;
        mask_changes += m;
        observed_both += both;
        expected += mean;
    }
    let observed = BigRational::from_integer(observed_both.into());
    let ratio = (expected != zero).then(|| exact(&(observed / &expected)));
    Ok(json!({
        "selection": "post_hoc",
        "model": "within_chromosome_cyclic_rotation_of_mask_change_edge_indicators",
        "edge_slots": edge_slots,
        "annotation_changes": annotation_changes,
        "mask_changes": mask_changes,
        "observed_both": observed_both,
        "expected_both": exact(&expected),
        "observed_over_expected": ratio,
        "chromosomes": chromosomes,
    }))
}

// Each off-diagonal edge starts a new run in its right endpoint state.
// The first base of a nonempty chromosome starts one additional run.
fn chromosome_runs(counts: &[[u64; 25]], first: Option<usize>) -> Result<[u64; STATE_COUNT]> {
    let mut runs = [0u64; STATE_COUNT];
    if let Some(state) = first {
        runs[state] = 1;
    }
    for (row, histogram) in counts.iter().enumerate() {
        let to = row % STATE_COUNT;
        if row / STATE_COUNT != to {
            runs[to] = histogram
                .iter()
                .copied()
                .try_fold(runs[to], u64::checked_add)
                .context("state run count exceeds u64")?;
        }
    }
    Ok(runs)
}

fn run_fragmentation(atlas: &AtlasAdjacency, physical_edges: u64) -> Result<Value> {
    let mut totals = [0u64; STATE_COUNT];
    let mut occupied = [0u64; STATE_COUNT];
    let mut nonempty = 0u64;
    for chromosome in &atlas.chromosomes {
        let first = chromosome.pairs.first.as_ref().map(|end| end.state);
        nonempty += u64::from(first.is_some());
        let runs = chromosome_runs(&chromosome.pairs.counts, first)?;
        for (s, count) in runs.into_iter().enumerate() {
            totals[s] = totals[s]
                .checked_add(count)
                .context("run total exceeds u64")?;
            occupied[s] += u64::from(count > 0);
        }
    }

    let maximal_runs = totals
        .iter()
        .copied()
        .try_fold(0u64, u64::checked_add)
        .context("primary run total exceeds u64")?;
    // The diagonal cells are physical edges whose endpoints share a state.
    let within = atlas
        .total
        .iter()
        .step_by(STATE_COUNT + 1)
        .flatten()
        .copied()
        .try_fold(0u64, u64::checked_add)
        .context("within-state edges exceed u64")?;
    let changes = physical_edges
        .checked_sub(within)
        .context("invalid edge total")?;
    ensure!(
        maximal_runs.checked_sub(nonempty) == Some(changes),
        "maximal runs disagree with state-boundary transitions"
    );
    let occupied_states: u64 = occupied.iter().sum();
    let states: Vec<_> = atlas
        .state_order
        .iter()
        .enumerate()
        .map(|(s, state)| {
            json!({
                "class": state.class.name(),
                "masked": state.masked,
                "maximal_runs": totals[s],
                "occupied_chromosomes": occupied[s],
                "synthetic_joins": totals[s] - occupied[s],
            })
        })
        .collect();
    Ok(json!({
        "maximal_runs": maximal_runs,
        "occupied_chromosome_states": occupied_states,
        "synthetic_joins": maximal_runs - occupied_states,
        "nonempty_chromosomes": nonempty,
        "true_boundary_changes": changes,
        "states": states,
    }))
}

fn analyze(report: &Report) -> Result<Value> {
    ensure!(
        report.schema_version == 1 && report.operation == "atlas_adjacency",
        "expected a schema v1 atlas adjacency report"
    );
    let digest = report.reference["sha256"]
        .as_str()
        .context("missing reference SHA-256")?;
    ensure!(
        digest.len() == 64 && digest.bytes().all(|b| b.is_ascii_hexdigit()),
        "invalid reference SHA-256"
    );
    let atlas = &report.adjacency;
    atlas.validate()?;
    let expected = atlas
        .chromosomes
        .iter()
        .map(|c| c.length.saturating_sub(1))
        .try_fold(0u64, u64::checked_add)
        .context("primary edge total exceeds u64")?;
    let edges = primary_edges(&atlas.total, expected)?;
    let runs = run_fragmentation(atlas, expected)?;
    let nuclear: Vec<_> = atlas
        .chromosomes
        .iter()
        .filter(|c| c.name != "chrM")
        .collect();
    let names: Vec<_> = nuclear.iter().map(|c| c.name.as_str()).collect();
    let mut states = Vec::new();
    for (i, state) in atlas.state_order.iter().enumerate() {
        let diagonal = i * atlas.state_order.len() + i;
        let rows = nuclear.iter().map(|c| &c.pairs.counts[diagonal]);
        states.push(summarize_state(state, rows)?);
    }
    let comparisons: Vec<_> = states
        .chunks_exact(2)
        .map(|pair| compare_masks(&names, &pair[0], &pair[1]))
        .collect();
    Ok(json!({
        "schema_version": 1,
        "operation": "atlas_adjacency_study",
        "reference": report.reference,
        "atlas": atlas.atlas,
        "nuclear_chromosomes": names,
        "nuclear_word_comparisons": names.len() * states.len() * 16,
        "primary_edges": edges,
        "run_fragmentation": runs,
        "boundary_rotation_control": boundary_rotation_control(atlas)?,
        "states": states,
        "masked_vs_unmasked_cg": comparisons,
    }))
}

fn main() -> Result<()> {
    let mut args = env::args_os().skip(1);
    let path = args.next().context("usage: adjacency_study COUNTS.json")?;
    ensure!(args.next().is_none(), "expected one report path");
    let report = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    println!("{}", serde_json::to_string_pretty(&analyze(&report)?)?);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use genome_atlas::AnnotationClass;

    #[test]
    fn pool_marginals_before_estimating_and_retain_each_direction() -> Result<()> {
        let state = AdjacencyState {
            class: AnnotationClass::Cds,
            masked: false,
        };
        let mut first = [0; 25];
        first[7] = 2; // CG
        let mut second = [0; 25];
        second[5] = 2; // CA
        second[2] = 2; // AG
        second[24] = 8; // NN
        let empty = [0; 25];
        let summary = summarize_state(&state, [&first, &second, &empty].into_iter())?;
        assert_eq!(summary.words["CG"].per_chromosome, "=<?");
        let masked = AdjacencyState {
            masked: true,
            ..state
        };
        let other = summarize_state(&masked, [&second, &first, &empty].into_iter())?;
        let comparison = compare_masks(&["a", "b", "c"], &summary, &other);
        assert_eq!(comparison["masked_lower"], json!(["a"]));
        assert_eq!(comparison["masked_higher"], json!(["b"]));
        assert_eq!(comparison["undefined"], json!(["c"]));
        assert_eq!(summary.pooled_nuclear_cg["observed"], 2);
        assert_eq!(summary.pooled_nuclear_cg["called_called"], 6);
        assert_eq!(summary.pooled_nuclear_cg["left_c"], 4);
        assert_eq!(summary.pooled_nuclear_cg["right_g"], 4);
        assert_eq!(
            summary.pooled_nuclear_cg["ratio"],
            json!({"numerator": "3", "denominator": "4"})
        );
        Ok(())
    }

    #[test]
    fn rotation_mean_matches_all_shifts_of_clustered_indicators() {
        let annotation = [true, false, true, false, false];
        let mask = [false, true, true, false, true];
        let slots = annotation.len();
        let overlaps: Vec<_> = (0..slots)
            .map(|shift| {
                (0..slots)
                    .filter(|&i| annotation[i] && mask[(i + shift) % slots])
                    .count()
            })
            .collect();
        assert_eq!(overlaps, [1, 1, 2, 0, 2]);
        let sum = overlaps.iter().sum::<usize>();
        assert_eq!(
            rotation_mean(5, 2, 3),
            BigRational::new(sum.into(), slots.into())
        );
        let zero = BigRational::from_integer(0.into());
        assert_eq!(rotation_mean(0, 0, 0), zero);
        assert_eq!(rotation_mean(5, 0, 3), zero);
    }

    #[test]
    fn state_reentries_start_new_runs_and_contigs_start_separately() -> Result<()> {
        // State path 0,0,1,0,2,1,0. N endpoints also mark genuine transitions.
        let mut matrix = [[0; 25]; STATE_COUNT * STATE_COUNT];
        matrix[0][6] = 1;
        matrix[1][24] = 1;
        matrix[STATE_COUNT][20] = 2;
        matrix[2][0] = 1;
        matrix[2 * STATE_COUNT + 1][4] = 1;
        assert_eq!(chromosome_runs(&matrix, Some(0))?, [3, 2, 1, 0, 0, 0, 0, 0]);
        // A singleton on a second chromosome occupies state 0 with one run.
        // Joining its run to those of the first chromosome would overcount.
        let empty = [[0; 25]; STATE_COUNT * STATE_COUNT];
        assert_eq!(chromosome_runs(&empty, Some(0))?, [1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(chromosome_runs(&empty, None)?, [0; STATE_COUNT]);
        Ok(())
    }

    #[test]
    fn edge_partition_counts_one_or_two_n_endpoints_once() -> Result<()> {
        let mut matrix = [[0; 25]; 64];
        matrix[0][24] = 11; // same state, NN
        matrix[1][7] = 2; // mask only, CG
        matrix[2][20] = 3; // annotation only, NA
        matrix[3][4] = 5; // both, AN
        let edges = primary_edges(&matrix, 21)?;
        assert_eq!(edges["called_called"], 2);
        assert_eq!(edges["touching_n"], 19);
        let by = &edges["by_boundary"];
        assert_eq!(by["neither"]["touching_n"], 11);
        assert_eq!(by["mask_only"]["called_called"], 2);
        assert_eq!(by["annotation_only"]["touching_n"], 3);
        assert_eq!(by["both"]["touching_n"], 5);
        assert!(primary_edges(&matrix, 20).is_err());
        Ok(())
    }
}
