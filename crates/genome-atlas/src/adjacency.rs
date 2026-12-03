//! Forward, linear adjacent-base counts across the annotation and mask partitions.
use crate::{composition::AtlasIdentity, primary, AnnotationClass, Atlas};
use anyhow::{ensure, Context, Result};
use genome_data::twobit::{PartitionPairCounts, TwoBitReference, PAIR_BASE_ORDER};
use serde::{Deserialize, Serialize};
use std::io::{Read, Seek};

mod opportunity;
pub use opportunity::CalledPairTable;

const BASE_COUNT: usize = PAIR_BASE_ORDER.len();
const CLASS_COUNT: usize = AnnotationClass::ALL.len();
pub const STATE_COUNT: usize = 2 * CLASS_COUNT;

/// Endpoint state for the adjacency matrix. The annotation class index is
/// doubled, then the soft-mask bit is added.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct AdjacencyState {
    pub class: AnnotationClass,
    pub masked: bool,
}

#[derive(Debug, Deserialize, Serialize)]
pub struct ChromosomeAdjacency {
    pub name: String,
    pub length: u64,
    #[serde(flatten)]
    pub pairs: PartitionPairCounts,
}

/// Rows are ordered pairs of state indices and columns are ordered pairs of
/// base indices. The left endpoint is the slower-varying index on both axes.
#[derive(Debug, Deserialize, Serialize)]
pub struct AtlasAdjacency {
    pub atlas: AtlasIdentity,
    pub base_order: String,
    pub state_order: [AdjacencyState; STATE_COUNT],
    pub chromosomes: Vec<ChromosomeAdjacency>,
    pub total: Vec<[u64; 25]>,
}

fn state_order() -> [AdjacencyState; STATE_COUNT] {
    std::array::from_fn(|i| AdjacencyState {
        class: AnnotationClass::ALL[i / 2],
        masked: i % 2 == 1,
    })
}

// Each bit identifies one of the 40 annotation, mask and base combinations.
// Every observed endpoint must belong to the chromosome's single walk.
fn connected_to_first(neighbors: &[u64], first: usize) -> bool {
    let mut visited = 0u64;
    let mut pending = 1u64 << first;
    while pending != 0 {
        let vertex = pending.trailing_zeros() as usize;
        visited |= 1u64 << vertex;
        pending = (pending | neighbors[vertex]) & !visited;
    }
    neighbors.iter().all(|&adjacent| adjacent & !visited == 0)
}

impl ChromosomeAdjacency {
    fn accumulate_checked(&self, total: &mut [[u64; 25]]) -> Result<()> {
        let name = &self.name;
        ensure!(
            self.pairs.counts.len() == total.len(),
            "{name}: expected one matrix row per ordered state pair"
        );
        let mut mass = 0u128;
        let mut outgoing = [0u128; STATE_COUNT * BASE_COUNT];
        let mut incoming = [0u128; STATE_COUNT * BASE_COUNT];
        let mut neighbors = [0u64; STATE_COUNT * BASE_COUNT];
        for (row_index, (row, sum)) in self.pairs.counts.iter().zip(total).enumerate() {
            let left = row_index / STATE_COUNT * BASE_COUNT;
            let right = row_index % STATE_COUNT * BASE_COUNT;
            for (column, (&count, cell)) in row.iter().zip(sum).enumerate() {
                if count == 0 {
                    continue;
                }
                *cell = cell
                    .checked_add(count)
                    .context("adjacency total overflow")?;
                let from = left + column / BASE_COUNT;
                let to = right + column % BASE_COUNT;
                let n = u128::from(count);
                outgoing[from] += n;
                incoming[to] += n;
                neighbors[from] |= 1u64 << to;
                neighbors[to] |= 1u64 << from;
                mass += n;
            }
        }
        ensure!(
            mass == u128::from(self.length.saturating_sub(1)),
            "{name}: pair counts disagree with chromosome length"
        );
        match (&self.pairs.first, &self.pairs.last) {
            (None, None) if self.length == 0 => Ok(()),
            (Some(first), Some(last)) if self.length > 0 => {
                ensure!(
                    first.state < STATE_COUNT
                        && last.state < STATE_COUNT
                        && first.base < BASE_COUNT
                        && last.base < BASE_COUNT,
                    "{name}: invalid first or last endpoint"
                );
                let start = first.state * BASE_COUNT + first.base;
                let end = last.state * BASE_COUNT + last.base;
                ensure!(
                    self.length == 1 || (outgoing[start] > 0 && incoming[end] > 0),
                    "{name}: first or last endpoint is absent from the counted pairs"
                );
                incoming[start] += 1;
                outgoing[end] += 1;
                ensure!(incoming == outgoing, "{name}: endpoint marginals disagree");
                ensure!(
                    connected_to_first(&neighbors, start),
                    "{name}: disconnected endpoint graph"
                );
                Ok(())
            }
            _ => anyhow::bail!("{name}: first and last endpoints disagree with chromosome length"),
        }
    }
}

impl AtlasAdjacency {
    /// Check decoding order, source metadata, chromosome dimensions, grand
    /// totals, endpoint marginals and connectivity of each chromosome's pairs.
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.base_order == PAIR_BASE_ORDER && self.state_order == state_order(),
            "unknown adjacency matrix base or state order"
        );
        ensure!(
            self.atlas.assembly == "GRCh38/hg38"
                && self.atlas.annotation == "ncbiRefSeqCurated"
                && self.atlas.coordinate_system == "zero-based half-open",
            "unsupported adjacency atlas identity"
        );
        for digest in [&self.atlas.manifest_sha256, &self.atlas.catalog_sha256] {
            ensure!(
                digest.len() == 64 && digest.bytes().all(|b| b.is_ascii_hexdigit()),
                "invalid adjacency atlas digest"
            );
        }
        let primary = primary();
        ensure!(
            self.chromosomes.len() == primary.len(),
            "expected the 25 primary chromosomes"
        );
        let mut calculated = vec![[0; 25]; STATE_COUNT * STATE_COUNT];
        for (row, name) in self.chromosomes.iter().zip(primary) {
            ensure!(row.name == name, "expected {name} in primary order");
            row.accumulate_checked(&mut calculated)?;
        }
        ensure!(self.total == calculated, "adjacency grand totals disagree");
        Ok(())
    }
}

impl Atlas {
    /// Count every consecutive pair on each primary chromosome, including
    /// pairs containing N and pairs that cross annotation or mask boundaries.
    /// Each nonempty contig of length L contributes L − 1 pairs.
    pub fn sequence_adjacency<R: Read + Seek>(
        &self,
        reference: &mut TwoBitReference<R>,
    ) -> Result<AtlasAdjacency> {
        let atlas = self.checked_reference_identity(reference)?;
        let mut chromosomes = Vec::with_capacity(self.chromosomes().len());
        let mut total = vec![[0u64; 25]; STATE_COUNT * STATE_COUNT];
        for chromosome in self.chromosomes() {
            let runs = self.annotation_runs(&chromosome.name)?;
            let pairs = reference.partition_pair_counts::<CLASS_COUNT>(&chromosome.name, &runs)?;
            let row = ChromosomeAdjacency {
                name: chromosome.name.clone(),
                length: chromosome.length,
                pairs,
            };
            row.accumulate_checked(&mut total)?;
            chromosomes.push(row);
        }
        Ok(AtlasAdjacency {
            atlas,
            base_order: PAIR_BASE_ORDER.to_owned(),
            state_order: state_order(),
            chromosomes,
            total,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use genome_data::twobit::PairEndpoint;

    #[test]
    fn adjacent_state_labels_follow_annotation_and_mask_indices() {
        for (i, state) in state_order().into_iter().enumerate() {
            assert_eq!(2 * state.class.index() + usize::from(state.masked), i);
            assert_eq!(
                serde_json::to_value(state.class).unwrap(),
                state.class.name()
            );
        }
    }

    #[test]
    fn pair_mass_and_terminal_base_marginals_are_checked() {
        let mut counts = vec![[0; 25]; STATE_COUNT * STATE_COUNT];
        counts[7][7] = 1; // C in state 0, followed by G in state 7.
        let mut row = ChromosomeAdjacency {
            name: "chr1".into(),
            length: 2,
            pairs: PartitionPairCounts {
                counts,
                first: Some(PairEndpoint { state: 0, base: 1 }),
                last: Some(PairEndpoint { state: 7, base: 2 }),
            },
        };
        let mut total = vec![[0; 25]; STATE_COUNT * STATE_COUNT];
        row.accumulate_checked(&mut total).unwrap();
        assert_eq!(total, row.pairs.counts);
        row.pairs.last = Some(PairEndpoint { state: 7, base: 3 });
        assert!(row.accumulate_checked(&mut total).is_err());
        row.length = 3;
        assert!(row.accumulate_checked(&mut total).is_err());
    }

    #[test]
    fn balanced_disconnected_cycle_cannot_belong_to_a_linear_chromosome() {
        let mut counts = vec![[0; 25]; STATE_COUNT * STATE_COUNT];
        counts[0][1] = 1; // A to C
        counts[0][12] = 1; // Separate G to G
        let row = ChromosomeAdjacency {
            name: "chr1".into(),
            length: 3,
            pairs: PartitionPairCounts {
                counts,
                first: Some(PairEndpoint { state: 0, base: 0 }),
                last: Some(PairEndpoint { state: 0, base: 1 }),
            },
        };
        let mut total = vec![[0; 25]; STATE_COUNT * STATE_COUNT];
        let error = row.accumulate_checked(&mut total).unwrap_err();
        assert!(error.to_string().contains("disconnected endpoint graph"));
    }
}
