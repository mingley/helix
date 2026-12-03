//! Count forward neighbors on the physical coordinate axis of a twoBit contig.
use super::{base_index, TwoBitReference};
use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::{
    io::{Read, Seek},
    ops::Range,
};

/// Base indices used by endpoints and matrix columns.
pub const PAIR_BASE_ORDER: &str = "ACGTN";
const TCAG_TO_ACGT: [usize; 4] = [3, 1, 0, 2];
const UNKNOWN: usize = 4;

/// One base, with its annotation class and soft-mask stratum encoded in state.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct PairEndpoint {
    /// Twice the class index plus one for a masked position, or zero for unmasked.
    pub state: usize,
    /// Index in [`PAIR_BASE_ORDER`].
    pub base: usize,
}

/// Adjacent-pair matrix and terminal bases of one linear contig.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct PartitionPairCounts {
    /// Row = left state × number of states + right state.
    /// Column = left base × 5 + right base.
    pub counts: Vec<[u64; 25]>,
    /// First and last are both absent for a zero-length contig.
    pub first: Option<PairEndpoint>,
    pub last: Option<PairEndpoint>,
}

impl<R: Read + Seek> TwoBitReference<R> {
    /// Count every ordered pair of consecutive positions on this contig.
    ///
    /// Runs follow [`Self::partition_base_counts`]. Each of the N annotation
    /// classes contributes two states, unmasked then masked. Includes all
    /// pairs crossing a run, mask, N-block or packed-buffer boundary.
    /// The sum of all cells is the contig length minus one for nonempty DNA.
    pub fn partition_pair_counts<const N: usize>(
        &mut self,
        name: &str,
        runs: &[(u64, usize)],
    ) -> Result<PartitionPairCounts> {
        let states = N.checked_mul(2).context("pair state count overflows")?;
        let rows = states
            .checked_mul(states)
            .context("pair matrix overflows")?;
        let mut counts = Vec::new();
        counts.try_reserve_exact(rows)?;
        counts.resize(rows, [0; 25]);
        let mut called = Vec::new();
        called.try_reserve_exact(states)?;
        called.resize_with(states, CalledPairs::new);

        let mut result = PartitionPairCounts {
            counts,
            first: None,
            last: None,
        };
        self.visit_partition::<N, 2>(name, runs, |chunk, span, class, masked, is_n| {
            let state = 2 * class + usize::from(masked);
            let (first, last) = if is_n {
                result.counts[state * states + state][5 * UNKNOWN + UNKNOWN] +=
                    (span.len() - 1) as u64;
                (UNKNOWN, UNKNOWN)
            } else {
                called[state].add_span(chunk, span)
            };
            if let Some(prev) = result.last {
                result.counts[prev.state * states + state][5 * prev.base + first] += 1;
            } else {
                result.first = Some(PairEndpoint { state, base: first });
            }
            result.last = Some(PairEndpoint { state, base: last });
        })?;
        for (state, histogram) in called.into_iter().enumerate() {
            histogram.finish(&mut result.counts[state * states + state]);
        }
        Ok(result)
    }
}

// Inside a homogeneous called span, each complete byte supplies the same
// three internal pairs wherever it occurs. Accumulate its frequency once,
// tally its incoming pair, and expand the byte histogram once per state.
struct CalledPairs {
    bytes: [u64; 256],
    edges: [u64; 16],
}

impl CalledPairs {
    fn new() -> Self {
        Self {
            bytes: [0; 256],
            edges: [0; 16],
        }
    }

    fn add_span(&mut self, packed: &[u8], span: Range<usize>) -> (usize, usize) {
        let first = base_index(packed[span.start / 4], span.start % 4);
        let mut last = first;
        let next = span.start + 1;
        let aligned = next.next_multiple_of(4).min(span.end);
        let middle_end = aligned + (span.end - aligned) / 4 * 4;

        self.add_fringe(packed, next..aligned, &mut last);
        for &byte in &packed[aligned / 4..middle_end / 4] {
            let code = usize::from(byte);
            self.bytes[code] += 1;
            self.edges[last * 4 + (code >> 6)] += 1;
            last = code & 3;
        }
        self.add_fringe(packed, middle_end..span.end, &mut last);
        (TCAG_TO_ACGT[first], TCAG_TO_ACGT[last])
    }

    fn add_fringe(&mut self, packed: &[u8], span: Range<usize>, last: &mut usize) {
        for pos in span {
            let base = base_index(packed[pos / 4], pos % 4);
            self.edges[*last * 4 + base] += 1;
            *last = base;
        }
    }

    fn finish(mut self, row: &mut [u64; 25]) {
        for (code, frequency) in self.bytes.into_iter().enumerate() {
            self.edges[code >> 4] += frequency;
            self.edges[(code >> 2) & 15] += frequency;
            self.edges[code & 15] += frequency;
        }
        for (pair, frequency) in self.edges.into_iter().enumerate() {
            let left = TCAG_TO_ACGT[pair / 4];
            let right = TCAG_TO_ACGT[pair % 4];
            row[left * 5 + right] += frequency;
        }
    }
}
