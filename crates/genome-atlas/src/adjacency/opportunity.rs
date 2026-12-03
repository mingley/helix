//! Marginal counts among edges with A, C, G or T at both endpoints.
use anyhow::{Context, Result};

/// A called 4-by-4 table extracted from a forward A/C/G/T/N pair histogram.
pub struct CalledPairTable {
    observed: [[u64; 4]; 4],
    pub called_edges: u64,
    pub left: [u64; 4],
    pub right: [u64; 4],
}

impl CalledPairTable {
    pub fn new(pairs: &[u64; 25]) -> Result<Self> {
        let mut table = Self {
            observed: [[0; 4]; 4],
            called_edges: 0,
            left: [0; 4],
            right: [0; 4],
        };
        for (i, row) in pairs.chunks_exact(5).take(4).enumerate() {
            for (j, &count) in row.iter().take(4).enumerate() {
                table.called_edges = table
                    .called_edges
                    .checked_add(count)
                    .context("called edge count exceeds u64")?;
                // Each marginal is bounded by the checked running total.
                table.left[i] += count;
                table.right[j] += count;
                table.observed[i][j] = count;
            }
        }
        Ok(table)
    }

    /// Reduced O*T/(L*R) for A/C/G/T indices 0 through 3. Zero opportunity
    /// or a noncalled index gives None. Positive opportunity and no
    /// observations gives Some((0, 1)).
    pub fn ratio(&self, left: usize, right: usize) -> Option<(u128, u128)> {
        let denominator = u128::from(*self.left.get(left)?) * u128::from(*self.right.get(right)?);
        if denominator == 0 {
            return None;
        }
        let numerator = u128::from(self.observed[left][right]) * u128::from(self.called_edges);
        let (mut a, mut b) = (numerator, denominator);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        Some((numerator / a, denominator / a))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn opportunities_ignore_either_n_and_distinguish_zero_from_undefined() -> Result<()> {
        let mut pairs = [0; 25];
        pairs[0] = 1; // AA
        pairs[7] = 2; // CG
        pairs[9] = 17; // CN
        pairs[22] = 23; // NG
        let table = CalledPairTable::new(&pairs)?;
        assert_eq!(table.called_edges, 3);
        assert_eq!(table.left, [1, 2, 0, 0]);
        assert_eq!(table.right, [1, 0, 2, 0]);
        assert_eq!(table.ratio(1, 2), Some((3, 2)));
        assert_eq!(table.ratio(0, 2), Some((0, 1)));
        assert_eq!(table.ratio(3, 2), None);
        assert_eq!(table.ratio(4, 2), None);
        Ok(())
    }

    #[test]
    fn largest_single_cell_has_unit_ratio_and_overflow_is_rejected() -> Result<()> {
        let mut pairs = [0; 25];
        pairs[7] = u64::MAX;
        assert_eq!(CalledPairTable::new(&pairs)?.ratio(1, 2), Some((1, 1)));
        pairs[0] = 1;
        assert!(CalledPairTable::new(&pairs).is_err());
        Ok(())
    }
}
