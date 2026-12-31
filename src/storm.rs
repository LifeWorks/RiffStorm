//! Building storms from a reference genome.

use crate::config::Params;
use crate::io::Genome;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Storm {
    /// Index of the contig in the reference.
    pub contig: usize,
    /// Seed k-mer of each cloud.
    pub clouds: Vec<u64>,
    /// Index of the seed cloud, from which matching extends outwards.
    pub seed_cloud: usize,
    /// Reference position reported for the storm: k-mer offset within the contig.
    pub ref_pos: usize,
}

/// Splits each contig into storms of adjacent non-overlapping k-mers.
///
/// As in the original, the last k-mer of a contig is never used.
pub fn seed_storms_compat(genome: &Genome, params: &Params) -> Vec<Storm> {
    let k = params.k;
    let mut storms = vec![];
    for (contig, c) in genome.contigs.iter().enumerate() {
        // Seed i is at offset i * k, and is used while i * k + k < total.
        let usable = c.total.saturating_sub(1) / k;
        for (i, clouds) in c.seeds[..usable].chunks(params.storm_size).enumerate() {
            let first = i * params.storm_size;
            let (seed_cloud, ref_cloud) = seed_position_compat(clouds.len(), params.storm_size);
            storms.push(Storm {
                contig,
                clouds: clouds.to_vec(),
                seed_cloud,
                ref_pos: (first + ref_cloud) * k,
            });
        }
    }
    storms
}

/// Returns the seed cloud and the cloud whose position is reported.
///
/// If the usual seed is the last cloud or beyond it, the original uses the second to last
/// cloud as seed but reports the position of the last one.
fn seed_position_compat(clouds: usize, storm_size: usize) -> (usize, usize) {
    let seed = storm_size / 2;
    if seed + 1 >= clouds {
        (clouds.saturating_sub(2), clouds - 1)
    } else {
        (seed, seed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_storms_move_the_seed() {
        assert_eq!(seed_position_compat(100, 100), (50, 50));
        assert_eq!(seed_position_compat(52, 100), (50, 50));
        assert_eq!(seed_position_compat(51, 100), (49, 50));
        assert_eq!(seed_position_compat(2, 100), (0, 1));
        assert_eq!(seed_position_compat(1, 100), (0, 0));
        assert_eq!(seed_position_compat(1, 1), (0, 0));
        assert_eq!(seed_position_compat(2, 2), (0, 1));
    }
}
