//! Building storms from a reference genome.

use crate::config::Params;
use crate::io::{Genome, GenomeIndex};
use crate::kmer::reverse_complement;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Storm {
    /// Index of the contig in the reference.
    pub contig: usize,
    /// Seed k-mer of each cloud; `None` if it is not all `ACGT` and so cannot match.
    pub clouds: Vec<Option<u64>>,
    /// Other k-mers of each cloud; empty if clouds are not expanded.
    pub variants: Vec<Vec<u64>>,
    /// Index of the seed cloud, from which matching extends outwards.
    pub seed_cloud: usize,
    /// Reference position reported for the storm: k-mer offset within the contig.
    pub ref_pos: usize,
}

impl Storm {
    /// The seed of a cloud and its variants.
    pub fn kmers(&self, cloud: usize) -> impl Iterator<Item = u64> + '_ {
        let variants = self.variants.get(cloud).map_or(&[][..], Vec::as_slice);
        // Without a usable seed there are no variants either.
        self.clouds[cloud]
            .into_iter()
            .flat_map(move |seed| std::iter::once(seed).chain(variants.iter().copied()))
    }

    /// Number of clouds that can match.
    pub fn usable_clouds(&self) -> usize {
        self.clouds.iter().flatten().count()
    }

    /// Number of usable clouds that can start a hit.
    pub fn starting_clouds(&self, params: &Params) -> usize {
        let starts = |(i, cloud): &(usize, &Option<u64>)| {
            cloud.is_some() && i.abs_diff(self.seed_cloud) as i64 <= params.extend_to_side
        };
        self.clouds.iter().enumerate().filter(starts).count()
    }

    /// Whether the storm could have a hit, given a perfect copy of itself.
    fn searchable(&self, params: &Params) -> bool {
        self.usable_clouds() >= params.good_min && self.starting_clouds(params) > 0
    }
}

/// Splits each contig into storms of adjacent non-overlapping k-mers, seeded in the middle.
///
/// Also returns the number of storms left out because they are too short, or have too many
/// ambiguous bases, to ever have a hit.
pub fn seed_storms(genome: &Genome, params: &Params) -> (Vec<Storm>, usize) {
    let mut storms = vec![];
    let mut unsearchable = 0;
    for (contig, c) in genome.contigs.iter().enumerate() {
        for (i, clouds) in c.seeds.chunks(params.storm_size).enumerate() {
            let seed_cloud = clouds.len() / 2;
            let storm = Storm {
                contig,
                clouds: clouds.to_vec(),
                variants: vec![],
                seed_cloud,
                ref_pos: (i * params.storm_size + seed_cloud) * params.k,
            };
            if storm.searchable(params) {
                storms.push(storm);
            } else {
                unsearchable += 1;
            }
        }
    }
    (storms, unsearchable)
}

/// Makes clouds unusable that occur more than `limit` times in the target, on both strands.
///
/// Returns the remaining storms, the number that can no longer have a hit, and the number of
/// clouds made unusable.
pub fn mask_frequent(
    storms: &[Storm],
    target: &GenomeIndex,
    limit: usize,
    params: &Params,
) -> (Vec<Storm>, usize, usize) {
    let mut masked = 0;
    let mut out = vec![];
    for storm in storms {
        let mut storm = storm.clone();
        let count = |kmer: u64| {
            let reverse = reverse_complement(kmer, params.k);
            target.positions.get(kmer).len() + target.positions.get(reverse).len()
        };
        for variants in &mut storm.variants {
            variants.retain(|&kmer| count(kmer) <= limit);
        }
        for cloud in &mut storm.clouds {
            if cloud.is_some_and(|kmer| count(kmer) > limit) {
                *cloud = None;
                masked += 1;
            }
        }
        if storm.searchable(params) {
            out.push(storm);
        }
    }
    let lost = storms.len() - out.len();
    (out, lost, masked)
}

/// Splits contigs like the original.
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
                variants: vec![],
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
    fn default_seed_is_in_the_middle() {
        // 30 k-mers of one contig: storms of 20 and 10 clouds, using the last k-mer.
        let genome = Genome {
            name: String::new(),
            sequence_length: 0,
            contigs: vec![crate::io::Contig {
                seq: vec![],
                name: String::new(),
                total: 0,
                seeds: (0..30).map(Some).collect(),
            }],
            index: crate::io::Index::Compat(vec![]),
            warnings: vec![],
        };
        let params = Params {
            storm_size: 20,
            ..Default::default()
        };
        let (storms, unsearchable) = seed_storms(&genome, &params);
        let got: Vec<_> = storms.iter().map(|s| (s.seed_cloud, s.ref_pos)).collect();
        assert_eq!(got, [(10, 120), (5, 300)]);
        assert_eq!((storms[1].usable_clouds(), unsearchable), (10, 0));
    }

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
