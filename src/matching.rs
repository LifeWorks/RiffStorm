//! Finding storm hits in a target genome.

use crate::config::Params;
use crate::io::Genome;
use crate::kmer::{reverse_complement, PositionIndex};
use crate::storm::Storm;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Strand {
    Plus,
    Minus,
}

impl std::fmt::Display for Strand {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(match self {
            Strand::Plus => "+",
            Strand::Minus => "-",
        })
    }
}

/// A region of the target that is probably homologous to a storm.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hit {
    /// Index of the storm in the tempest.
    pub storm: usize,
    /// Index of the contig in the target.
    pub contig: usize,
    /// Strand of the target that matches the storm.
    pub strand: Strand,
    /// Position of the first match found, searching outwards from the seed cloud. On either
    /// strand this is the lowest coordinate of the matching k-mer.
    pub location: i64,
    /// Distinct clouds that matched.
    pub clouds: usize,
    /// Matched positions, capped at the storm size.
    pub matches: usize,
}

/// Finds hits on both strands, in order of storm, target contig, location and strand.
///
/// `good_min` applies to distinct clouds.
pub fn find_hits(storms: &[Storm], target: &Genome, params: &Params) -> Vec<Hit> {
    let mut hits = vec![];
    let mut candidates = vec![];
    for (id, storm) in storms.iter().enumerate() {
        for (contig, c) in target.contigs.iter().enumerate() {
            let first = hits.len();
            for strand in [Strand::Plus, Strand::Minus] {
                candidates.clear();
                search_storm(storm, &c.index, params, strand, &mut candidates);
                hits.extend(
                    candidates
                        .iter()
                        .filter(|c| c.clouds >= params.good_min)
                        .map(|c| c.hit(id, contig, strand, params)),
                );
            }
            hits[first..].sort_by_key(|h: &Hit| (h.location, h.strand));
        }
    }
    hits
}

pub fn find_hits_compat(storms: &[Storm], target: &Genome, params: &Params) -> Vec<Hit> {
    let mut hits = vec![];
    let mut candidates = vec![];
    for (contig, c) in target.contigs.iter().enumerate() {
        for (id, storm) in storms.iter().enumerate() {
            candidates.clear();
            search_storm(storm, &c.index, params, Strand::Plus, &mut candidates);
            hits.extend(
                candidates
                    .iter()
                    .filter(|c| c.matches >= params.good_min)
                    .map(|c| c.hit(id, contig, Strand::Plus, params)),
            );
        }
    }
    hits
}

struct Candidate {
    location: i64,
    matches: usize,
    clouds: usize,
    last_cloud: usize,
}

impl Candidate {
    fn hit(&self, storm: usize, contig: usize, strand: Strand, params: &Params) -> Hit {
        Hit {
            storm,
            contig,
            strand,
            location: self.location,
            clouds: self.clouds,
            matches: self.matches.min(params.storm_size),
        }
    }
}

/// Visits clouds in the order seed, +1, -1, +2, -2, ... up to half the storm on each side.
///
/// The order matters: the first match found fixes a candidate's location. In compat mode the
/// seed of a short last storm is off centre and some clouds are never visited, as in the original.
///
/// On the minus strand, positions of a k-mer are visited in descending order, so that reversing
/// the target gives the same hits, mirrored.
fn search_storm(
    storm: &Storm,
    index: &PositionIndex,
    params: &Params,
    strand: Strand,
    out: &mut Vec<Candidate>,
) {
    let mut visit = |cloud: usize, distance: i64| {
        let may_start = params.extend_to_side >= distance;
        let Some(kmer) = storm.clouds[cloud] else {
            return;
        };
        let positions = match strand {
            Strand::Plus => index.get(kmer),
            Strand::Minus => index.get(reverse_complement(kmer, params.k)),
        };
        for i in 0..positions.len() {
            let pos = match strand {
                Strand::Plus => positions[i],
                Strand::Minus => positions[positions.len() - 1 - i],
            };
            let mut joined = false;
            for c in out.iter_mut() {
                // A position joins every candidate in range, not just the closest.
                if (c.location - pos).abs() < params.boundary {
                    c.matches += 1;
                    c.clouds += usize::from(c.last_cloud != cloud);
                    c.last_cloud = cloud;
                    joined = true;
                }
            }
            if !joined && may_start {
                out.push(Candidate {
                    location: pos,
                    matches: 1,
                    clouds: 1,
                    last_cloud: cloud,
                });
            }
        }
    };
    visit(storm.seed_cloud, 0);
    for i in 1..=storm.clouds.len() / 2 {
        if storm.seed_cloud + i < storm.clouds.len() {
            visit(storm.seed_cloud + i, i as i64);
        }
        if i <= storm.seed_cloud {
            visit(storm.seed_cloud - i, i as i64);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn search(
        clouds: Vec<u64>,
        seed_cloud: usize,
        occ: Vec<(u64, i64)>,
        p: Params,
    ) -> Vec<(i64, usize)> {
        let storm = Storm {
            contig: 0,
            clouds: clouds.into_iter().map(Some).collect(),
            seed_cloud,
            ref_pos: 0,
        };
        let mut out = vec![];
        search_storm(&storm, &PositionIndex::new(occ), &p, Strand::Plus, &mut out);
        out.iter().map(|c| (c.location, c.matches)).collect()
    }

    #[test]
    fn far_clouds_count_but_do_not_start_hits() {
        let p = Params {
            boundary: 100,
            extend_to_side: 1,
            ..Default::default()
        };
        let clouds = vec![10, 11, 12, 13, 14];
        // Cloud 10 is two away from the seed: it joins the hit at 50 but starts none at 900.
        let hits = search(clouds, 2, vec![(12, 50), (10, 20), (10, 900), (13, 500)], p);
        assert_eq!(hits, [(50, 2), (500, 1)]);
    }

    #[test]
    fn a_position_joins_every_hit_in_range() {
        let p = Params {
            boundary: 100,
            ..Default::default()
        };
        // 0 and 100 are not within the (exclusive) boundary; 50 is within reach of both.
        let hits = search(vec![1, 2, 3], 1, vec![(2, 0), (2, 100), (3, 50)], p);
        assert_eq!(hits, [(0, 2), (100, 2)]);
    }
}
