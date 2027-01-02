//! Finding storm hits in a target genome.

use crate::config::Params;
use crate::io::GenomeIndex;
use crate::kmer::{reverse_complement, PositionIndex};
use crate::storm::Storm;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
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
pub fn find_hits(storms: &[Storm], target: &GenomeIndex, params: &Params) -> Vec<Hit> {
    let mut hits = vec![];
    let mut candidates = vec![];
    for (id, storm) in storms.iter().enumerate() {
        let first = hits.len();
        for strand in [Strand::Plus, Strand::Minus] {
            candidates.clear();
            search_genome(storm, target, params, strand, &mut candidates);
            hits.extend(
                candidates
                    .iter()
                    .filter(|c| c.score.clouds >= params.good_min)
                    .map(|c| {
                        let start = target.starts[c.contig];
                        let location = i64::from(c.location - start);
                        c.score.hit(id, c.contig, strand, location, params)
                    }),
            );
        }
        hits[first..].sort_by_key(|h: &Hit| (h.contig, h.location, h.strand));
    }
    hits
}

/// Searches contig by contig on the plus strand; `good_min` applies to matched positions.
pub fn find_hits_compat(
    storms: &[Storm],
    target: &[PositionIndex<i64>],
    params: &Params,
) -> Vec<Hit> {
    let mut hits = vec![];
    let mut candidates = vec![];
    for (contig, index) in target.iter().enumerate() {
        for (id, storm) in storms.iter().enumerate() {
            candidates.clear();
            search_contig_compat(storm, index, params, &mut candidates);
            hits.extend(
                candidates
                    .iter()
                    .filter(|(_, score)| score.matches >= params.good_min)
                    .map(|(location, score)| {
                        score.hit(id, contig, Strand::Plus, *location, params)
                    }),
            );
        }
    }
    hits
}

struct Score {
    matches: usize,
    clouds: usize,
    last_cloud: usize,
}

impl Score {
    fn new(cloud: usize) -> Self {
        Score {
            matches: 1,
            clouds: 1,
            last_cloud: cloud,
        }
    }

    /// Each cloud is visited once, so its matches arrive together.
    fn add(&mut self, cloud: usize) {
        self.matches += 1;
        self.clouds += usize::from(self.last_cloud != cloud);
        self.last_cloud = cloud;
    }

    fn hit(
        &self,
        storm: usize,
        contig: usize,
        strand: Strand,
        location: i64,
        params: &Params,
    ) -> Hit {
        Hit {
            storm,
            contig,
            strand,
            location,
            clouds: self.clouds,
            matches: self.matches.min(params.storm_size),
        }
    }
}

/// Clouds and their distances from the seed: seed, +1, -1, +2, -2, ... up to half the storm on
/// each side.
///
/// The order matters: the first match found fixes a hit's location. In compat mode the seed of
/// a short last storm is off centre and some clouds are never visited, as in the original.
pub(crate) fn visits(storm: &Storm) -> impl Iterator<Item = (usize, i64)> {
    let (seed, clouds) = (storm.seed_cloud, storm.clouds.len());
    let sides = (1..=clouds / 2).flat_map(move |i| {
        let after = Some(seed + i).filter(|&c| c < clouds);
        [after, seed.checked_sub(i)]
            .into_iter()
            .flatten()
            .map(move |c| (c, i as i64))
    });
    std::iter::once((seed, 0)).chain(sides)
}

struct Candidate {
    /// Position in the whole genome.
    location: u32,
    contig: usize,
    score: Score,
}

/// Collects candidates in order of location.
///
/// On the minus strand, positions of a k-mer are visited in descending order, so that reversing
/// the target gives the same hits, mirrored.
fn search_genome(
    storm: &Storm,
    target: &GenomeIndex,
    params: &Params,
    strand: Strand,
    out: &mut Vec<Candidate>,
) {
    let mut visit = |cloud: usize, pos: u32, may_start: bool| {
        // Candidates of one contig are at least `boundary` apart, so few are in range.
        let near = |c: &Candidate| i64::from(c.location) - i64::from(pos);
        let first = out.partition_point(|c| near(c) <= -params.boundary);
        let mut joined = false;
        let mut insert_at = first;
        for c in &mut out[first..] {
            if near(c) >= params.boundary {
                break;
            }
            insert_at += usize::from(c.location < pos);
            // A position joins every candidate in range, not just the closest.
            if (target.starts[c.contig]..target.starts[c.contig + 1]).contains(&pos) {
                c.score.add(cloud);
                joined = true;
            }
        }
        if !joined && may_start {
            let candidate = Candidate {
                location: pos,
                contig: target.contig(pos),
                score: Score::new(cloud),
            };
            out.insert(insert_at, candidate);
        }
    };
    for (cloud, distance) in visits(storm) {
        let may_start = distance <= params.extend_to_side;
        for kmer in storm.kmers(cloud) {
            match strand {
                Strand::Plus => {
                    for &pos in target.positions.get(kmer) {
                        visit(cloud, pos, may_start);
                    }
                }
                Strand::Minus => {
                    let kmer = reverse_complement(kmer, params.k);
                    for &pos in target.positions.get(kmer).iter().rev() {
                        visit(cloud, pos, may_start);
                    }
                }
            }
        }
    }
}

/// Collects candidates in the order they are found. Positions need not be ascending.
fn search_contig_compat(
    storm: &Storm,
    index: &PositionIndex<i64>,
    params: &Params,
    out: &mut Vec<(i64, Score)>,
) {
    for (cloud, distance) in visits(storm) {
        for &pos in storm.clouds[cloud].map_or(&[][..], |kmer| index.get(kmer)) {
            let mut joined = false;
            for (location, score) in out.iter_mut() {
                if (*location - pos).abs() < params.boundary {
                    score.add(cloud);
                    joined = true;
                }
            }
            if !joined && distance <= params.extend_to_side {
                out.push((pos, Score::new(cloud)));
            }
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
            variants: vec![],
            seed_cloud,
            ref_pos: 0,
        };
        let mut out = vec![];
        search_contig_compat(&storm, &PositionIndex::new(occ.clone()), &p, &mut out);
        let found: Vec<_> = out.iter().map(|(at, score)| (*at, score.matches)).collect();

        // Both searches agree within one contig.
        let occ = occ
            .into_iter()
            .map(|(kmer, at)| (kmer, at as u32))
            .collect();
        let target = GenomeIndex {
            positions: PositionIndex::new(occ),
            starts: vec![0, 1000],
            bases: [250; 4],
            pairs: [[62; 4]; 4],
            pieces: vec![],
        };
        let mut out = vec![];
        search_genome(&storm, &target, &p, Strand::Plus, &mut out);
        let whole = out.iter().map(|c| (i64::from(c.location), c.score.matches));
        assert!(whole.eq(found.iter().copied()));
        found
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
