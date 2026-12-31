//! Joining matches into collinear blocks.
//!
//! The matches near each hit are linked into chains by dynamic programming. Scores are
//! log-likelihood ratios: a match is worth how unlikely its k-mer is in the target, and a link costs
//! how unusual its gap and its change of diagonal are between homologous sequences. So the number of
//! random chains with a score of at least S is at most the number of places where a chain can start,
//! times exp(-S).

use std::collections::HashSet;

use crate::config::Params;
use crate::divergence::Divergence;
use crate::extend::{Pair, BAND, SHORT_K};
use crate::io::{Genome, GenomeIndex};
use crate::kmer::reverse_complement;
use crate::matching::{Hit, Strand};
use crate::significance::Significance;
use crate::storm::Storm;

/// Assumed chance that a cloud matches in homologous sequence. Low, to allow for divergence.
const MATCH_RATE: f64 = 0.05;
/// Assumed chance that two neighbouring matches have an indel between them.
const INDEL_RATE: f64 = 0.1;
/// Matches at the end of a chain and on another diagonal need this score to stay in it.
const MIN_END: f64 = 10.0;
/// Storms within about this many clouds of a storm with a hit are searched too, as they may match too
/// weakly for a hit of their own. No link crosses a longer gap, unless the k-mers are very rare.
const NEARBY: usize = 300;

/// A collinear region shared by two genomes. Positions are half-open and count from 0 within a contig.
#[derive(Debug, Clone, PartialEq)]
pub struct Block {
    pub ref_contig: usize,
    pub ref_start: usize,
    pub ref_end: usize,
    pub contig: usize,
    /// Always the lower coordinate.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// Clouds whose seed matches. No cloud and no target position counts twice in a block.
    pub matches: usize,
    /// Clouds of which only a variant matches.
    pub variants: usize,
    /// Clouds of the reference in the block that could match.
    pub clouds: usize,
    pub evalue: f64,
    /// Cloud and position of each matching seed. Positions are negative on the minus strand.
    pub seeds: Vec<(usize, i64)>,
}

impl Block {
    pub fn divergence(&self, k: usize) -> Divergence {
        Divergence::new(self.matches as f64 / self.clouds as f64, k)
    }
}

/// Blocks in order of the reference, and the number of distinct clouds in them.
#[derive(Debug, Default)]
pub struct Blocks {
    pub blocks: Vec<Block>,
    /// Clouds whose seed matches in at least one block.
    pub matched: usize,
    /// Clouds covered by at least one block.
    pub covered: usize,
}

/// Contigs and strand; only matches with the same place can be linked.
type Place = (usize, usize, Strand);

#[derive(Debug, Clone, Copy)]
struct Match {
    place: Place,
    /// Index of the cloud in its reference contig.
    cloud: usize,
    /// Position in the target contig; negative on the minus strand, so that it always ascends.
    at: i64,
    /// Score of the match on its own.
    gain: f64,
}

/// Usable clouds of each reference contig.
struct Clouds(Vec<Vec<bool>>);

impl Clouds {
    fn new(storms: &[Storm], k: usize) -> Self {
        let mut contigs = vec![];
        for s in storms {
            let first = first_cloud(s, k);
            if contigs.len() <= s.contig {
                contigs.resize(s.contig + 1, vec![]);
            }
            let contig: &mut Vec<bool> = &mut contigs[s.contig];
            contig.resize(first, false);
            contig.extend(s.clouds.iter().map(Option::is_some));
        }
        Clouds(contigs)
    }

    /// A mark for each cloud.
    fn marks(&self) -> Vec<Vec<bool>> {
        self.0.iter().map(|c| vec![false; c.len()]).collect()
    }

    fn count(&self, contig: usize, clouds: std::ops::Range<usize>) -> usize {
        self.0[contig][clouds].iter().filter(|&&c| c).count()
    }
}

fn first_cloud(storm: &Storm, k: usize) -> usize {
    storm.ref_pos / k - storm.seed_cloud
}

/// A chain on the way to a block.
#[derive(Debug, Clone)]
struct Chain {
    place: Place,
    score: f64,
    /// Cloud and position of each match.
    matches: Vec<(usize, i64)>,
    /// First cloud, and its position.
    from: (usize, i64),
    /// The cloud after the last, and its position.
    to: (usize, i64),
}

impl Chain {
    fn new(score: f64, matches: &[Match], k: i64) -> Self {
        let (first, last) = (&matches[0], &matches[matches.len() - 1]);
        Chain {
            place: first.place,
            score,
            matches: matches.iter().map(|m| (m.cloud, m.at)).collect(),
            from: (first.cloud, first.at),
            to: (last.cloud + 1, last.at + k),
        }
    }

    /// Appends a chain further on, which may overlap this one. The better score is kept.
    fn append(&mut self, next: Chain, k: i64) {
        self.matches
            .retain(|m| m.0 < next.from.0 && m.1 + k <= next.from.1);
        self.matches.extend(next.matches);
        self.to = next.to;
        self.score = self.score.max(next.score);
    }
}

/// Joins the matches near hits into blocks with at least `good_min` matches.
///
/// `hits` are in order of storm, as returned by `find_hits`.
pub fn find_blocks(
    [reference, target]: [&Genome; 2],
    storms: &[Storm],
    hits: &[Hit],
    index: &GenomeIndex,
    significance: &Significance,
    params: &Params,
) -> Blocks {
    let mut matches = collect(storms, hits, index, significance, params);
    matches.sort_unstable_by_key(|m| (m.place, m.cloud, m.at));
    matches.dedup_by_key(|m| (m.place, m.cloud, m.at));

    let k = params.k as i64;
    let mut chains = vec![];
    for group in matches.chunk_by(|a, b| a.place == b.place) {
        chains.extend(link(group, params));
    }
    chains.retain(|(_, c)| c.len() >= params.good_min);
    // The sort is stable, so equal scores stay in order of position.
    chains.sort_by(|a, b| b.0.total_cmp(&a.0));

    let clouds = Clouds::new(storms, params.k);
    let mut used_clouds = clouds.marks();
    let mut used_positions = vec![false; index.starts[index.starts.len() - 1] as usize];
    let mut kept = vec![];
    for (score, chain) in chains {
        let (ref_contig, contig, _) = chain[0].place;
        // Tandem repeats also match shifted by a period. Leave out chains made mostly of clouds and
        // target sites that both have a better place.
        let contig_start = index.starts[contig] as usize;
        let position = |m: &Match| contig_start + m.at.unsigned_abs() as usize;
        let taken = |m: &&Match| {
            let p = position(m);
            let near = p.saturating_sub(params.k - 1)..(p + params.k).min(used_positions.len());
            used_clouds[ref_contig][m.cloud] && used_positions[near].contains(&true)
        };
        if 2 * chain.iter().filter(taken).count() > chain.len() {
            continue;
        }
        for m in &chain {
            used_clouds[ref_contig][m.cloud] = true;
            used_positions[position(m)] = true;
        }
        kept.push(Chain::new(score, &chain, k));
    }
    if params.k > SHORT_K {
        kept = extend(kept, [reference, target], &clouds, significance, params.k);
    }

    let usable: usize = storms.iter().map(Storm::usable_clouds).sum();
    let positions: u64 = index.bases.iter().sum();
    let starts = 2.0 * usable as f64 * positions as f64;
    let expanded = storms.iter().any(|s| !s.variants.is_empty());
    let mut matched = clouds.marks();
    let mut covered = clouds.marks();
    let mut blocks = vec![];
    for chain in kept {
        let (ref_contig, contig, strand) = chain.place;
        let range = chain.from.0..chain.to.0;
        covered[ref_contig][range.clone()].fill(true);
        let all = chain.matches.len();
        let mut seeds = chain.matches;
        if expanded {
            let pair = Pair {
                reference: &reference.contigs[ref_contig],
                target: &target.contigs[contig],
                strand,
                k: params.k,
            };
            seeds.retain(|&(cloud, at)| {
                let x = cloud * params.k;
                pair.matches(x, at - x as i64)
            });
        }
        for m in &seeds {
            matched[ref_contig][m.0] = true;
        }
        let (start, end) = match strand {
            Strand::Plus => (chain.from.1, chain.to.1),
            Strand::Minus => (k - chain.to.1, k - chain.from.1),
        };
        blocks.push(Block {
            ref_contig,
            ref_start: range.start * params.k,
            ref_end: range.end * params.k,
            contig,
            start: start as usize,
            end: end as usize,
            strand,
            matches: seeds.len(),
            variants: all - seeds.len(),
            clouds: clouds.count(ref_contig, range),
            evalue: (starts.ln() - chain.score).exp(),
            seeds,
        });
    }
    blocks.sort_by_key(|b| (b.ref_contig, b.ref_start, b.ref_end, b.contig, b.start));
    let count = |marks: &[Vec<bool>]| {
        std::iter::zip(marks.iter().flatten(), clouds.0.iter().flatten())
            .filter(|(&mark, &usable)| mark && usable)
            .count()
    };
    Blocks {
        blocks,
        matched: count(&matched),
        covered: count(&covered),
    }
}

/// Extends chains in both directions with shorter k-mers, and joins those that meet.
fn extend(
    mut chains: Vec<Chain>,
    [reference, target]: [&Genome; 2],
    clouds: &Clouds,
    significance: &Significance,
    k: usize,
) -> Vec<Chain> {
    let size = k as i64;
    let diagonal = |(cloud, at): (usize, i64)| at - cloud as i64 * size;
    // Each match belongs to one block.
    let mut used: Vec<(Place, usize, i64)> = chains
        .iter()
        .flat_map(|c| c.matches.iter().map(|m| (c.place, m.0, m.1)))
        .collect();
    // Stable, as this is faster for sorted runs.
    used.sort();
    let mut added = HashSet::new();
    // The matches between two blocks. None if another block already has one of them: then the extension
    // has slid onto its diagonal, as happens next to tandem repeats.
    let mut more = |pair: &Pair, place: Place, range: std::ops::Range<usize>, near: i64| {
        let mut out: Vec<(usize, i64)> = vec![];
        for cloud in range.filter(|&c| clouds.0[place.0][c]) {
            let shift = (0..=5)
                .flat_map(|s| [near + s, near - s])
                .find(|&d| pair.matches(cloud * k, d));
            let Some(shift) = shift else { continue };
            let at = (cloud * k) as i64 + shift;
            let m = (place, cloud, at);
            if used.binary_search(&m).is_ok() || added.contains(&m) {
                return None;
            }
            if out.last().is_none_or(|m| at >= m.1 + size) {
                out.push((cloud, at));
            }
        }
        added.extend(out.iter().map(|m| (place, m.0, m.1)));
        Some(out)
    };
    chains.sort_by_key(|c| (c.place, c.from, c.to));
    let mut out: Vec<Chain> = vec![];
    for same in chains.chunk_by(|a, b| a.place == b.place) {
        let place = same[0].place;
        let pair = Pair {
            reference: &reference.contigs[place.0],
            target: &target.contigs[place.1],
            strand: place.2,
            k,
        };
        let last_cloud = clouds.0[place.0].len();
        let mut waiting: Vec<Option<Chain>> = same.iter().cloned().map(Some).collect();
        let first = out.len();
        for i in 0..waiting.len() {
            let Some(mut chain) = waiting[i].take() else {
                continue;
            };
            while let Some(step) = pair.step(chain.to.0 * k, true, diagonal(chain.to), significance)
            {
                let end = (step.edge / k).min(last_cloud);
                if end <= chain.to.0 {
                    break;
                }
                let next = waiting[i + 1..].iter_mut().find(|c| {
                    c.as_ref().is_some_and(|c| {
                        c.from.0 > chain.from.0
                            && c.from.0 < end
                            && c.to.0 > chain.to.0
                            && c.to.1 > chain.to.1
                            && (diagonal(c.from) - step.diagonal).abs() <= BAND
                    })
                });
                let from = next.as_ref().and_then(|c| c.as_ref()).map(|c| c.from.0);
                let until = from.map_or(end, |c| c.max(chain.to.0));
                let Some(matches) = more(&pair, place, chain.to.0..until, step.diagonal) else {
                    break;
                };
                chain.matches.extend(matches);
                match next.and_then(Option::take) {
                    Some(next) => chain.append(next, size),
                    None => chain.to = (end, (end * k) as i64 + step.diagonal),
                }
            }
            while let Some(step) =
                pair.step(chain.from.0 * k, false, diagonal(chain.from), significance)
            {
                let start = step.edge.div_ceil(k);
                if start >= chain.from.0 {
                    break;
                }
                let before = out[first..].iter().rposition(|c| {
                    c.to.0 > start
                        && c.to.0 < chain.to.0
                        && c.from.0 < chain.from.0
                        && c.from.1 < chain.from.1
                        && (diagonal(c.to) - step.diagonal).abs() <= BAND
                });
                let from = before.map_or(start, |b| out[first + b].to.0.min(chain.from.0));
                let Some(mut matches) = more(&pair, place, from..chain.from.0, step.diagonal)
                else {
                    break;
                };
                matches.append(&mut chain.matches);
                chain.matches = matches;
                match before.map(|b| out.remove(first + b)) {
                    Some(mut before) => {
                        before.append(chain, size);
                        chain = before;
                        // Its start has been extended before.
                        break;
                    }
                    None => chain.from = (start, (start * k) as i64 + step.diagonal),
                }
            }
            out.push(chain);
        }
    }
    out
}

/// All matches of the storms with hits, and of their neighbours, close enough to belong to a hit.
///
/// A hit can be placed at a repeat almost a boundary away from its true position, so the range is
/// wider than the boundary by the length of the storm.
fn collect(
    storms: &[Storm],
    hits: &[Hit],
    index: &GenomeIndex,
    significance: &Significance,
    params: &Params,
) -> Vec<Match> {
    let neighbours = NEARBY.div_ceil(params.storm_size);
    let mut matches = vec![];
    for (s, storm) in storms.iter().enumerate() {
        let first = first_cloud(storm, params.k);
        let reach = params.boundary + (storm.clouds.len() * params.k) as i64;
        let (low, high) = (s.saturating_sub(neighbours), s + neighbours);
        let near = &hits[hits.partition_point(|h| h.storm < low)..];
        let near = &near[..near.partition_point(|h| h.storm <= high)];
        for strand in [Strand::Plus, Strand::Minus] {
            // Contig, and first and last position in the genome.
            let mut ranges: Vec<(usize, i64, i64)> = vec![];
            for h in near.iter().filter(|h| h.strand == strand) {
                let from = &storms[h.storm];
                if from.contig != storm.contig {
                    continue;
                }
                let start = i64::from(index.starts[h.contig]);
                let end = i64::from(index.starts[h.contig + 1]);
                let offset = storm.ref_pos as i64 - from.ref_pos as i64;
                let expected = match strand {
                    Strand::Plus => start + h.location + offset,
                    Strand::Minus => start + h.location - offset,
                };
                let range = (
                    h.contig,
                    (expected - reach).max(start),
                    (expected + reach).min(end),
                );
                if range.1 < range.2 {
                    ranges.push(range);
                }
            }
            if ranges.is_empty() {
                continue;
            }
            ranges.sort_unstable();
            ranges.dedup_by(|next, r| {
                let joined = next.0 == r.0 && next.1 <= r.2;
                if joined {
                    r.2 = r.2.max(next.2);
                }
                joined
            });
            for (i, cloud) in storm.clouds.iter().enumerate() {
                if cloud.is_none() {
                    continue;
                }
                let gain = -significance.cloud_chance(storm, i, strand).ln();
                for kmer in storm.kmers(i) {
                    let kmer = match strand {
                        Strand::Plus => kmer,
                        Strand::Minus => reverse_complement(kmer, params.k),
                    };
                    let positions = index.positions.get(kmer);
                    for &(contig, from, to) in &ranges {
                        let begin = positions.partition_point(|&p| i64::from(p) < from);
                        let near = positions[begin..].iter().map(|&p| i64::from(p));
                        for p in near.take_while(|&p| p < to) {
                            let at = p - i64::from(index.starts[contig]);
                            matches.push(Match {
                                place: (storm.contig, contig, strand),
                                cloud: first + i,
                                at: if strand == Strand::Plus { at } else { -at },
                                gain,
                            });
                        }
                    }
                }
            }
        }
    }
    matches
}

/// Splits matches of one place, in order of cloud, into chains with their scores.
///
/// Each match is in exactly one chain.
fn link(matches: &[Match], params: &Params) -> Vec<(f64, Vec<Match>)> {
    let k = params.k as i64;
    let missed = -(1.0 - MATCH_RATE).ln();
    let same_diagonal = (MATCH_RATE * (1.0 - INDEL_RATE)).ln();
    // Shorter shifts are more likely, in proportion to 1 / shift.
    let largest = params.boundary.max(2);
    let shifts = 2.0 * ((largest as f64).ln() + 0.5773);
    let shifted = (MATCH_RATE * INDEL_RATE / shifts).ln();

    let mut score: Vec<f64> = Vec::with_capacity(matches.len());
    let mut previous: Vec<Option<usize>> = Vec::with_capacity(matches.len());
    // Highest score up to each match.
    let mut highest: Vec<f64> = Vec::with_capacity(matches.len());
    for (i, m) in matches.iter().enumerate() {
        let (mut best, mut from) = (m.gain, None);
        for j in (0..i).rev() {
            let p = &matches[j];
            let clouds = (m.cloud - p.cloud) as i64;
            if clouds == 0 {
                continue;
            }
            // A link must be worth more than it costs. This also ends blocks at long gaps.
            let link = m.gain + same_diagonal - (clouds - 1) as f64 * missed;
            if link <= 0.0 || highest[j] + link <= best {
                break;
            }
            let distance = m.at - p.at;
            let shift = (distance - clouds * k).abs();
            if distance < k || shift > largest {
                continue;
            }
            let link = match shift {
                0 => link,
                _ => link - same_diagonal + shifted - (shift as f64).ln(),
            };
            if link > 0.0 && score[j] + link > best {
                best = score[j] + link;
                from = Some(j);
            }
        }
        score.push(best);
        previous.push(from);
        highest.push(highest.last().map_or(best, |h| h.max(best)));
    }

    let mut order: Vec<usize> = (0..matches.len()).collect();
    order.sort_by(|&a, &b| score[b].total_cmp(&score[a]));
    let mut used = vec![false; matches.len()];
    let mut chains = vec![];
    for end in order {
        if used[end] {
            continue;
        }
        let mut chain = vec![];
        let mut at = Some(end);
        while let Some(i) = at.filter(|&i| !used[i]) {
            used[i] = true;
            chain.push(i);
            at = previous[i];
        }
        chain.reverse();
        for part in cut_ends(&chain, matches, &score, k) {
            if part.is_empty() {
                continue;
            }
            let (first, last) = (part[0], part[part.len() - 1]);
            let total = score[last] - score[first] + matches[first].gain;
            chains.push((total, part.iter().map(|&i| matches[i]).collect()));
        }
    }
    chains
}

/// Cuts off ends on another diagonal that are too weak to be told from chance.
fn cut_ends<'a>(chain: &'a [usize], matches: &[Match], score: &[f64], k: i64) -> [&'a [usize]; 3] {
    let diagonal = |i: usize| matches[i].at - matches[i].cloud as i64 * k;
    let shifts = |c: usize| diagonal(chain[c - 1]) != diagonal(chain[c]);
    let (mut from, mut to) = (0, chain.len());
    // The part from `c` on, including its link.
    let after = |c: usize, to: usize| score[chain[to - 1]] - score[chain[c - 1]];
    for c in (1..chain.len()).rev() {
        if after(c, to) >= MIN_END {
            break;
        }
        if shifts(c) {
            to = c;
        }
    }
    // The part before `c`, including the link to it.
    let before = |c: usize, from: usize| {
        score[chain[c]] - score[chain[from]] + matches[chain[from]].gain - matches[chain[c]].gain
    };
    for c in 1..to {
        if before(c, from) >= MIN_END {
            break;
        }
        if shifts(c) {
            from = c;
        }
    }
    [&chain[from..to], &chain[..from], &chain[to..]]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chains(points: &[(usize, i64)]) -> Vec<Vec<(usize, i64)>> {
        let mut matches: Vec<Match> = points
            .iter()
            .map(|&(cloud, at)| Match {
                place: (0, 0, Strand::Plus),
                cloud,
                at,
                gain: 16.0,
            })
            .collect();
        matches.sort_by_key(|m| (m.cloud, m.at));
        let chains = link(&matches, &Params::default());
        let points = |c: Vec<Match>| c.iter().map(|m| (m.cloud, m.at)).collect();
        chains.into_iter().map(|(_, c)| points(c)).collect()
    }

    #[test]
    fn matches_off_the_diagonal_are_left_out() {
        let found = chains(&[(0, 0), (1, 12), (2, 900), (3, 36), (4, 48)]);
        assert_eq!(found[0], [(0, 0), (1, 12), (3, 36), (4, 48)]);
        assert_eq!(found[1], [(2, 900)]);
    }

    #[test]
    fn weak_ends_on_another_diagonal_are_cut() {
        let line = |clouds: std::ops::Range<usize>, shift: i64| {
            clouds.map(move |c| (c, c as i64 * 12 + shift))
        };
        let points: Vec<_> = line(5..20, 0)
            .chain([(25, 700)])
            .chain([(1, -300)])
            .collect();
        let found = chains(&points);
        assert_eq!(found[0], line(5..20, 0).collect::<Vec<_>>());
        assert_eq!(found.iter().map(Vec::len).sum::<usize>(), 17);
        // Two matches are enough after a small indel.
        let points: Vec<_> = line(5..20, 0).chain(line(21..23, 5)).collect();
        assert_eq!(chains(&points).len(), 1);
    }

    #[test]
    fn small_indels_are_crossed_and_long_gaps_are_not() {
        let found = chains(&[(0, 0), (1, 12), (2, 30), (3, 42)]);
        assert_eq!(found.len(), 1);
        let found = chains(&[(0, 0), (1, 12), (1000, 12000), (1001, 12012)]);
        assert_eq!(found.len(), 2);
    }

    #[test]
    fn one_position_counts_once() {
        // The same k-mer in five clouds, once in the target.
        let found = chains(&[(0, 50), (1, 50), (2, 50), (3, 50), (4, 50)]);
        assert!(found.iter().all(|c| c.len() == 1));
    }
}
