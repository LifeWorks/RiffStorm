//! How many hits to expect by chance.
//!
//! Model: the target is a random sequence with independent bases, so each cloud of a storm occurs
//! at a given position with a small probability. A random hit starts at a match of a cloud near the
//! seed and gains every other cloud that occurs within the boundary.

use serde::{Deserialize, Serialize};

use crate::config::Params;
use crate::io::GenomeIndex;
use crate::kmer::reverse_complement;
use crate::matching::{visits, Hit, Strand};
use crate::storm::Storm;

/// Chances below this are not told apart.
const FLOOR: f64 = 1e-50;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[derive(clap::ValueEnum)]
pub enum Background {
    /// The frequencies of pairs of neighbouring bases in the target, and of repeated k-mers.
    #[default]
    Markov,
    /// The base frequencies of the target.
    Composition,
    /// All bases equally frequent.
    Uniform,
}

/// Contigs in which the search window has about the same size.
struct WindowClass {
    /// K-mer positions in all its contigs.
    positions: f64,
    /// Mean number of positions that could join a hit.
    window: f64,
}

struct Target<'a> {
    index: &'a GenomeIndex,
    /// Use the observed frequency of k-mers that occur repeatedly.
    observed: bool,
    length: f64,
    first: [f64; 4],
    /// `next[a][b]` is the chance of base `b` after `a`.
    next: [[f64; 4]; 4],
    classes: Vec<WindowClass>,
    /// Class of each contig.
    class_of: Vec<usize>,
}

impl<'a> Target<'a> {
    fn new(index: &'a GenomeIndex, params: &Params) -> Self {
        let first = match params.background {
            Background::Uniform => [0.25; 4],
            _ => fractions(index.bases),
        };
        let next = match params.background {
            Background::Markov => index.pairs.map(fractions),
            _ => [first; 4],
        };
        let mut classes: Vec<(i32, WindowClass)> = vec![];
        let mut class_of = vec![];
        for w in index.starts.windows(2) {
            let positions = f64::from(w[1] - w[0]) - params.k as f64 + 1.0;
            let window = mean_window(positions.max(0.0), params.boundary as f64);
            // Within a factor of 1.25.
            let bin = (window.max(1.0).ln() / 1.25f64.ln()).round() as i32;
            let class = classes.iter().position(|c| c.0 == bin).unwrap_or_else(|| {
                let empty = WindowClass {
                    positions: 0.0,
                    window: 0.0,
                };
                classes.push((bin, empty));
                classes.len() - 1
            });
            let c = &mut classes[class].1;
            if positions > 0.0 {
                c.window += window * positions;
                c.positions += positions;
            }
            class_of.push(class);
        }
        let mut classes: Vec<WindowClass> = classes.into_iter().map(|c| c.1).collect();
        for c in &mut classes {
            c.window /= c.positions.max(1.0);
        }
        Target {
            index,
            observed: params.background == Background::Markov,
            length: index.bases.iter().sum::<u64>().max(1) as f64,
            first,
            next,
            classes,
            class_of,
        }
    }

    /// Chance that a k-mer of a cloud occurs at one position. All are different.
    fn cloud(&self, storm: &Storm, cloud: usize, strand: Strand, k: usize) -> f64 {
        storm
            .kmers(cloud)
            .map(|kmer| self.chance(oriented(kmer, strand, k), k))
            .sum()
    }

    fn modelled(&self, kmer: u64, k: usize) -> f64 {
        let base = |i: usize| (kmer >> (2 * (k - 1 - i)) & 3) as usize;
        (1..k).fold(self.first[base(0)], |p, i| {
            p * self.next[base(i - 1)][base(i)]
        })
    }

    /// Chance that a k-mer occurs at one position.
    ///
    /// Low-complexity k-mers are more common than their pairs of bases suggest. One occurrence is
    /// left out of the observed frequency, as it may be homologous.
    fn chance(&self, kmer: u64, k: usize) -> f64 {
        let modelled = self.modelled(kmer, k);
        if !self.observed {
            return modelled;
        }
        let repeats = self.index.positions.get(kmer).len().saturating_sub(1);
        modelled.max(repeats as f64 / self.length)
    }
}

/// Fractions of counts, with one added to each to avoid zeros.
fn fractions(counts: [u64; 4]) -> [f64; 4] {
    let total: u64 = counts.iter().sum();
    counts.map(|n| (n + 1) as f64 / (total + 4) as f64)
}

/// Mean number of positions closer than `boundary` to a random one of `positions`.
fn mean_window(positions: f64, boundary: f64) -> f64 {
    if positions <= 0.0 {
        0.0
    } else if positions <= boundary {
        positions
    } else {
        2.0 * boundary - 1.0 - boundary * (boundary - 1.0) / positions
    }
}

fn oriented(kmer: u64, strand: Strand, k: usize) -> u64 {
    match strand {
        Strand::Plus => kmer,
        Strand::Minus => reverse_complement(kmer, k),
    }
}

/// Expected random hits for all storms in one target.
pub struct Significance<'a> {
    target: Target<'a>,
    k: usize,
    /// For each storm and strand, `tails[..][m]` is the expected number of random hits with at
    /// least `m` clouds.
    tails: Vec<[Vec<f64>; 2]>,
    /// Expected number of random hits, over all storms, whose own expectation is at most `.0`.
    totals: Vec<(f64, f64)>,
}

impl<'a> Significance<'a> {
    pub fn new(storms: &[Storm], index: &'a GenomeIndex, params: &Params) -> Self {
        let target = Target::new(index, params);
        let tails: Vec<[Vec<f64>; 2]> = storms
            .iter()
            .map(|s| [Strand::Plus, Strand::Minus].map(|strand| tail(s, &target, strand, params)))
            .collect();
        let mut totals = vec![];
        for tail in tails.iter().flatten() {
            for m in params.good_min..tail.len() {
                let next = tail.get(m + 1).copied().unwrap_or(0.0);
                totals.push((tail[m], tail[m] - next));
            }
        }
        totals.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut sum = 0.0;
        for t in &mut totals {
            sum += t.1;
            t.1 = sum;
        }
        Significance {
            target,
            k: params.k,
            tails,
            totals,
        }
    }

    /// Expected number of random hits in the whole comparison.
    pub fn random_hits(&self) -> f64 {
        self.totals.last().map_or(0.0, |t| t.1)
    }

    /// Expected number of random hits in the whole comparison that are at least as surprising.
    pub fn evalue(&self, hit: &Hit) -> f64 {
        let tail = &self.tails[hit.storm][hit.strand as usize];
        let level = tail.get(hit.clouds).or(tail.last()).copied().unwrap_or(0.0);
        let end = self.totals.partition_point(|t| t.0 <= level);
        end.checked_sub(1).map_or(0.0, |i| self.totals[i].1)
    }

    /// Chance that a k-mer of a cloud occurs at a given position of the target.
    pub fn cloud_chance(&self, storm: &Storm, cloud: usize, strand: Strand) -> f64 {
        self.target.cloud(storm, cloud, strand, self.k)
    }

    /// The same for words of any length, from the background model alone.
    pub fn modelled(&self, word: u64, length: usize) -> f64 {
        self.target.modelled(word, length)
    }

    /// Expected number of clouds that occur by chance within the boundary of a hit.
    pub fn expected_clouds(&self, storm: &Storm, hit: &Hit) -> f64 {
        let window = self.target.classes[self.target.class_of[hit.contig]].window;
        (0..storm.clouds.len())
            .map(|c| occurs(self.target.cloud(storm, c, hit.strand, self.k), window))
            .sum()
    }

    /// Mean over storms of the expected number of random hits with exactly `m` clouds, for every
    /// `m`, on both strands.
    pub fn mean_random_hits(&self) -> Vec<f64> {
        let longest = self.tails.iter().flatten().map(Vec::len).max().unwrap_or(0);
        let mut out = vec![0.0; longest];
        for tail in self.tails.iter().flatten() {
            for m in 0..tail.len() {
                out[m] += tail[m] - tail.get(m + 1).copied().unwrap_or(0.0);
            }
        }
        out.iter_mut().for_each(|x| *x /= self.tails.len() as f64);
        out
    }
}

/// Chance of at least one occurrence in a window.
fn occurs(chance: f64, window: f64) -> f64 {
    -(window * (-chance).ln_1p()).exp_m1()
}

fn tail(storm: &Storm, target: &Target, strand: Strand, params: &Params) -> Vec<f64> {
    // Clouds with the same k-mer (from tandem repeats) all match at once.
    struct Cloud {
        kmer: u64,
        chance: f64,
        may_start: bool,
        copies: usize,
    }
    let mut clouds: Vec<Cloud> = vec![];
    for (cloud, distance) in visits(storm) {
        let Some(kmer) = storm.clouds[cloud] else {
            continue;
        };
        if let Some(same) = clouds.iter_mut().find(|c| c.kmer == kmer) {
            same.copies += 1;
        } else {
            clouds.push(Cloud {
                kmer,
                chance: target.cloud(storm, cloud, strand, params.k),
                may_start: distance <= params.extend_to_side,
                copies: 1,
            });
        }
    }
    let mut exact = vec![0.0; storm.clouds.len() + 1];
    for class in &target.classes {
        // A hit starts at the first of its clouds to be visited: the others come later, and no
        // earlier one that could have started it occurs in the window.
        let mut none_earlier: f64 = clouds
            .iter()
            .filter(|c| c.may_start)
            .map(|c| 1.0 - occurs(c.chance, class.window))
            .product();
        // Distribution of the number of later clouds.
        let mut later = vec![1.0];
        for cloud in clouds.iter().rev() {
            let q = occurs(cloud.chance, class.window);
            let copies = cloud.copies;
            if cloud.may_start {
                none_earlier /= 1.0 - q;
                let starts = class.positions * cloud.chance * none_earlier;
                for (m, p) in later.iter().enumerate() {
                    exact[m + copies] += starts * p;
                }
            }
            if copies > 1 || later[later.len() - 1] * q > FLOOR {
                later.resize(later.len() + copies, 0.0);
            }
            for m in (0..later.len()).rev() {
                let from_below = if m >= copies {
                    later[m - copies] * q
                } else {
                    0.0
                };
                later[m] = later[m] * (1.0 - q) + from_below;
            }
        }
    }
    while exact.last().is_some_and(|&x| x < FLOOR) {
        exact.pop();
    }
    for m in (1..exact.len()).rev() {
        exact[m - 1] += exact[m];
    }
    exact
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn window_is_the_mean_number_of_near_positions() {
        for (positions, boundary) in [(1, 5), (4, 5), (5, 5), (6, 5), (9, 5), (40, 7), (40, 1)] {
            let near = |a: i32| (0..positions).filter(|b| (a - b).abs() < boundary).count();
            let mean = (0..positions).map(near).sum::<usize>() as f64 / f64::from(positions);
            let got = mean_window(f64::from(positions), f64::from(boundary));
            assert!(
                (got - mean).abs() < 1.0,
                "{positions} {boundary}: {got} {mean}"
            );
        }
    }

    /// Compares with random targets, including a k-mer that is in the storm twice.
    #[test]
    fn expected_hits_agree_with_simulation() {
        let params = Params {
            k: 4,
            storm_size: 7,
            boundary: 20,
            extend_to_side: 1,
            good_min: 1,
            background: Background::Composition,
            ..Default::default()
        };
        let clouds = [27, 114, 5, 201, 77, 5, 160].map(Some).to_vec();
        let storm = Storm {
            contig: 0,
            clouds,
            variants: vec![],
            seed_cloud: 3,
            ref_pos: 0,
        };
        let storms = [storm];
        let mut x = 1u64;
        let mut found = [0.0; 8];
        let mut expected = [0.0; 8];
        for _ in 0..300 {
            let mut occurrences = vec![];
            let mut bases = [0; 4];
            let mut code = 0;
            for i in 0..2000u32 {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                // A is twice as common as the others.
                let base = [0, 0, 1, 2, 3][(x >> 40) as usize % 5];
                bases[base] += 1;
                code = (code << 2 | base as u64) & 255;
                if i >= 3 {
                    occurrences.push((code, i - 3));
                }
            }
            let index = GenomeIndex {
                positions: crate::kmer::PositionIndex::new(occurrences),
                starts: vec![0, 2000],
                bases,
                pairs: [[0; 4]; 4],
            };
            let significance = Significance::new(&storms, &index, &params);
            for h in crate::matching::find_hits(&storms, &index, &params) {
                found[1..=h.clouds].iter_mut().for_each(|n| *n += 1.0);
            }
            for tail in &significance.tails[0] {
                expected.iter_mut().zip(tail).for_each(|(e, t)| *e += t);
            }
        }
        // Beyond 4 clouds there are too few hits to compare.
        for m in 1..=4 {
            let error = (found[m] - expected[m]).abs() / expected[m];
            assert!(error < 0.1, "{m}: {found:?} {expected:?}");
        }
    }
}
