//! How many hits to expect by chance.
//!
//! Model: the target is a random sequence whose composition may change along it, so each cloud of a
//! storm occurs at a given position with a small probability. A random hit starts at a match of a
//! cloud near the seed and gains every other cloud that occurs within the boundary.

use std::ops::Range;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::config::Params;
use crate::io::{GenomeIndex, Piece, PIECE};
use crate::kmer::reverse_complement;
use crate::matching::{visits, Hit, Strand};
use crate::storm::Storm;

/// The composition at a position is that of the sequence up to about this far on both sides.
const AROUND: usize = 1000;

/// Parts of the target whose GC content differs by less than this share a model.
const GC_STEP: f64 = 0.03;

/// Classes with a smaller fraction of the target are joined with the next larger window.
const SMALL_CLASS: f64 = 0.02;

/// Chances below this are not told apart.
const FLOOR: f64 = 1e-50;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[derive(clap::ValueEnum)]
pub enum Background {
    /// The frequencies of pairs of neighbouring bases around each position of the target, and of
    /// repeated k-mers in all of it.
    #[default]
    Markov,
    /// The base frequencies of the target.
    Composition,
    /// All bases equally frequent.
    Uniform,
}

/// Positions with a similar composition nearby and about the same size of the search window.
struct Class {
    /// Number of k-mer positions.
    positions: f64,
    /// Mean number of positions that could join a hit.
    window: f64,
    /// How much of the sequence within reach of a hit follows each of `models`.
    mix: Vec<f64>,
}

/// Chances of bases in a random sequence.
struct Model {
    first: [f64; 4],
    /// `next[a][b]` is the chance of base `b` after `a`.
    next: [[f64; 4]; 4],
    /// Fraction of the target it describes.
    weight: f64,
}

impl Model {
    fn new(bases: [u64; 4], pairs: Option<[[u64; 4]; 4]>) -> Self {
        let first = fractions(bases);
        Model {
            first,
            next: pairs.map_or([first; 4], |p| p.map(fractions)),
            weight: 1.0,
        }
    }

    /// Chance that a k-mer occurs at one position.
    fn chance(&self, kmer: u64, k: usize) -> f64 {
        let base = |i: usize| (kmer >> (2 * (k - 1 - i)) & 3) as usize;
        (1..k).fold(self.first[base(0)], |p, i| {
            p * self.next[base(i - 1)][base(i)]
        })
    }
}

/// Models side by side, so that the chances for all of them are computed together.
struct Models {
    /// For each base, `Model::first` of each model.
    first: [Vec<f64>; 4],
    /// For each pair of bases, `Model::next` of each model.
    next: [Vec<f64>; 16],
    weights: Vec<f64>,
}

impl Models {
    fn new(models: &[Model]) -> Self {
        let each = |f: &dyn Fn(&Model) -> f64| models.iter().map(f).collect::<Vec<f64>>();
        Models {
            first: std::array::from_fn(|a| each(&|m| m.first[a])),
            next: std::array::from_fn(|ab| each(&|m| m.next[ab >> 2][ab & 3])),
            weights: each(&|m| m.weight),
        }
    }

    /// The same as `Model::chance`, for each model.
    fn chances(&self, kmer: u64, k: usize, out: &mut [f64]) {
        out.copy_from_slice(&self.first[(kmer >> (2 * (k - 1)) & 3) as usize]);
        for i in (0..k - 1).rev() {
            let next = &self.next[(kmer >> (2 * i) & 15) as usize];
            out.iter_mut().zip(next).for_each(|(o, n)| *o *= n);
        }
    }
}

struct Target<'a> {
    index: &'a GenomeIndex,
    /// Use the observed frequency of k-mers that occur repeatedly.
    observed: bool,
    length: f64,
    /// The whole target.
    global: Model,
    /// Parts of the target that differ in composition.
    models: Models,
    classes: Vec<Class>,
    /// Where each part with a class of its own starts, in ascending order.
    class_at: Vec<(u32, usize)>,
}

impl<'a> Target<'a> {
    fn new(index: &'a GenomeIndex, params: &Params) -> Self {
        let global = match params.background {
            Background::Uniform => Model::new([0; 4], None),
            Background::Composition => Model::new(index.bases, None),
            Background::Markov => Model::new(index.bases, Some(index.pairs)),
        };
        let (models, parts) = match params.background {
            Background::Markov if !index.pieces.is_empty() => local_models(index, params),
            _ => {
                let parts = index.starts[..index.starts.len() - 1].iter().enumerate();
                let parts = parts.map(|(contig, &start)| Part {
                    start,
                    contig,
                    gc: 0,
                    mix: vec![(0, 1.0)],
                });
                (vec![Model { ..global }], parts.collect())
            }
        };
        // Number of k-mer positions of each part, and mean size of the window.
        let sizes: Vec<(f64, f64)> = parts
            .iter()
            .enumerate()
            .map(|(i, part)| {
                let kmers_end = (index.starts[part.contig + 1] + 1).saturating_sub(params.k as u32);
                let end = parts
                    .get(i + 1)
                    .map_or(kmers_end, |p| p.start.min(kmers_end));
                let in_contig = f64::from(kmers_end.saturating_sub(index.starts[part.contig]));
                let window = mean_window(in_contig, params.boundary as f64);
                (f64::from(end.saturating_sub(part.start)), window)
            })
            .collect();
        let total: f64 = sizes.iter().map(|s| s.0).sum();
        // Windows within a factor of 1.25 are in one class, or more if the class is small.
        let bin = |window: f64| (window.max(1.0).ln() / 1.25f64.ln()).round() as i32;
        let mut order: Vec<usize> = (0..parts.len()).collect();
        order.sort_by_key(|&i| (parts[i].gc, bin(sizes[i].1)));
        let mut classes: Vec<Class> = vec![];
        let mut class_at = vec![(0, 0); parts.len()];
        let mut last = (0, 0);
        for i in order {
            let (part, (positions, window)) = (&parts[i], sizes[i]);
            let joins = classes.last().is_some_and(|c: &Class| {
                last.0 == part.gc && (last.1 == bin(window) || c.positions < SMALL_CLASS * total)
            });
            if !joins {
                classes.push(Class {
                    positions: 0.0,
                    window: 0.0,
                    mix: vec![0.0; models.len()],
                });
            }
            last = (part.gc, bin(window));
            let at = classes.len() - 1;
            let class = &mut classes[at];
            class.positions += positions;
            class.window += window * positions;
            for &(model, share) in &part.mix {
                class.mix[model] += share * positions;
            }
            class_at[i] = (part.start, at);
        }
        for c in &mut classes {
            let positions = c.positions.max(1.0);
            c.window /= positions;
            c.mix.iter_mut().for_each(|m| *m /= positions);
        }
        Target {
            index,
            observed: params.background == Background::Markov,
            length: index.bases.iter().sum::<u64>().max(1) as f64,
            global,
            models: Models::new(&models),
            classes,
            class_at,
        }
    }

    fn class_of(&self, position: u32) -> usize {
        self.class_at[self.class_at.partition_point(|c| c.0 <= position) - 1].1
    }

    /// Chance that a k-mer of a cloud occurs at one position. All are different.
    fn cloud(&self, storm: &Storm, cloud: usize, strand: Strand, k: usize) -> f64 {
        storm
            .kmers(cloud)
            .map(|kmer| {
                let kmer = oriented(kmer, strand, k);
                self.global.chance(kmer, k).max(self.repeated(kmer))
            })
            .sum()
    }

    /// The same near the positions of each class.
    fn local_cloud(&self, storm: &Storm, cloud: usize, strand: Strand, k: usize) -> Vec<f64> {
        let mut sums = vec![0.0; self.models.weights.len()];
        let mut chances = vec![0.0; self.models.weights.len()];
        for kmer in storm.kmers(cloud) {
            let kmer = oriented(kmer, strand, k);
            let mut mean = 0.0;
            self.models.chances(kmer, k, &mut chances);
            for (c, weight) in chances.iter().zip(&self.models.weights) {
                mean += c * weight;
            }
            let scale = (self.repeated(kmer) / mean).max(1.0);
            for (s, c) in sums.iter_mut().zip(&chances) {
                *s += c * scale;
            }
        }
        let mixed =
            |class: &Class| -> f64 { class.mix.iter().zip(&sums).map(|(m, s)| m * s).sum() };
        // A scaled chance can be too large if the k-mer is long and its repeats are close together.
        self.classes.iter().map(|c| mixed(c).min(0.5)).collect()
    }

    /// Observed frequency of a k-mer that occurs repeatedly.
    ///
    /// Low-complexity k-mers are more common than their pairs of bases suggest. One occurrence is
    /// left out, as it may be homologous.
    fn repeated(&self, kmer: u64) -> f64 {
        if !self.observed {
            return 0.0;
        }
        self.index.positions.get(kmer).len().saturating_sub(1) as f64 / self.length
    }
}

/// A part of the target with its own class.
struct Part {
    start: u32,
    contig: usize,
    /// GC content within reach of a hit, in steps of `GC_STEP`.
    gc: u32,
    /// Models of the sequence within reach of a hit, and their shares.
    mix: Vec<(usize, f64)>,
}

/// Groups the pieces of the target by the GC content around them, with a model for each group.
fn local_models(index: &GenomeIndex, params: &Params) -> (Vec<Model>, Vec<Part>) {
    let pieces = &index.pieces;
    // The pieces at most `n` away on the same contig.
    let near = |i: usize, n: usize| {
        let same = |p: &&Piece| p.contig == pieces[i].contig;
        let before = pieces[..i].iter().rev().take(n).take_while(same).count();
        let after = pieces[i..].iter().take(n + 1).take_while(same).count();
        i - before..i + after
    };
    let step = |gc: f64| (gc / GC_STEP) as u32;
    // GC step, counts of pairs, and number of pieces.
    let mut groups: Vec<(u32, [[u64; 4]; 4], usize)> = vec![];
    let mut local = vec![];
    for i in 0..pieces.len() {
        let mut pairs = [[0u64; 4]; 4];
        for p in &pieces[near(i, AROUND / PIECE)] {
            for (n, c) in pairs.iter_mut().flatten().zip(p.pairs.iter().flatten()) {
                *n += u64::from(*c);
            }
        }
        let bases = pairs.map(|row| row.iter().sum::<u64>());
        let all = bases.iter().sum::<u64>().max(1);
        let gc = (bases[1] + bases[2]) as f64 / all as f64;
        let group = groups
            .iter()
            .position(|g| g.0 == step(gc))
            .unwrap_or_else(|| {
                groups.push((step(gc), [[0; 4]; 4], 0));
                groups.len() - 1
            });
        for (n, c) in groups[group]
            .1
            .iter_mut()
            .flatten()
            .zip(pairs.iter().flatten())
        {
            *n += c;
        }
        groups[group].2 += 1;
        local.push((group, gc));
    }
    let reach = (params.boundary as usize + PIECE / 2) / PIECE;
    let part = |(i, piece): (usize, &Piece)| {
        let near = &local[near(i, reach)];
        let share = 1.0 / near.len() as f64;
        let mut mix: Vec<(usize, f64)> = vec![];
        for &(group, _) in near {
            match mix.iter_mut().find(|m| m.0 == group) {
                Some(m) => m.1 += share,
                None => mix.push((group, share)),
            }
        }
        Part {
            start: piece.start,
            contig: piece.contig as usize,
            gc: step(near.iter().map(|n| n.1).sum::<f64>() * share),
            mix,
        }
    };
    let parts = pieces.iter().enumerate().map(part).collect();
    let models = groups
        .into_iter()
        .map(|(_, pairs, n)| Model {
            weight: n as f64 / pieces.len() as f64,
            ..Model::new(pairs.map(|row| row.iter().sum()), Some(pairs))
        })
        .collect();
    (models, parts)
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
    good_min: usize,
    boundary: i64,
    /// For each storm and strand, and each class of positions, `tails[..][..][m]` is the expected
    /// number of random hits with at least `m` clouds.
    tails: Vec<[Vec<Vec<f64>>; 2]>,
    /// For each storm and strand, and each class, the expected number of clouds near a position.
    clouds: Vec<[Vec<f64>; 2]>,
    /// Expected number of random hits, over all storms, at least as rare as `.0` per position.
    totals: Vec<(f64, f64)>,
    /// The same for random matches with too few clouds for a hit.
    small: OnceLock<Vec<(f64, f64)>>,
}

impl<'a> Significance<'a> {
    pub fn new(storms: &[Storm], index: &'a GenomeIndex, params: &Params) -> Self {
        let target = Target::new(index, params);
        let (tails, clouds): (Vec<_>, Vec<_>) = storms
            .iter()
            .map(|s| {
                let [plus, minus] =
                    [Strand::Plus, Strand::Minus].map(|strand| random(s, &target, strand, params));
                ([plus.0, minus.0], [plus.1, minus.1])
            })
            .unzip();
        let totals = totals(&tails, &target.classes, params.good_min..usize::MAX);
        Significance {
            target,
            k: params.k,
            good_min: params.good_min,
            boundary: params.boundary,
            tails,
            clouds,
            totals,
            small: OnceLock::new(),
        }
    }

    /// Expected number of random hits in the whole comparison.
    pub fn random_hits(&self) -> f64 {
        self.totals.last().map_or(0.0, |t| t.1)
    }

    /// Expected number of random hits in the whole comparison that are at least as surprising.
    ///
    /// Matches that overlap in the target count as one: after the first, the others are hardly a surprise.
    /// If this leaves too few for a hit, the hit is compared with all random matches, even if too small for a hit.
    pub fn evalue(&self, storm: &Storm, hit: &Hit) -> f64 {
        let class = self.class(hit);
        let tail = &self.tails[hit.storm][hit.strand as usize][class];
        let clouds = self.separate_clouds(storm, hit);
        let m = clouds.min(tail.len().saturating_sub(1));
        let level = level(tail, &self.target.classes[class], m);
        let up_to = |totals: &[(f64, f64)]| {
            let end = totals.partition_point(|t| t.0 <= level);
            end.checked_sub(1).map_or(0.0, |i| totals[i].1)
        };
        if clouds >= self.good_min {
            return up_to(&self.totals);
        }
        let small = || totals(&self.tails, &self.target.classes, 1..self.good_min);
        up_to(&self.totals) + up_to(self.small.get_or_init(small))
    }

    /// Number of clouds of a hit with matches that do not overlap each other in the target.
    ///
    /// Clouds with the same k-mer match together and are one event in the model, so they stay together.
    fn separate_clouds(&self, storm: &Storm, hit: &Hit) -> usize {
        let index = self.target.index;
        let (start, end) = (index.starts[hit.contig], index.starts[hit.contig + 1]);
        let centre = i64::from(start) + hit.location;
        let low = (centre - self.boundary + 1).max(i64::from(start)) as u32;
        let high = (centre + self.boundary).min(i64::from(end)) as u32;
        // For each k-mer, the number of clouds with it and its matches, as a range of `matches`.
        let mut groups: Vec<(u64, usize, Range<usize>)> = vec![];
        let mut matches: Vec<u32> = vec![];
        for cloud in 0..storm.clouds.len() {
            let Some(seed) = storm.clouds[cloud] else {
                continue;
            };
            let from = matches.len();
            for kmer in storm.kmers(cloud) {
                let all = index.positions.get(oriented(kmer, hit.strand, self.k));
                let first = all.partition_point(|&p| p < low);
                matches.extend(all[first..].iter().take_while(|&&p| p < high));
            }
            if matches.len() == from {
                continue;
            }
            if hit.strand == Strand::Minus {
                matches[from..].reverse();
            }
            if let Some(same) = groups.iter_mut().find(|g| g.0 == seed) {
                same.1 += 1;
                matches.truncate(from);
            } else {
                groups.push((seed, 1, from..matches.len()));
            }
        }
        groups.sort_by_key(|g| std::cmp::Reverse(g.1));
        let mut used: Vec<u32> = vec![];
        let mut clouds = 0;
        for (_, copies, range) in groups {
            let free = |p: &&u32| used.iter().all(|u| u.abs_diff(**p) >= self.k as u32);
            if let Some(&p) = matches[range].iter().find(free) {
                used.push(p);
                clouds += copies;
            }
        }
        clouds
    }

    /// The class of the target around a hit.
    fn class(&self, hit: &Hit) -> usize {
        let start = self.target.index.starts[hit.contig];
        self.target.class_of(start + hit.location as u32)
    }

    /// Chance that a k-mer of a cloud occurs at a given position of the target.
    pub fn cloud_chance(&self, storm: &Storm, cloud: usize, strand: Strand) -> f64 {
        self.target.cloud(storm, cloud, strand, self.k)
    }

    /// The same for words of any length, from the background model alone.
    pub fn modelled(&self, word: u64, length: usize) -> f64 {
        self.target.global.chance(word, length)
    }

    /// Expected number of clouds that occur by chance within the boundary of a hit.
    pub fn expected_clouds(&self, hit: &Hit) -> f64 {
        self.clouds[hit.storm][hit.strand as usize][self.class(hit)]
    }

    /// Mean over storms of the chance that no random hit on either strand has more than `m` clouds,
    /// for every `m`.
    pub fn best_random_hit(&self) -> Vec<f64> {
        let longest = self.tails.iter().flatten().flatten().map(Vec::len).max();
        let mut out = vec![0.0; longest.unwrap_or(0)];
        for storm in &self.tails {
            for (m, chance) in out.iter_mut().enumerate() {
                let better: f64 = storm.iter().flatten().filter_map(|t| t.get(m + 1)).sum();
                *chance += (-better).exp();
            }
        }
        out.iter_mut().for_each(|x| *x /= self.tails.len() as f64);
        out
    }
}

/// Expected number of random matches, with a number of clouds in `range`, that are at least as rare
/// as each level per position, in order of the level.
fn totals(tails: &[[Vec<Vec<f64>>; 2]], classes: &[Class], range: Range<usize>) -> Vec<(f64, f64)> {
    let mut totals = vec![];
    for of_strand in tails.iter().flatten() {
        for (tail, class) in of_strand.iter().zip(classes) {
            for m in range.start..range.end.min(tail.len()) {
                let next = tail.get(m + 1).copied().unwrap_or(0.0);
                totals.push((level(tail, class, m), tail[m] - next));
            }
        }
    }
    totals.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut sum = 0.0;
    for t in &mut totals {
        sum += t.1;
        t.1 = sum;
    }
    totals
}

/// Expected number of random hits with at least `m` clouds per position.
fn level(tail: &[f64], class: &Class, m: usize) -> f64 {
    tail.get(m).copied().unwrap_or(0.0) / class.positions.max(1.0)
}

/// For each class of positions, the expected numbers of random hits with at least `m` clouds, and
/// of clouds near a position.
fn random(
    storm: &Storm,
    target: &Target,
    strand: Strand,
    params: &Params,
) -> (Vec<Vec<f64>>, Vec<f64>) {
    struct Chance {
        /// At one position.
        chance: f64,
        /// -ln(1 - chance)
        rate: f64,
        /// At least once in the window.
        near: f64,
    }
    // Clouds with the same k-mer (from tandem repeats) all match at once.
    struct Cloud {
        kmer: u64,
        /// For each class.
        chances: Vec<Chance>,
        may_start: bool,
        copies: usize,
    }
    let mut clouds: Vec<Cloud> = vec![];
    let mut near = vec![0.0; target.classes.len()];
    for (cloud, distance) in visits(storm) {
        let Some(kmer) = storm.clouds[cloud] else {
            continue;
        };
        let chances: Vec<Chance> = target
            .local_cloud(storm, cloud, strand, params.k)
            .into_iter()
            .zip(&target.classes)
            .map(|(chance, class)| {
                let rate = -(-chance).ln_1p();
                let near = -(-class.window * rate).exp_m1();
                Chance { chance, rate, near }
            })
            .collect();
        for (sum, c) in near.iter_mut().zip(&chances) {
            *sum += c.near;
        }
        if let Some(same) = clouds.iter_mut().find(|c| c.kmer == kmer) {
            same.copies += 1;
        } else {
            clouds.push(Cloud {
                kmer,
                chances,
                may_start: distance <= params.extend_to_side,
                copies: 1,
            });
        }
    }
    let of_class = |(at, class): (usize, &Class)| {
        let mut exact = vec![0.0; storm.clouds.len() + 1];
        // A hit starts at the first of its clouds to be visited: the others come later, and no
        // earlier one that could have started it occurs in the window.
        let mut earlier: f64 = clouds
            .iter()
            .filter(|c| c.may_start)
            .map(|c| c.chances[at].rate)
            .sum();
        // Distribution of the number of later clouds.
        let mut later = vec![1.0];
        for cloud in clouds.iter().rev() {
            let Chance {
                chance,
                rate,
                near: q,
            } = cloud.chances[at];
            let copies = cloud.copies;
            if cloud.may_start {
                earlier -= rate;
                let starts = class.positions * chance * (-class.window * earlier).exp();
                for (m, p) in later.iter().enumerate() {
                    exact[m + copies] += starts * p;
                }
            }
            if copies > 1 || later[later.len() - 1] * q > FLOOR {
                later.resize(later.len() + copies, 0.0);
            }
            for m in (copies..later.len()).rev() {
                later[m] = later[m] * (1.0 - q) + later[m - copies] * q;
            }
            let below = copies.min(later.len());
            later[..below].iter_mut().for_each(|p| *p *= 1.0 - q);
        }
        while exact.last().is_some_and(|&x| x < FLOOR) {
            exact.pop();
        }
        for m in (1..exact.len()).rev() {
            exact[m - 1] += exact[m];
        }
        exact
    };
    (
        target.classes.iter().enumerate().map(of_class).collect(),
        near,
    )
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
                pieces: vec![],
            };
            let significance = Significance::new(&storms, &index, &params);
            for h in crate::matching::find_hits(&storms, &index, &params) {
                found[1..=h.clouds].iter_mut().for_each(|n| *n += 1.0);
            }
            for tail in significance.tails[0].iter().flatten() {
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
