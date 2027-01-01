//! Estimating which fraction of the reads of a sample comes from given genomes.
//!
//! The references are indexed and the reads are streamed, so memory does not depend on the number of
//! reads. A read, or pair of reads, is a hit if enough clouds match along one diagonal. The same reads
//! reversed, but not complemented, show how many hits there are by chance.

use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::io::Contig;
use crate::kappa::{logit, minimize, natural, quantities, Estimate, Point, Rng};
use crate::kmer::{reverse_complement, scan, PositionIndex};
use crate::matching::Strand;
use crate::{Error, Result};

/// Matches of a read may differ this much in diagonal, because of indels.
const BAND: i64 = 10;
/// Length of the reference pieces that are resampled for the intervals.
const SEGMENT: usize = 20_000;
const REPLICATES: usize = 200;
/// Fragments searched at a time.
const BATCH: usize = 1 << 16;
/// With a lower chance of a hit, the fraction depends too much on the model for the reads without one.
const MIN_SENSITIVITY: f64 = 0.7;
/// With a chance of a hit below this, almost any fraction fits, and only an upper limit is given.
const MIN_EXTRAPOLATED: f64 = 0.1;
/// How much more likely a genome is as the source of a read for each cloud that it matches better.
const PREFERENCE: f64 = 2.0;
/// Largest typical kappa of either of two groups.
const REACH: f64 = 0.2;
/// References that share this much of their sequence, in exact matches of two clouds, are not told apart.
const SAME: f64 = 0.8;
/// A second group of relatives must raise the log-likelihood by this much,
const MIN_GAIN: f64 = 10.0;
/// and by this many standard deviations of the sum over segments.
const CLEAR: f64 = 2.0;
/// With fewer, but at least this many, the interval covers the models with one and with two groups.
const POSSIBLE: f64 = 1.0;

#[derive(Debug, Clone)]
pub struct Options {
    pub k: usize,
    /// Fewest matching clouds of a hit; by default 2 for single reads and 3 for pairs.
    pub min_matches: Option<usize>,
    /// Longest distance from the start of one mate to the start of the other.
    pub max_insert: usize,
    /// Skip k-mers that occur in more clouds than this.
    pub max_occurrences: Option<usize>,
}

/// A genome that reads are compared with.
pub struct Reference {
    pub name: String,
    pub contigs: Vec<Contig>,
}

struct Place {
    reference: usize,
    start: i64,
    /// First of its segments.
    segment: usize,
}

/// The clouds of all references.
pub struct ReadIndex<'a> {
    references: &'a [Reference],
    k: usize,
    max_occurrences: usize,
    /// Positions of clouds in the concatenation of all contigs.
    clouds: PositionIndex<u32>,
    contigs: Vec<Place>,
    sequences: Vec<&'a Contig>,
    /// Reference of each segment.
    segments: Vec<usize>,
}

/// Where a read lies, without gaps.
#[derive(Debug, Clone)]
struct Hit {
    contig: usize,
    /// Position of the first base of the read, which may lie outside the contig.
    start: i64,
    /// Positions of the matching clouds in the concatenation, ascending.
    clouds: Vec<u32>,
}

/// The best hit of a fragment in one reference.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Best {
    reference: usize,
    matches: usize,
    /// Clouds covered by the fragment.
    clouds: usize,
    contig: usize,
    start: i64,
    strand: Strand,
}

pub struct Fragment {
    pub name: String,
    pub reads: Vec<Vec<u8>>,
}

impl<'a> ReadIndex<'a> {
    pub fn new(references: &'a [Reference], options: &Options) -> Result<Self> {
        let (mut occurrences, mut contigs, mut sequences) = (vec![], vec![], vec![]);
        let mut segments = vec![];
        let mut start = 0usize;
        for (reference, r) in references.iter().enumerate() {
            for c in &r.contigs {
                contigs.push(Place {
                    reference,
                    start: start as i64,
                    segment: segments.len(),
                });
                segments.resize(segments.len() + c.seq.len().div_ceil(SEGMENT), reference);
                for (i, seed) in c.seeds.iter().enumerate() {
                    if let Some(kmer) = *seed {
                        let at = u32::try_from(start + i * options.k).map_err(|_| {
                            Error::Invalid("the references have too many bases in total".into())
                        })?;
                        occurrences.push((kmer, at));
                    }
                }
                start += c.seq.len();
                sequences.push(c);
            }
        }
        if occurrences.is_empty() {
            return Err(Error::Invalid("the references have no k-mers".into()));
        }
        Ok(ReadIndex {
            references,
            k: options.k,
            max_occurrences: options.max_occurrences.unwrap_or(usize::MAX),
            clouds: PositionIndex::new(occurrences),
            contigs,
            sequences,
            segments,
        })
    }

    fn contig(&self, position: u32) -> usize {
        self.contigs
            .partition_point(|c| c.start <= i64::from(position))
            - 1
    }

    /// Clouds on the diagonal of a read, by contig and in order of position.
    fn search(&self, kmers: &[(usize, u64)]) -> Vec<Hit> {
        let mut found: Vec<(i64, u32)> = vec![];
        for &(at, kmer) in kmers {
            let positions = self.clouds.get(kmer);
            if positions.len() <= self.max_occurrences {
                found.extend(positions.iter().map(|&p| (i64::from(p) - at as i64, p)));
            }
        }
        found.sort_unstable();
        let mut hits = vec![];
        for near in found.chunk_by(|a, b| b.0 - a.0 <= BAND) {
            let contig = self.contig(near[0].1);
            let end = self.contigs.get(contig + 1).map_or(i64::MAX, |c| c.start);
            let mut matches: Vec<(u32, i64)> = near
                .iter()
                .filter(|m| self.contigs[contig].start <= i64::from(m.1) && i64::from(m.1) < end)
                .map(|&(diagonal, p)| (p, i64::from(p) - diagonal))
                .collect();
            matches.sort_unstable();
            // Each cloud and each base of the read counts once.
            let mut clouds: Vec<u32> = vec![];
            let mut last = i64::MIN / 2;
            for (p, at) in matches {
                if clouds.last() != Some(&p) && at >= last + self.k as i64 {
                    clouds.push(p);
                    last = at;
                }
            }
            hits.push(Hit {
                contig,
                start: near[near.len() / 2].0 - self.contigs[contig].start,
                clouds,
            });
        }
        hits
    }

    /// Clouds of a contig that are opposite the given k-mers of a read, sorted by offset.
    fn covered<'b>(
        &'b self,
        hit: &'b Hit,
        kmers: &'b [(usize, u64)],
    ) -> impl Iterator<Item = usize> + 'b {
        let k = self.k as i64;
        let seeds = &self.sequences[hit.contig].seeds;
        let first = (hit.start.max(0) + k - 1) / k;
        let end = kmers.last().map_or(0, |m| hit.start + m.0 as i64 + 1);
        let end = ((end.max(0) + k - 1) / k).max(first);
        let known = move |c: usize| {
            let at = (c as i64 * k - hit.start) as usize;
            kmers.binary_search_by_key(&at, |m| m.0).is_ok()
        };
        (first as usize..(end as usize).min(seeds.len()).max(first as usize))
            .filter(move |&c| seeds[c].is_some() && known(c))
    }

    /// The best hit in each reference with at least `min_matches`.
    fn best(&self, reads: &[Vec<u8>], min_matches: usize, max_insert: usize) -> Vec<Best> {
        let k = self.k;
        // K-mers of each read as it is, and of its reverse complement.
        let kmers: Vec<[Vec<(usize, u64)>; 2]> = reads
            .iter()
            .map(|seq| {
                let mut plus = vec![];
                scan(seq, k, |at, code| plus.extend(code.map(|c| (at, c))));
                let minus = plus
                    .iter()
                    .rev()
                    .map(|&(at, c)| (seq.len() - k - at, reverse_complement(c, k)))
                    .collect();
                [plus, minus]
            })
            .collect();
        let mut best: Vec<Best> = vec![];
        let mut offer = |contig: usize, start, strand, matches, clouds: usize| {
            if matches < min_matches {
                return;
            }
            let new = Best {
                reference: self.contigs[contig].reference,
                matches,
                clouds: clouds.max(matches),
                contig,
                start,
                strand,
            };
            match best.iter_mut().find(|b| b.reference == new.reference) {
                Some(old) if old.matches >= new.matches => {}
                Some(old) => *old = new,
                None => best.push(new),
            }
        };
        // Clouds of a mate that was not found. Its place is unknown, so that it may start at any base of a
        // cloud: the place of the other mate serves as a random number. Always taking the most clouds
        // that fit would make such reads look more diverged than they are.
        let expected = |mate: usize, found: &Hit| {
            let base = found.start.div_euclid(k as i64).rem_euclid(k as i64) as usize;
            kmers
                .get(mate)
                .map_or(0, |m| known_length(m[0].len(), k).saturating_sub(base) / k)
        };
        for strand in [Strand::Plus, Strand::Minus] {
            let own = strand as usize;
            let first = self.search(&kmers[0][own]);
            // The second mate comes from the other strand.
            let second = match kmers.get(1) {
                Some(kmers) => self.search(&kmers[1 - own]),
                None => vec![],
            };
            for h in &first {
                let clouds = || self.covered(h, &kmers[0][own]).count() + expected(1, h);
                if h.clouds.len() >= min_matches {
                    offer(h.contig, h.start, strand, h.clouds.len(), clouds());
                }
                for m in second.iter().filter(|m| m.contig == h.contig) {
                    let distance = match strand {
                        Strand::Plus => m.start - h.start,
                        Strand::Minus => h.start - m.start,
                    };
                    if distance < -BAND || distance > max_insert as i64 {
                        continue;
                    }
                    // Mates may overlap; a cloud still counts once.
                    let both = m.clouds.iter().filter(|c| h.clouds.contains(c)).count();
                    let matches = h.clouds.len() + m.clouds.len() - both;
                    if matches >= min_matches {
                        let a = self.covered(h, &kmers[0][own]);
                        let mut covered: Vec<usize> =
                            a.chain(self.covered(m, &kmers[1][1 - own])).collect();
                        covered.sort_unstable();
                        covered.dedup();
                        offer(
                            h.contig,
                            h.start.min(m.start),
                            strand,
                            matches,
                            covered.len(),
                        );
                    }
                }
            }
            for m in second.iter().filter(|m| m.clouds.len() >= min_matches) {
                let clouds = self.covered(m, &kmers[1][1 - own]).count() + expected(0, m);
                offer(m.contig, m.start, strand, m.clouds.len(), clouds);
            }
        }
        best.sort_by_key(|b| b.reference);
        best
    }

    /// For each reference, the others that have nearly all of its sequence or the other way around.
    fn similar(&self) -> Vec<Vec<usize>> {
        let n = self.references.len();
        let mut out = vec![vec![]; n];
        if n < 2 {
            return out;
        }
        // Pairs of adjacent clouds, each with the references that have it.
        let mut pairs: Vec<((u64, u64), usize)> = vec![];
        for (r, reference) in self.references.iter().enumerate() {
            for c in &reference.contigs {
                for w in c.seeds.windows(2) {
                    if let [Some(a), Some(b)] = w {
                        pairs.push(((*a, *b), r));
                    }
                }
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        let mut total = vec![0usize; n];
        for &(_, r) in &pairs {
            total[r] += 1;
        }
        let shared: Vec<Vec<usize>> = (0..n)
            .into_par_iter()
            .map(|other| {
                let mut seen = vec![false; pairs.len()];
                let mut mark = |pair: (u64, u64)| {
                    let first = pairs.partition_point(|p| p.0 < pair);
                    for (i, p) in pairs.iter().enumerate().skip(first) {
                        // All references with the pair are marked together.
                        if p.0 != pair || seen[i] {
                            break;
                        }
                        seen[i] = true;
                    }
                };
                for c in &self.references[other].contigs {
                    let mut kmers = vec![None; c.seq.len()];
                    scan(&c.seq, self.k, |at, code| kmers[at] = code);
                    for at in 0..c.seq.len().saturating_sub(self.k) {
                        if let (Some(a), Some(b)) = (kmers[at], kmers[at + self.k]) {
                            mark((a, b));
                            let [a, b] = [a, b].map(|x| reverse_complement(x, self.k));
                            mark((b, a));
                        }
                    }
                }
                let mut shared = vec![0; n];
                for (p, _) in pairs.iter().zip(&seen).filter(|(_, &seen)| seen) {
                    shared[p.1] += 1;
                }
                shared
            })
            .collect();
        for (r, similar) in out.iter_mut().enumerate() {
            for other in (0..n).filter(|&o| o != r) {
                let same =
                    |a: usize, b: usize| shared[b][a] as f64 >= SAME * total[a].max(1) as f64;
                if same(r, other) || same(other, r) {
                    similar.push(other);
                }
            }
        }
        out
    }

    fn segment(&self, hit: &Best) -> usize {
        let last = self.sequences[hit.contig].seq.len().saturating_sub(1);
        let at = (hit.start.max(0) as usize).min(last);
        self.contigs[hit.contig].segment + at / SEGMENT
    }
}

/// Length of a read without unknown bases that has this many k-mers.
fn known_length(kmers: usize, k: usize) -> usize {
    match kmers {
        0 => 0,
        n => n + k - 1,
    }
}

/// Reference, clouds and matches of each hit of a fragment.
type Pattern = Vec<(usize, usize, usize)>;

/// What was seen of the sample.
#[derive(Default)]
struct Tally {
    fragments: u64,
    /// Fragments by the known length of each read.
    lengths: HashMap<Vec<usize>, u64>,
    /// Fragments with hits, by segment of the best one.
    hits: HashMap<(usize, Pattern), u64>,
    /// Hits of the reversed reads by reference and matches.
    reversed: HashMap<(usize, usize), u64>,
    /// The same hits by fragment, without those in references for which another one matches the fragment
    /// itself better: a hit by chance would then not count.
    chance: HashMap<Pattern, u64>,
}

impl Tally {
    fn merge(mut self, other: Tally) -> Tally {
        fn add<K: std::hash::Hash + Eq>(to: &mut HashMap<K, u64>, from: HashMap<K, u64>) {
            for (key, n) in from {
                *to.entry(key).or_insert(0) += n;
            }
        }
        if self.fragments < other.fragments {
            return other.merge(self);
        }
        self.fragments += other.fragments;
        add(&mut self.lengths, other.lengths);
        add(&mut self.hits, other.hits);
        add(&mut self.reversed, other.reversed);
        add(&mut self.chance, other.chance);
        self
    }
}

/// A group of relatives of a reference.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Relatives {
    pub fraction: f64,
    pub kappa_ud: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Source {
    pub reference: String,
    /// Fragments with a hit; those with hits in several references are split.
    pub hits: f64,
    /// Fragments that have a hit if reversed.
    pub hits_reversed: u64,
    /// Number of `hits` expected by chance: the hits of reversed fragments, less those of fragments that
    /// another reference explains better, and split between references like `hits`.
    pub hits_by_chance: f64,
    /// Fraction of the fragments with a hit, less those by chance: what was found without extrapolation.
    pub detected: f64,
    /// Fraction of the fragments that come from genomes like this one, corrected for fragments
    /// without a hit and for hits by chance. Absent with less than one hit more than by chance, and if
    /// nearly all such fragments would be missed: see `at_most`.
    pub fraction: Option<Estimate>,
    /// Upper limit of the fraction if `sensitivity` is too low to estimate it. `detected` is the lower one.
    pub at_most: Option<f64>,
    /// The same with only one model of how divergence varies between reads: a beta distribution of
    /// the match rate, or a gamma distribution of the substitution rate. `fraction` is that of the
    /// model that fits better, with an interval that covers both.
    pub fraction_beta: Option<Estimate>,
    pub fraction_gamma: Option<Estimate>,
    /// Estimated chance that such a fragment has a hit.
    pub sensitivity: Option<f64>,
    /// Mean divergence of these fragments, including sequencing errors.
    pub kappa_ud: Option<Estimate>,
    pub kappa_cud: Option<Estimate>,
    /// Groups of relatives of different divergence, closest first: two if the matches clearly show them.
    pub groups: Vec<Relatives>,
    /// Other references that are too similar to tell whose the reads are. Only the sum of the fractions
    /// is then known, and the interval goes from 0 to the sum of the upper ends.
    pub similar: Vec<String>,
    /// False if there are too few hits, or if they are too diverged to extrapolate to the rest.
    pub reliable: bool,
    /// Hits by number of matching clouds.
    pub by_matches: BTreeMap<usize, f64>,
    pub by_matches_reversed: BTreeMap<usize, u64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Sample {
    pub version: String,
    pub k: usize,
    pub min_matches: usize,
    pub paired: bool,
    /// Reads, or pairs of reads.
    pub fragments: u64,
    pub fragments_hit: u64,
    pub sources: Vec<Source>,
}

pub const HITS_HEADER: &str = "read\treference\tcontig\tstart\tstrand\tmatches\tclouds";

/// Compares a sample with the references, and writes the hits of each fragment to `table`.
pub fn compare(
    references: &[Reference],
    reads: &Path,
    mates: Option<&PathBuf>,
    options: &Options,
    mut table: Option<(&Path, &mut (dyn Write + Send))>,
) -> Result<Sample> {
    let paired = mates.is_some();
    let min_matches = options.min_matches.unwrap_or(if paired { 3 } else { 2 });
    if min_matches == 0 {
        return Err(Error::Invalid("min_matches must be at least 1".into()));
    }
    let index = ReadIndex::new(references, options)?;
    let mut input = Input::open(reads, mates)?;
    let mut tally = Tally::default();
    let wanted = table.is_some();
    if let Some((path, out)) = &mut table {
        writeln!(out, "{HITS_HEADER}").map_err(Error::io(path))?;
    }
    let mut batch = input.batch()?;
    while !batch.is_empty() {
        let search = || {
            let chunks: Vec<(Tally, String)> = batch
                .par_chunks(256)
                .map(|chunk| tally_chunk(&index, chunk, min_matches, options.max_insert, wanted))
                .collect();
            chunks
        };
        let (chunks, next) = rayon::join(search, || input.batch());
        for (part, text) in chunks {
            tally = tally.merge(part);
            if let Some((path, out)) = &mut table {
                out.write_all(text.as_bytes()).map_err(Error::io(path))?;
            }
        }
        batch = next?;
    }
    if tally.fragments == 0 {
        return Err(Error::parse(reads, "no reads"));
    }
    Ok(Sample {
        version: env!("CARGO_PKG_VERSION").into(),
        k: options.k,
        min_matches,
        paired,
        fragments: tally.fragments,
        fragments_hit: tally.hits.values().sum(),
        sources: estimate(&index, &tally, min_matches),
    })
}

fn tally_chunk(
    index: &ReadIndex,
    chunk: &[Fragment],
    min_matches: usize,
    max_insert: usize,
    wanted: bool,
) -> (Tally, String) {
    let mut tally = Tally::default();
    let mut text = String::new();
    for f in chunk {
        tally.fragments += 1;
        let known = |seq: &Vec<u8>| {
            let mut kmers = 0;
            scan(seq, index.k, |_, code| kmers += usize::from(code.is_some()));
            known_length(kmers, index.k)
        };
        let lengths = f.reads.iter().map(known).collect();
        *tally.lengths.entry(lengths).or_insert(0) += 1;
        let best = index.best(&f.reads, min_matches, max_insert);
        if let Some(top) = best
            .iter()
            .max_by_key(|b| (b.matches, std::cmp::Reverse(b.reference)))
        {
            let pattern = best
                .iter()
                .map(|b| (b.reference, b.clouds, b.matches))
                .collect();
            let key = (index.segment(top), pattern);
            *tally.hits.entry(key).or_insert(0) += 1;
        }
        if wanted {
            for b in &best {
                text += &format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                    f.name,
                    index.references[b.reference].name,
                    index.sequences[b.contig].name,
                    b.start,
                    b.strand,
                    b.matches,
                    b.clouds
                );
            }
        }
        let reversed: Vec<Vec<u8>> = f
            .reads
            .iter()
            .map(|r| r.iter().rev().copied().collect())
            .collect();
        let mut chance: Pattern = vec![];
        for b in index.best(&reversed, min_matches, max_insert) {
            *tally.reversed.entry((b.reference, b.matches)).or_insert(0) += 1;
            let better = |o: &Best| o.reference != b.reference && o.matches > b.matches;
            if !best.iter().any(better) {
                chance.push((b.reference, b.clouds, b.matches));
            }
        }
        if !chance.is_empty() {
            *tally.chance.entry(chance).or_insert(0) += 1;
        }
    }
    (tally, text)
}

/// Hits of one segment with the same pattern.
struct Seen {
    pattern: Pattern,
    count: f64,
}

/// How the match rate of clouds varies between reads.
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    /// Beta distribution of the match rate.
    Beta,
    /// Gamma distribution of the substitution rate.
    Gamma,
}

/// Logarithms of the expected numbers of substitutions per cloud over which `Gamma` sums.
fn grid() -> impl Iterator<Item = f64> {
    (0..=110).map(|i| -8.0 + 0.1 * f64::from(i))
}

/// Largest shape of a gamma distribution that the grid resolves.
const MAX_SHAPE: f64 = 100.0;
/// Largest mean number of substitutions per cloud.
const MAX_MEAN: f64 = 12.0;

/// Weights of the points of the grid.
fn weights(point: &Point) -> Vec<f64> {
    let mean = MAX_MEAN * sigmoid(point[1]);
    let shape = MAX_SHAPE * sigmoid(-point[2]);
    let logs: Vec<f64> = grid().map(|x| shape * (x - x.exp() / mean)).collect();
    let most = logs.iter().copied().fold(f64::MIN, f64::max);
    let mut out: Vec<f64> = logs.iter().map(|l| (l - most).exp()).collect();
    let sum: f64 = out.iter().sum();
    out.iter_mut().for_each(|w| *w /= sum);
    out
}

/// For each number of clouds `n`, the chance of `m` matches at each point of the grid.
struct Binomials(Vec<Vec<Vec<f64>>>);

impl Binomials {
    fn new(most: usize) -> Self {
        let rates: Vec<f64> = grid().map(|x| (-x.exp()).exp()).collect();
        let of = |n: usize| {
            let mut choose = 1.0;
            (0..=n)
                .map(|m| {
                    if m > 0 {
                        choose *= (n - m + 1) as f64 / m as f64;
                    }
                    let chance =
                        |p: &f64| choose * p.powi(m as i32) * (1.0 - p).powi((n - m) as i32);
                    rates.iter().map(chance).collect()
                })
                .collect()
        };
        Binomials((0..=most).map(of).collect())
    }
}

/// Parameters of one reference: those of a single group of relatives, then level and spread of a second
/// group, and its share of the reads.
type Params = [f64; 6];

fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

/// The model of one reference.
#[derive(Clone, Copy)]
struct Fit {
    params: Params,
    /// Whether there are two groups of relatives with different divergence.
    two: bool,
    fraction: f64,
    log_likelihood: f64,
}

/// Fragments that cover the same number of clouds, by matches; 0 stands for no hit.
struct Group {
    clouds: usize,
    counts: Vec<(usize, f64)>,
}

#[derive(Clone)]
struct Sampled<'a> {
    shape: Shape,
    binomials: &'a Binomials,
    k: usize,
    fragments: f64,
    /// Fraction of the fragments that cover each number of clouds.
    clouds: &'a BTreeMap<usize, f64>,
    min_matches: usize,
    /// Hits by chance, before they are split between references.
    chance: &'a [(&'a Pattern, f64)],
    /// Hits by chance per fragment, by reference and matches.
    random: Vec<Vec<f64>>,
}

impl Sampled<'_> {
    /// The share and the `Point` of each group. Two groups are both kept within `REACH`: more diverged
    /// reads leave so few hits that any number of them fits.
    fn groups_of(&self, p: &Params, two: bool) -> impl Iterator<Item = (f64, Point)> {
        let furthest = self.level((1.0 - REACH).powi(self.k as i32));
        let near = |level: f64| match self.shape {
            _ if !two => level,
            Shape::Beta => level.max(furthest),
            Shape::Gamma => level.min(furthest),
        };
        let second = if two { sigmoid(p[5]) } else { 0.0 };
        [
            (1.0 - second, [p[0], near(p[1]), p[2]]),
            (second, [p[0], near(p[3]), p[4]]),
        ]
        .into_iter()
        .take(if two { 2 } else { 1 })
    }

    /// Chance of each number of matches in a read from the genome that covers `n` clouds.
    fn chances(&self, params: &Params, two: bool, n: usize) -> Vec<f64> {
        let mut out = vec![0.0; n + 1];
        for (share, point) in self.groups_of(params, two) {
            for (sum, p) in out.iter_mut().zip(self.group_chances(&point, n)) {
                *sum += share * p;
            }
        }
        out
    }

    fn group_chances(&self, point: &Point, n: usize) -> Vec<f64> {
        match self.shape {
            Shape::Beta => {
                let (_, a, b) = natural(point);
                let mut p = (0..n).fold(1.0, |p, i| p * (b + i as f64) / (a + b + i as f64));
                (0..=n)
                    .map(|m| {
                        let now = p;
                        if m < n {
                            let left = (n - m) as f64;
                            p *= left / (m + 1) as f64 * (a + m as f64) / (left - 1.0 + b);
                        }
                        now
                    })
                    .collect()
            }
            Shape::Gamma => {
                let weights = weights(point);
                let mean = |at: &Vec<f64>| at.iter().zip(&weights).map(|(p, w)| p * w).sum();
                self.binomials.0[n].iter().map(mean).collect()
            }
        }
    }

    /// Logarithm of the chance of each number of matches in any read that covers `n` clouds; 0 stands
    /// for no hit.
    fn logs(&self, r: usize, params: &Params, two: bool, n: usize) -> Vec<f64> {
        let absent = natural(&[params[0], params[1], params[2]]).0;
        let random = &self.random[r];
        let random_total: f64 = random.iter().sum();
        let chances = self.chances(params, two, n);
        let missed: f64 = chances.iter().take(self.min_matches).sum();
        (0..=n)
            .map(|m| {
                let likelihood = if m == 0 {
                    absent * (1.0 - random_total).max(0.0) + (1.0 - absent) * missed
                } else {
                    let random = random.get(m).copied().unwrap_or(0.0);
                    absent * random + (1.0 - absent) * chances[m]
                };
                likelihood.max(1e-300).ln()
            })
            .collect()
    }

    fn log_likelihood(&self, r: usize, groups: &[Group], params: &Params, two: bool) -> f64 {
        let mut sum = 0.0;
        for g in groups {
            let logs = self.logs(r, params, two, g.clouds);
            for &(m, count) in &g.counts {
                sum += count * logs[m];
            }
        }
        sum
    }

    /// Fraction, and the two kappas.
    fn values(&self, params: &Params, two: bool) -> [f64; 3] {
        let mut out = [0.0; 3];
        for (share, point) in self.groups_of(params, two) {
            let [fraction, ud, cud] = self.group_values(&point);
            out = [fraction, out[1] + share * ud, out[2] + share * cud];
        }
        out
    }

    fn groups(&self, fit: &Fit) -> Vec<Relatives> {
        let mut out: Vec<Relatives> = self
            .groups_of(&fit.params, fit.two)
            .map(|(share, point)| {
                let [fraction, kappa_ud, _] = self.group_values(&point);
                Relatives {
                    fraction: share * fraction,
                    kappa_ud,
                }
            })
            .collect();
        out.sort_by(|a, b| a.kappa_ud.total_cmp(&b.kappa_ud));
        out
    }

    fn group_values(&self, point: &Point) -> [f64; 3] {
        match self.shape {
            Shape::Beta => {
                let q = quantities(point, 0.0, self.k);
                [1.0 - q[0], q[2], q[3]]
            }
            Shape::Gamma => {
                let weights = weights(point);
                let kappa = |sites: f64| {
                    let changed = |(x, w): (f64, &f64)| w * -(-x.exp() / sites).exp_m1();
                    grid().zip(&weights).map(changed).sum()
                };
                let k = self.k as f64;
                [1.0 - natural(point).0, kappa(k), kappa(k / 3.0)]
            }
        }
    }

    /// Splits hits between references, then fits each; repeated until the split is stable.
    fn fit(&self, seen: &[(&Seen, f64)], start: &[Option<Fit>], rough: bool) -> Vec<Option<Fit>> {
        let mut fits = start.to_vec();
        let several = seen.iter().any(|(s, _)| s.pattern.len() > 1);
        let rounds = match (several, rough) {
            (false, _) => 1,
            (true, true) => 5,
            (true, false) => 100,
        };
        let mut model = self.clone();
        for _ in 0..rounds {
            let chances = model.all_chances(&fits);
            model.random = model.by_chance(&fits, &chances);
            let groups = model.split(seen, &fits, &chances);
            let mut change: f64 = 0.0;
            for (r, (groups, hits)) in groups.iter().enumerate() {
                let old = fits[r].map_or(0.0, |f| f.fraction);
                fits[r] = model.fit_one(r, groups, *hits, fits[r], rough);
                let new = fits[r].map_or(0.0, |f| f.fraction);
                change = change.max((new - old).abs() / new.max(1e-9));
            }
            if change < 1e-4 {
                break;
            }
        }
        fits
    }

    /// `chances` of every reference and number of clouds.
    fn all_chances(&self, fits: &[Option<Fit>]) -> Vec<Vec<Vec<f64>>> {
        let of = |f: &Fit| {
            (0..self.binomials.0.len())
                .map(|n| self.chances(&f.params, f.two, n))
                .collect()
        };
        fits.iter().map(|f| f.as_ref().map_or(vec![], of)).collect()
    }

    /// Share of each hit of a pattern that belongs to each of its references.
    fn shares(
        &self,
        pattern: &Pattern,
        fits: &[Option<Fit>],
        chances: &[Vec<Vec<f64>>],
    ) -> Vec<f64> {
        let most = pattern.iter().map(|p| p.2).max().unwrap_or(0);
        let weights: Vec<f64> = pattern
            .iter()
            .map(|&(r, n, m)| {
                let expected =
                    fits[r].map_or(1.0, |f| f.fraction.max(1e-9) * chances[r][n][m].max(1e-30));
                expected * (PREFERENCE * (m as f64 - most as f64)).exp()
            })
            .collect();
        let sum: f64 = weights.iter().sum();
        weights.iter().map(|w| w / sum).collect()
    }

    /// Hits by chance per fragment, by reference and matches, split like other hits.
    fn by_chance(&self, fits: &[Option<Fit>], chances: &[Vec<Vec<f64>>]) -> Vec<Vec<f64>> {
        let mut out = vec![vec![0.0; self.binomials.0.len()]; fits.len()];
        for (pattern, count) in self.chance {
            let shares = self.shares(pattern, fits, chances);
            for (&(r, _, m), share) in pattern.iter().zip(shares) {
                out[r][m] += count * share / self.fragments;
            }
        }
        out
    }

    fn split(
        &self,
        seen: &[(&Seen, f64)],
        fits: &[Option<Fit>],
        chances: &[Vec<Vec<f64>>],
    ) -> Vec<(Vec<Group>, f64)> {
        let mut counts = vec![BTreeMap::<usize, BTreeMap<usize, f64>>::new(); fits.len()];
        for (s, times) in seen {
            let shares = self.shares(&s.pattern, fits, chances);
            for (&(r, n, m), share) in s.pattern.iter().zip(shares) {
                *counts[r].entry(n).or_default().entry(m).or_insert(0.0) += times * s.count * share;
            }
        }
        counts
            .into_iter()
            .map(|mut by_clouds| {
                let hits: f64 = by_clouds.values().flat_map(BTreeMap::values).sum();
                // Fragments without a hit, by the number of clouds they would cover. Mates may overlap,
                // so the numbers do not match exactly and are scaled to the right total.
                let mut missed: Vec<(usize, f64)> = self
                    .clouds
                    .iter()
                    .map(|(&n, share)| {
                        let hits: f64 = by_clouds.get(&n).map_or(0.0, |m| m.values().sum());
                        (n, (share * self.fragments - hits).max(0.0))
                    })
                    .collect();
                let total: f64 = missed.iter().map(|m| m.1).sum();
                let scale = (self.fragments - hits).max(0.0) / total.max(1e-9);
                missed.iter_mut().for_each(|m| m.1 *= scale);
                for (n, count) in missed {
                    by_clouds.entry(n).or_default().insert(0, count);
                }
                let groups = by_clouds
                    .into_iter()
                    .map(|(clouds, counts)| Group {
                        clouds,
                        counts: counts.into_iter().collect(),
                    })
                    .collect();
                (groups, hits)
            })
            .collect()
    }

    fn fit_one(
        &self,
        r: usize,
        groups: &[Group],
        hits: f64,
        start: Option<Fit>,
        rough: bool,
    ) -> Option<Fit> {
        if hits <= 0.0 {
            return None;
        }
        let tolerance = if rough { 1e-3 } else { 1e-7 };
        let (params, two) = match start {
            Some(f) if f.two => {
                let cost = |p: &Params| self.cost(r, groups, p, true);
                (minimize(cost, f.params, 0.2, tolerance), true)
            }
            _ => {
                let widen = |p: &Point| [p[0], p[1], p[2], 0.0, 0.0, 0.0];
                let cost = |p: &Point| self.cost(r, groups, &widen(p), false);
                let point = match start {
                    Some(f) => {
                        let p = f.params;
                        minimize(cost, [p[0], p[1], p[2]], 0.2, tolerance)
                    }
                    None => {
                        let absent = (1.0 - hits / self.fragments).clamp(1e-6, 1.0 - 1e-6);
                        let rate = match_rate(groups);
                        // Hits with few matches may be typical or the upper tail: start from both.
                        [rate, rate * 0.5]
                            .map(|rate| {
                                let start = [logit(absent), self.level(rate), -3.0];
                                minimize(cost, start, 1.0, 1e-7)
                            })
                            .into_iter()
                            .min_by(|a, b| cost(a).total_cmp(&cost(b)))?
                    }
                };
                (widen(&point), false)
            }
        };
        Some(self.finish(r, groups, params, two))
    }

    fn finish(&self, r: usize, groups: &[Group], params: Params, two: bool) -> Fit {
        Fit {
            params,
            two,
            fraction: self.values(&params, two)[0],
            log_likelihood: self.log_likelihood(r, groups, &params, two),
        }
    }

    /// Parameter for a mean match rate.
    fn level(&self, rate: f64) -> f64 {
        match self.shape {
            Shape::Beta => logit(rate),
            Shape::Gamma => logit(-rate.ln() / MAX_MEAN),
        }
    }

    fn cost(&self, r: usize, groups: &[Group], p: &Params, two: bool) -> f64 {
        // Weak pull towards the middle keeps parameters without information finite.
        let far: f64 = p.iter().map(|x| (x / 14.0).powi(2)).sum();
        0.01 * far - self.log_likelihood(r, groups, p, two)
    }

    /// The best fit with two groups of relatives.
    fn fit_two(&self, r: usize, groups: &[Group], one: &Fit) -> Option<Fit> {
        let cost = |p: &Params| self.cost(r, groups, p, true);
        let changed = -match_rate(groups).ln();
        // Substitutions per cloud of both groups, relative to the mean, and the share of the second.
        let params = [(0.2, 1.5, 0.5), (0.2, 1.2, 0.9), (0.7, 3.0, 0.3)]
            .map(|(near, far, share)| {
                let level = |times: f64| self.level((-changed * times).exp().clamp(0.001, 0.999));
                let start = [
                    one.params[0],
                    level(near),
                    -3.0,
                    level(far),
                    -3.0,
                    logit(share),
                ];
                minimize(cost, start, 0.7, 1e-6)
            })
            .into_iter()
            .min_by(|a, b| cost(a).total_cmp(&cost(b)))?;
        Some(self.finish(r, groups, params, true))
    }

    /// Fits two groups of relatives to each reference for which this is better: clearly, and possibly.
    fn with_two(&self, segments: &[Vec<Seen>], fits: &[Option<Fit>]) -> [Vec<Option<Fit>>; 2] {
        let all: Vec<(&Seen, f64)> = segments.iter().flatten().map(|s| (s, 1.0)).collect();
        let chances = self.all_chances(fits);
        let groups = self.split(&all, fits, &chances);
        let (mut clear, mut possible) = (fits.to_vec(), fits.to_vec());
        for (r, (groups, _)) in groups.iter().enumerate() {
            let Some(one) = fits[r] else { continue };
            let Some(two) = self.fit_two(r, groups, &one) else {
                continue;
            };
            let gains: Vec<Vec<f64>> = (0..self.binomials.0.len())
                .map(|n| {
                    let [a, b] = [&one, &two].map(|f| self.logs(r, &f.params, f.two, n));
                    a.iter().zip(b).map(|(a, b)| b - a).collect()
                })
                .collect();
            // Reads of the same segment are alike, so that the number of segments counts, not that of reads.
            let of_segments: Vec<f64> = segments
                .iter()
                .map(|seen| {
                    let mut sum = 0.0;
                    for s in seen {
                        let Some(i) = s.pattern.iter().position(|p| p.0 == r) else {
                            continue;
                        };
                        let share = self.shares(&s.pattern, fits, &chances)[i];
                        sum += s.count * share * gains[s.pattern[i].1][s.pattern[i].2];
                    }
                    sum
                })
                .collect();
            let count = of_segments.len() as f64;
            let sum: f64 = of_segments.iter().sum();
            let squares: f64 = of_segments.iter().map(|x| x * x).sum();
            let deviation = (squares - sum * sum / count).max(0.0).sqrt();
            let gain = two.log_likelihood - one.log_likelihood;
            if gain > MIN_GAIN && gain > POSSIBLE * deviation {
                possible[r] = Some(two);
                if gain > CLEAR * deviation {
                    clear[r] = Some(two);
                }
            }
        }
        [clear, possible]
    }
}

/// Mean match rate of the hits.
fn match_rate(groups: &[Group]) -> f64 {
    let (mut matched, mut clouds) = (0.0, 0.0);
    for g in groups {
        for &(m, count) in g.counts.iter().filter(|c| c.0 > 0) {
            matched += m as f64 * count;
            clouds += g.clouds as f64 * count;
        }
    }
    (matched / clouds).clamp(0.001, 0.999)
}

/// Counts of the hits of all fragments, by reference and matches.
type ByMatches = Vec<BTreeMap<usize, f64>>;

/// Results with one model.
struct Outcome {
    fits: Vec<Option<Fit>>,
    split: ByMatches,
    /// Hits by chance of each reference.
    by_chance: Vec<f64>,
    /// Fraction and the two kappas of each reference.
    estimates: Vec<Option<[Estimate; 3]>>,
    /// The same with a second group of relatives where that is possible, but not clear.
    wide: Vec<Option<[Estimate; 3]>>,
    groups: Vec<Vec<Relatives>>,
}

/// A resampled data set.
struct Replicate {
    /// How often each segment is used.
    times: Vec<f64>,
    fragments: f64,
    /// Number of each pattern of hits by chance.
    chance: Vec<f64>,
}

fn estimate(index: &ReadIndex, tally: &Tally, min_matches: usize) -> Vec<Source> {
    let k = index.k;
    let references = index.references.len();
    let fragments = tally.fragments as f64;
    let mut clouds: BTreeMap<usize, f64> = BTreeMap::new();
    // Sorted, so that sums do not depend on the order of the map.
    let lengths: BTreeMap<_, _> = tally.lengths.iter().collect();
    for (lengths, &count) in lengths {
        // A read starts at any base of a cloud with equal chance.
        let mut covered = BTreeMap::from([(0usize, count as f64 / fragments)]);
        for &length in lengths {
            let mut next = BTreeMap::new();
            for (n, share) in covered {
                for offset in 0..k {
                    let more = length.saturating_sub(offset) / k;
                    *next.entry(n + more).or_insert(0.0) += share / k as f64;
                }
            }
            covered = next;
        }
        for (n, share) in covered {
            *clouds.entry(n).or_insert(0.0) += share;
        }
    }
    let mut segments: Vec<Vec<Seen>> = index.segments.iter().map(|_| vec![]).collect();
    let mut hits: Vec<_> = tally.hits.iter().collect();
    hits.sort();
    let mut most = clouds.keys().last().copied().unwrap_or(0);
    for ((segment, pattern), &count) in hits {
        most = pattern.iter().fold(most, |most, p| most.max(p.1));
        segments[*segment].push(Seen {
            pattern: pattern.clone(),
            count: count as f64,
        });
    }
    let mut reversed = vec![BTreeMap::new(); references];
    for (&(r, m), &count) in &tally.reversed {
        reversed[r].insert(m, count);
    }
    let mut chance: Vec<(&Pattern, f64)> = tally
        .chance
        .iter()
        .map(|(pattern, &n)| (pattern, n as f64))
        .collect();
    chance.sort_by(|a, b| a.0.cmp(b.0));
    most = chance
        .iter()
        .flat_map(|c| c.0)
        .fold(most, |most, p| most.max(p.1));

    // Segments are resampled within each reference. Hits by chance, and fragments without a hit, vary
    // independently of them.
    let of_reference: Vec<Vec<usize>> = (0..references)
        .map(|r| {
            let own = |s: &usize| index.segments[*s] == r;
            (0..index.segments.len()).filter(own).collect()
        })
        .collect();
    let hits_of: Vec<f64> = segments
        .iter()
        .map(|s| s.iter().map(|s| s.count).sum())
        .collect();
    let without = fragments - hits_of.iter().sum::<f64>();
    let mut rng = Rng(1);
    let replicates: Vec<Replicate> = (0..REPLICATES)
        .map(|_| {
            let mut times = vec![0.0; segments.len()];
            for own in &of_reference {
                for _ in own {
                    times[own[rng.below(own.len())]] += 1.0;
                }
            }
            let hits: f64 = times.iter().zip(&hits_of).map(|(t, n)| t * n).sum();
            Replicate {
                times,
                fragments: (hits + poisson(&mut rng, without)).max(1.0),
                chance: chance.iter().map(|c| poisson(&mut rng, c.1)).collect(),
            }
        })
        .collect();

    let binomials = Binomials::new(most);
    let outcome = |shape: Shape| {
        let mut sampled = Sampled {
            shape,
            binomials: &binomials,
            k,
            fragments,
            clouds: &clouds,
            min_matches,
            chance: &chance,
            random: vec![vec![0.0; most + 1]; references],
        };
        let all: Vec<(&Seen, f64)> = segments.iter().flatten().map(|s| (s, 1.0)).collect();
        let one = sampled.fit(&all, &vec![None; references], false);
        sampled.random = sampled.by_chance(&one, &sampled.all_chances(&one));
        let [clear, possible] = sampled.with_two(&segments, &one);
        let twos = |fits: &[Option<Fit>]| fits.iter().flatten().filter(|f| f.two).count();
        let fits = match twos(&clear) {
            0 => one,
            _ => sampled.fit(&all, &clear, false),
        };
        let wide = (twos(&possible) > twos(&clear)).then(|| sampled.fit(&all, &possible, false));
        let chances = sampled.all_chances(&fits);
        let by_chance = sampled
            .by_chance(&fits, &chances)
            .iter()
            .map(|rates| rates.iter().sum::<f64>() * fragments)
            .collect();
        let mut split = vec![BTreeMap::new(); references];
        for (s, _) in &all {
            let shares = sampled.shares(&s.pattern, &fits, &chances);
            for (&(r, _, m), share) in s.pattern.iter().zip(shares) {
                *split[r].entry(m).or_insert(0.0) += s.count * share;
            }
        }
        // Values with their intervals.
        let resample = |fits: &[Option<Fit>]| -> Vec<Option<[Estimate; 3]>> {
            let values: Vec<Vec<Option<[f64; 3]>>> = replicates
                .par_iter()
                .map(|replicate| {
                    let chance: Vec<_> = chance
                        .iter()
                        .zip(&replicate.chance)
                        .filter(|(_, &n)| n > 0.0)
                        .map(|(c, &n)| (c.0, n))
                        .collect();
                    let sampled = Sampled {
                        chance: &chance,
                        fragments: replicate.fragments,
                        ..sampled.clone()
                    };
                    let seen: Vec<(&Seen, f64)> = segments
                        .iter()
                        .zip(&replicate.times)
                        .filter(|(_, &t)| t > 0.0)
                        .flat_map(|(s, &t)| s.iter().map(move |s| (s, t)))
                        .collect();
                    let fits = sampled.fit(&seen, fits, true);
                    fits.iter()
                        .map(|f| f.map(|f| sampled.values(&f.params, f.two)))
                        .collect()
                })
                .collect();
            (0..references)
                .map(|r| {
                    let best = fits[r].map(|f| sampled.values(&f.params, f.two))?;
                    Some([0, 1, 2].map(|i| {
                        // Without hits, nothing comes from the reference and its divergence is unknown.
                        let mut all: Vec<f64> = values
                            .iter()
                            .filter_map(|v| v[r].map_or((i == 0).then_some(0.0), |v| Some(v[i])))
                            .collect();
                        all.sort_by(f64::total_cmp);
                        let at = |q: f64| {
                            all.get((q * all.len().saturating_sub(1) as f64).round() as usize)
                        };
                        Estimate {
                            value: best[i],
                            low: at(0.025).copied().unwrap_or(0.0),
                            high: at(0.975).copied().unwrap_or(1.0),
                        }
                    }))
                })
                .collect()
        };
        let estimates = resample(&fits);
        Outcome {
            groups: fits
                .iter()
                .map(|f| f.map_or(vec![], |f| sampled.groups(&f)))
                .collect(),
            wide: wide.map_or(vec![None; references], |w| resample(&w)),
            fits,
            split,
            by_chance,
            estimates,
        }
    };
    let (beta, gamma) = rayon::join(|| outcome(Shape::Beta), || outcome(Shape::Gamma));

    let similar = index.similar();
    // Conserved pieces leave a reference that is absent a tiny share of the hits of others. Less than one hit
    // says nothing about its fraction and divergence. The same holds if there are no more than by chance.
    let found = |o: &Outcome, r: usize| o.split[r].values().sum::<f64>() - o.by_chance[r] >= 1.0;
    let upper = |r: usize| {
        if !found(&beta, r) && !found(&gamma, r) {
            return 0.0;
        }
        let ends = [&beta, &gamma]
            .into_iter()
            .flat_map(|o| [&o.estimates[r], &o.wide[r]]);
        ends.flatten().map(|e| e[0].high).fold(0.0, f64::max)
    };
    (0..references)
        .map(|r| {
            let likelihood = |o: &Outcome| o.fits[r].map_or(f64::MIN, |f| f.log_likelihood);
            let (best, other) = if likelihood(&beta) > likelihood(&gamma) {
                (&beta, &gamma)
            } else {
                (&gamma, &beta)
            };
            let both = |i: usize| {
                let mut out = best.estimates[r]?[i];
                for more in [&other.estimates, &best.wide, &other.wide] {
                    if let Some(e) = &more[r] {
                        out.low = out.low.min(e[i].low);
                        out.high = out.high.max(e[i].high);
                    }
                }
                Some(out)
            };
            let found = found(best, r);
            let mut fraction = match (found, similar[r].is_empty()) {
                (true, _) => both(0),
                (false, true) => None,
                // Its hits may have gone to a reference that is nearly identical.
                (false, false) => Some(Estimate {
                    value: 0.0,
                    low: 0.0,
                    high: 0.0,
                }),
            };
            if let (Some(f), false) = (&mut fraction, similar[r].is_empty()) {
                f.low = 0.0;
                f.high = (f.high + similar[r].iter().map(|&o| upper(o)).sum::<f64>()).min(1.0);
            }
            if let Some(f) = &mut fraction {
                // Less than one fragment cannot be told from none.
                if f.low * fragments < 1.0 {
                    f.low = 0.0;
                }
            }
            let hits: f64 = best.split[r].values().sum();
            let hits_by_chance = best.by_chance[r];
            let sensitivity = |f: Estimate| {
                let by_chance = hits_by_chance * (1.0 - f.value);
                ((hits - by_chance) / fragments / f.value).clamp(0.0, 1.0)
            };
            let sensitivity = fraction.filter(|f| f.value > 0.0).map(sensitivity);
            let extrapolated = found && sensitivity.is_none_or(|s| s >= MIN_EXTRAPOLATED);
            let at_most = fraction.filter(|_| found && !extrapolated).map(|f| f.high);
            let fraction = fraction.filter(|_| at_most.is_none());
            let kappa = |i: usize| both(i).filter(|_| extrapolated);
            let kappa_ud = kappa(1);
            let reliable = fraction.zip(kappa_ud).is_some_and(|(f, kappa)| {
                hits - hits_by_chance >= 50.0
                    && f.high <= 2.0 * f.low
                    && sensitivity.is_some_and(|s| s >= MIN_SENSITIVITY)
                    && kappa.high - kappa.low <= 0.05
            });
            Source {
                reference: index.references[r].name.clone(),
                hits,
                hits_reversed: reversed[r].values().sum(),
                hits_by_chance,
                detected: ((hits - hits_by_chance) / fragments).max(0.0),
                sensitivity,
                fraction,
                at_most,
                fraction_beta: beta.estimates[r].map(|e| e[0]).filter(|_| extrapolated),
                fraction_gamma: gamma.estimates[r].map(|e| e[0]).filter(|_| extrapolated),
                kappa_ud,
                kappa_cud: kappa(2),
                groups: if extrapolated {
                    best.groups[r].clone()
                } else {
                    vec![]
                },
                similar: similar[r]
                    .iter()
                    .map(|&o| index.references[o].name.clone())
                    .collect(),
                reliable,
                by_matches: best.split[r].clone(),
                by_matches_reversed: reversed[r].clone(),
            }
        })
        .collect()
}

/// A Poisson number with the given mean.
fn poisson(rng: &mut Rng, mean: f64) -> f64 {
    let mut uniform = || (rng.below(1 << 53) as f64 + 0.5) / (1u64 << 53) as f64;
    if mean > 100.0 {
        // Box-Muller; the normal approximation is close enough here.
        let normal = (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos();
        return (mean + mean.sqrt() * normal).round().max(0.0);
    }
    let (limit, mut product, mut n) = ((-mean).exp(), uniform(), 0.0);
    while product > limit {
        product *= uniform();
        n += 1.0;
    }
    n
}

/// Reads FASTA or FASTQ, plain or gzipped, one record at a time.
struct Records {
    path: PathBuf,
    input: Box<dyn BufRead + Send>,
    line: Vec<u8>,
    number: usize,
    fastq: bool,
    /// Header of the next FASTA record.
    next: Option<Vec<u8>>,
}

impl Records {
    fn open(path: &Path) -> Result<Self> {
        let file = std::fs::File::open(path).map_err(Error::io(path))?;
        let mut plain = BufReader::with_capacity(1 << 20, file);
        let zipped = plain
            .fill_buf()
            .map_err(Error::io(path))?
            .starts_with(&[0x1f, 0x8b]);
        let mut input: Box<dyn BufRead + Send> = if zipped {
            let unzip: Box<dyn Read + Send> = Box::new(MultiGzDecoder::new(plain));
            Box::new(BufReader::with_capacity(1 << 20, unzip))
        } else {
            Box::new(plain)
        };
        let first = input.fill_buf().map_err(Error::io(path))?.first().copied();
        let fastq = match first {
            Some(b'@') => true,
            Some(b'>') | None => false,
            _ => return Err(Error::parse(path, "neither FASTA nor FASTQ")),
        };
        Ok(Records {
            path: path.to_owned(),
            input,
            line: vec![],
            number: 0,
            fastq,
            next: None,
        })
    }

    /// Reads a line without its end; false at the end of the file.
    fn read_line(&mut self) -> Result<bool> {
        self.line.clear();
        let n = self
            .input
            .read_until(b'\n', &mut self.line)
            .map_err(Error::io(&self.path))?;
        self.number += 1;
        while self.line.last().is_some_and(u8::is_ascii_whitespace) {
            self.line.pop();
        }
        Ok(n > 0)
    }

    fn bad(&self, message: &str) -> Error {
        Error::parse(&self.path, format!("line {}: {message}", self.number))
    }

    fn name(&self, header: &[u8]) -> Result<String> {
        let header = String::from_utf8_lossy(header);
        let name = header.split_whitespace().next();
        name.map(str::to_owned)
            .ok_or_else(|| self.bad("read without a name"))
    }

    fn bases(&self) -> Result<Vec<u8>> {
        if !self
            .line
            .iter()
            .all(|b| b.is_ascii_alphabetic() || b"-*.".contains(b))
        {
            return Err(self.bad("unexpected character in a sequence"));
        }
        Ok(self.line.to_ascii_uppercase())
    }

    fn record(&mut self) -> Result<Option<(String, Vec<u8>)>> {
        if self.fastq {
            loop {
                if !self.read_line()? {
                    return Ok(None);
                }
                if !self.line.is_empty() {
                    break;
                }
            }
            let Some(header) = self.line.strip_prefix(b"@") else {
                return Err(self.bad("expected a line starting with @"));
            };
            let name = self.name(header)?;
            if !self.read_line()? {
                return Err(self.bad("incomplete record"));
            }
            let seq = self.bases()?;
            if !self.read_line()? || !self.line.starts_with(b"+") {
                return Err(self.bad("expected a line starting with +"));
            }
            self.read_line()?;
            if self.line.len() != seq.len() {
                return Err(self.bad("quality and sequence lengths differ"));
            }
            return Ok(Some((name, seq)));
        }
        let header = match self.next.take() {
            Some(header) => header,
            None if self.read_line()? => self.line.clone(),
            None => return Ok(None),
        };
        let name = self.name(&header[1..])?;
        let mut seq = vec![];
        while self.read_line()? {
            if self.line.starts_with(b">") {
                self.next = Some(self.line.clone());
                break;
            }
            seq.extend(self.bases()?);
        }
        Ok(Some((name, seq)))
    }
}

struct Input {
    reads: Records,
    mates: Option<Records>,
}

impl Input {
    fn open(reads: &Path, mates: Option<&PathBuf>) -> Result<Self> {
        Ok(Input {
            reads: Records::open(reads)?,
            mates: mates.map(|m| Records::open(m)).transpose()?,
        })
    }

    fn batch(&mut self) -> Result<Vec<Fragment>> {
        let mut out = vec![];
        while out.len() < BATCH {
            let first = self.reads.record()?;
            let Some(mates) = &mut self.mates else {
                match first {
                    Some((name, seq)) => out.push(Fragment {
                        name,
                        reads: vec![seq],
                    }),
                    None => break,
                }
                continue;
            };
            match (first, mates.record()?) {
                (Some((name, a)), Some((other, b))) => {
                    let plain = |s: &str| {
                        let cut = s.strip_suffix("/1").or(s.strip_suffix("/2"));
                        cut.unwrap_or(s).to_owned()
                    };
                    if plain(&name) != plain(&other) {
                        return Err(mates.bad(&format!("{other} is not the mate of {name}")));
                    }
                    out.push(Fragment {
                        name,
                        reads: vec![a, b],
                    });
                }
                (None, None) => break,
                _ => return Err(mates.bad("the two files have different numbers of reads")),
            }
        }
        Ok(out)
    }
}
