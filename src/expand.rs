//! Adding observed variants of the seeds to the clouds of a reference.
//!
//! In each round, all genomes are compared using the same clouds. Where a cloud does not match inside a
//! reliable block, but seeds on both sides do, the k-mer of the target at the expected position is a
//! variant. All variants are added together after the round, so the result does not depend on the order
//! of the genomes. The distance is always counted from the seed, so clouds cannot drift.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::path::Path;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::chain::{find_blocks, Block};
use crate::config::Params;
use crate::extend::Pair;
use crate::io::{reversed, Genome, GenomeIndex, Index};
use crate::kmer::{decode, encode_kmer, reverse_complement};
use crate::matching::find_hits;
use crate::significance::Significance;
use crate::storm::{seed_storms, Storm};
use crate::{Error, Result};

/// Only blocks at least this significant are used.
const MAX_EVALUE: f64 = 1e-6;
/// A seed must match within this many bases on each side.
const FLANK: usize = 500;
/// Largest number of differences from the seed.
const MAX_DISTANCE: u32 = 2;
/// Stop if the reversed genomes give more than this fraction of the variants of the real ones.
const MAX_FALSE: f64 = 0.01;

const HEADER: &str = "ref_contig\tref_pos\tseed\tvariant\tgenomes\tround";

/// Contig and index of a cloud in the reference.
type Place = (usize, usize);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Variant {
    pub kmer: u64,
    /// Number of genomes in which it was seen in the round that added it.
    pub genomes: usize,
    pub round: usize,
}

/// The variants of each cloud, in order of addition.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Clouds(pub BTreeMap<Place, Vec<Variant>>);

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Round {
    pub round: usize,
    /// Different variants seen and not known before.
    pub seen: usize,
    /// The same for the reversed genomes, where all are false.
    pub seen_reversed: usize,
    pub added: usize,
    /// Fraction of the reference's clouds in blocks, averaged over genomes.
    pub covered: f64,
}

pub struct Limits {
    pub rounds: usize,
    /// Most variants of one cloud.
    pub variants: usize,
    /// Fewest genomes in which a variant must be seen.
    pub genomes: usize,
}

fn default_index(genome: &Genome) -> &GenomeIndex {
    match &genome.index {
        Index::Default(index) => index,
        Index::Compat(_) => unreachable!("clouds are only expanded in the default mode"),
    }
}

/// Collects variants from all genomes but the reference.
pub fn expand(
    genomes: &[Genome],
    reference: &Genome,
    limits: &Limits,
    params: &Params,
) -> Result<(Clouds, Vec<Round>)> {
    let targets: Vec<&Genome> = genomes
        .iter()
        .filter(|g| g.name != reference.name)
        .collect();
    if targets.is_empty() {
        return Err(Error::Invalid(
            "expanding clouds needs genomes other than the reference".into(),
        ));
    }
    let decoys: Vec<Genome> = targets.par_iter().map(|g| reversed(g, params)).collect();
    let (seeds, _) = seed_storms(reference, params);
    let index = default_index(reference);
    let count = |kmer: u64| {
        let reverse = reverse_complement(kmer, params.k);
        index.positions.get(kmer).len() + index.positions.get(reverse).len()
    };
    // Variants may not be more common in the reference than nearly all seeds.
    let mut counts: Vec<usize> = seeds
        .iter()
        .flat_map(|s| s.clouds.iter().flatten().map(|&c| count(c)))
        .collect();
    counts.sort_unstable();
    let most = counts.get(counts.len() * 99 / 100).copied().unwrap_or(0);

    let mut clouds = Clouds::default();
    let mut rounds = vec![];
    for round in 1..=limits.rounds {
        let mut storms = seeds.clone();
        clouds.apply(&mut storms, params.k);
        let seen_in = |targets: &[&Genome]| {
            let found: Vec<(BTreeSet<(Place, u64)>, f64)> = targets
                .par_iter()
                .map(|t| harvest(reference, t, &storms, params))
                .collect();
            let covered = found.iter().map(|f| f.1).sum::<f64>() / found.len() as f64;
            let mut seen: BTreeMap<Place, HashMap<u64, usize>> = BTreeMap::new();
            for (place, kmer) in found.into_iter().flat_map(|f| f.0) {
                let known = clouds.0.get(&place);
                if known.is_none_or(|v| v.iter().all(|v| v.kmer != kmer)) && count(kmer) <= most {
                    *seen.entry(place).or_default().entry(kmer).or_insert(0) += 1;
                }
            }
            (seen, covered)
        };
        let (seen, covered) = seen_in(&targets);
        let (false_seen, _) = seen_in(&decoys.iter().collect::<Vec<_>>());
        let total = |s: &BTreeMap<Place, HashMap<u64, usize>>| s.values().map(HashMap::len).sum();
        let mut result = Round {
            round,
            seen: total(&seen),
            seen_reversed: total(&false_seen),
            added: 0,
            covered,
        };
        if result.seen_reversed as f64 > MAX_FALSE * result.seen as f64 {
            rounds.push(result);
            break;
        }
        for (place, kmers) in seen {
            let mut kmers: Vec<(u64, usize)> = kmers
                .into_iter()
                .filter(|k| k.1 >= limits.genomes)
                .collect();
            kmers.sort_unstable_by_key(|&(kmer, n)| (std::cmp::Reverse(n), kmer));
            let cloud = clouds.0.entry(place).or_default();
            kmers.truncate(limits.variants.saturating_sub(cloud.len()));
            result.added += kmers.len();
            cloud.extend(kmers.into_iter().map(|(kmer, genomes)| Variant {
                kmer,
                genomes,
                round,
            }));
        }
        clouds.0.retain(|_, v| !v.is_empty());
        let done = result.added == 0;
        rounds.push(result);
        if done {
            break;
        }
    }
    Ok((clouds, rounds))
}

/// Variants seen in one genome, and the fraction of clouds in blocks.
fn harvest(
    reference: &Genome,
    target: &Genome,
    storms: &[Storm],
    params: &Params,
) -> (BTreeSet<(Place, u64)>, f64) {
    let index = default_index(target);
    let hits = find_hits(storms, index, params);
    let significance = Significance::new(storms, index, params);
    let found = find_blocks(
        [reference, target],
        storms,
        &hits,
        index,
        &significance,
        params,
    );
    let mut out = BTreeSet::new();
    for block in found.blocks.iter().filter(|b| b.evalue <= MAX_EVALUE) {
        from_block(reference, target, block, params.k, &mut out);
    }
    let usable: usize = storms.iter().map(Storm::usable_clouds).sum();
    (out, found.covered as f64 / usable.max(1) as f64)
}

fn from_block(
    reference: &Genome,
    target: &Genome,
    block: &Block,
    k: usize,
    out: &mut BTreeSet<(Place, u64)>,
) {
    let contig = &reference.contigs[block.ref_contig];
    let pair = Pair {
        reference: contig,
        target: &target.contigs[block.contig],
        strand: block.strand,
        k,
    };
    for w in block.seeds.windows(2) {
        let ((before, at), (after, next)) = (w[0], w[1]);
        // An indel between the seeds would make the position uncertain.
        if next - at != ((after - before) * k) as i64 {
            continue;
        }
        for (cloud, seed) in contig.seeds.iter().enumerate().take(after).skip(before + 1) {
            if (cloud - before) * k > FLANK || (after - cloud) * k > FLANK {
                continue;
            }
            let Some(seed) = *seed else {
                continue;
            };
            let from = at + ((cloud - before) * k) as i64;
            let bases: Vec<u8> = (from..from + k as i64).map(|y| pair.base(y)).collect();
            if let Some(kmer) = encode_kmer(&bases) {
                if (1..=MAX_DISTANCE).contains(&distance(seed, kmer)) {
                    out.insert(((block.ref_contig, cloud), kmer));
                }
            }
        }
    }
}

/// Number of different bases.
fn distance(a: u64, b: u64) -> u32 {
    let different = a ^ b;
    ((different | different >> 1) & 0x5555_5555_5555_5555).count_ones()
}

impl Clouds {
    /// Gives storms the variants of their clouds.
    ///
    /// A k-mer in several clouds of a storm would make a single match count for all of them, so it is
    /// left out, unless it is a seed.
    pub fn apply(&self, storms: &mut [Storm], k: usize) {
        for storm in storms {
            let first = storm.ref_pos / k - storm.seed_cloud;
            let places = (storm.contig, first)..(storm.contig, first + storm.clouds.len());
            let mut variants = vec![vec![]; storm.clouds.len()];
            let mut uses: HashMap<u64, usize> = HashMap::new();
            for &seed in storm.clouds.iter().flatten() {
                *uses.entry(seed).or_insert(0) += 1;
            }
            for (place, cloud) in self.0.range(places) {
                let i = place.1 - first;
                // Clouds with the same seed have the same variants.
                if storm.clouds[i].is_some_and(|seed| uses[&seed] == 1) {
                    variants[i] = cloud.iter().map(|v| v.kmer).collect();
                }
            }
            for &kmer in variants.iter().flatten() {
                *uses.entry(kmer).or_insert(0) += 1;
            }
            for v in &mut variants {
                v.retain(|kmer| uses[kmer] == 1);
            }
            storm.variants = variants;
        }
    }

    pub fn len(&self) -> usize {
        self.0.values().map(Vec::len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn to_tsv(&self, reference: &Genome, k: usize) -> String {
        let mut out = format!("{HEADER}\n");
        for (&(contig, cloud), variants) in &self.0 {
            let contig = &reference.contigs[contig];
            let seed = contig.seeds[cloud].map_or(String::new(), |s| decode(s, k));
            for v in variants {
                let variant = decode(v.kmer, k);
                // Writing to a string cannot fail.
                let _ = writeln!(
                    out,
                    "{}\t{}\t{seed}\t{variant}\t{}\t{}",
                    contig.name,
                    cloud * k,
                    v.genomes,
                    v.round
                );
            }
        }
        out
    }

    /// Reads a table made for this reference and k. Anything that does not fit is an error.
    pub fn read(path: &Path, reference: &Genome, k: usize) -> Result<Clouds> {
        let text = std::fs::read_to_string(path).map_err(Error::io(path))?;
        let mut lines = text.lines();
        if lines.next() != Some(HEADER) {
            return Err(Error::parse(path, "not a table of clouds"));
        }
        let contigs: HashMap<&str, usize> = reference
            .contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.as_str(), i))
            .collect();
        let mut clouds = Clouds::default();
        let mut known = HashSet::new();
        for (i, line) in lines.enumerate() {
            let bad = |why: &str| Error::parse(path, format!("line {}: {why}", i + 2));
            let f: Vec<&str> = line.split('\t').collect();
            let [contig, pos, seed, variant, genomes, round] = f[..] else {
                return Err(bad("expected 6 columns"));
            };
            let kmer = |s: &str| encode_kmer(s.as_bytes()).filter(|_| s.len() == k);
            let pos: usize = pos.parse().map_err(|_| bad("bad position"))?;
            let seed = kmer(seed).ok_or_else(|| bad("the seed does not fit k"))?;
            let contig = *contigs
                .get(contig)
                .ok_or_else(|| bad(&format!("{} has no contig named {contig}", reference.name)))?;
            let place = (contig, pos / k);
            let here = reference.contigs[contig].seeds.get(place.1);
            if !pos.is_multiple_of(k) || here != Some(&Some(seed)) {
                return Err(bad(&format!("{} has another seed there", reference.name)));
            }
            let variant = Variant {
                kmer: kmer(variant).ok_or_else(|| bad("the variant does not fit k"))?,
                genomes: genomes.parse().map_err(|_| bad("bad number of genomes"))?,
                round: round.parse().map_err(|_| bad("bad round"))?,
            };
            if variant.kmer == seed || !known.insert((place, variant.kmer)) {
                return Err(bad("repeated k-mer"));
            }
            clouds.0.entry(place).or_default().push(variant);
        }
        Ok(clouds)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distance_counts_bases() {
        let code = |s: &str| encode_kmer(s.as_bytes()).unwrap();
        assert_eq!(distance(code("ACGT"), code("ACGT")), 0);
        assert_eq!(distance(code("ACGT"), code("TCGA")), 2);
        assert_eq!(distance(code("AAAA"), code("CGTA")), 3);
    }

    #[test]
    fn shared_kmers_are_not_variants() {
        let mut storms = [Storm {
            contig: 0,
            clouds: [1, 2, 3, 3].map(Some).to_vec(),
            variants: vec![],
            seed_cloud: 2,
            ref_pos: 8,
        }];
        let cloud = |i: usize, kmers: &[u64]| {
            let variant = |&kmer: &u64| Variant {
                kmer,
                genomes: 1,
                round: 1,
            };
            ((0, i), kmers.iter().map(variant).collect::<Vec<_>>())
        };
        // 2 is a seed, 7 is in two clouds, and clouds 2 and 3 have the same seed.
        let clouds = [
            cloud(0, &[2, 7, 8]),
            cloud(1, &[7, 9]),
            cloud(2, &[10]),
            cloud(4, &[11]),
        ];
        Clouds(clouds.into()).apply(&mut storms, 4);
        assert_eq!(storms[0].variants, [vec![8], vec![9], vec![], vec![]]);
    }
}
