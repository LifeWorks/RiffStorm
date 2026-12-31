//! Output files: one TSV of hits per comparison and a JSON summary per run.

use std::io::{BufWriter, Write};
use std::path::Path;
use std::{fs, io};

use serde::{Deserialize, Serialize};

use crate::chain::Block;
use crate::config::Params;
use crate::io::{Genome, GenomeIndex};
use crate::kmer::decode;
use crate::matching::Hit;
use crate::significance::Significance;
use crate::stats::{CloudStats, Stats};
use crate::storm::Storm;
use crate::{Error, Result};

pub const COMPAT_HITS_HEADER: &str = "refloc\ttargetloc\tmatchcount";
pub const HITS_HEADER: &str =
    "ref_contig\tref_pos\ttarget_contig\ttarget_pos\tstrand\tclouds\tstorm_clouds\tmatchcount\texpected_clouds\tevalue";

pub const BLOCKS_HEADER: &str =
    "ref_contig\tref_start\tref_end\ttarget_contig\ttarget_start\ttarget_end\tstrand\tmatches\tvariants\tclouds\tmatch_rate\tkappa_ud\tkappa_cud\tevalue";

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Summary {
    pub version: String,
    pub compat: bool,
    pub params: Params,
    pub comparisons: Vec<Comparison>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Comparison {
    pub reference: String,
    pub target: String,
    pub target_length: usize,
    pub storms: usize,
    #[serde(flatten)]
    pub stats: Stats,
    /// Only in the default mode.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cloud_stats: Option<CloudStats>,
}

/// Formats hits like the original's Stormhits table, without its trailing blank line.
pub fn hits_tsv_compat(storms: &[Storm], hits: &[Hit]) -> String {
    let mut out = format!("{COMPAT_HITS_HEADER}\n");
    for h in hits {
        out += &format!(
            "{}\t{}\t{}\n",
            storms[h.storm].ref_pos, h.location, h.matches
        );
    }
    out
}

/// One row per hit. `storm_clouds` is the number of clouds that could match, `expected_clouds` the
/// number that would by chance.
pub fn hits_tsv(
    reference: &Genome,
    target: &Genome,
    storms: &[Storm],
    hits: &[Hit],
    significance: &Significance,
) -> String {
    let mut out = format!("{HITS_HEADER}\n");
    for h in hits {
        let storm = &storms[h.storm];
        out += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3e}\n",
            reference.contigs[storm.contig].name,
            storm.ref_pos,
            target.contigs[h.contig].name,
            h.location,
            h.strand,
            h.clouds,
            storm.usable_clouds(),
            h.matches,
            significance.expected_clouds(storm, h),
            significance.evalue(h)
        );
    }
    out
}

/// One row per block. Positions are half-open and count from 0.
pub fn blocks_tsv(reference: &Genome, target: &Genome, blocks: &[Block], k: usize) -> String {
    let mut out = format!("{BLOCKS_HEADER}\n");
    for b in blocks {
        let d = b.divergence(k);
        let kappa = |x: Option<f64>| x.map_or("NA".into(), |x| format!("{x:.4}"));
        out += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.3e}\n",
            reference.contigs[b.ref_contig].name,
            b.ref_start,
            b.ref_end,
            target.contigs[b.contig].name,
            b.start,
            b.end,
            b.strand,
            b.matches,
            b.variants,
            b.clouds,
            d.match_rate,
            kappa(d.kappa_ud),
            kappa(d.kappa_cud),
            b.evalue
        );
    }
    out
}

/// A row of a hits table, for plotting.
#[derive(Debug, Clone, PartialEq)]
pub struct HitRow {
    pub ref_contig: String,
    pub ref_pos: i64,
    pub target_contig: String,
    pub target_pos: i64,
    pub minus: bool,
    /// Distinct clouds, or the match count in a compat table.
    pub score: i64,
}

/// Reads either kind of hits table. Contig names are empty in compat tables.
pub fn read_hits_tsv(path: &Path) -> Result<Vec<HitRow>> {
    let text = fs::read_to_string(path).map_err(Error::io(path))?;
    let mut lines = text.lines();
    let compat = match lines.next() {
        Some(COMPAT_HITS_HEADER) => true,
        Some(HITS_HEADER) => false,
        _ => return Err(Error::parse(path, "not a hits table")),
    };
    let parse = |line: &str| {
        let f: Vec<&str> = line.split('\t').collect();
        let number = |i: usize| f[i].parse().ok();
        match (compat, f.len()) {
            (true, 3) => Some(HitRow {
                ref_contig: String::new(),
                ref_pos: number(0)?,
                target_contig: String::new(),
                target_pos: number(1)?,
                minus: false,
                score: number(2)?,
            }),
            (false, 10) => Some(HitRow {
                ref_contig: f[0].into(),
                ref_pos: number(1)?,
                target_contig: f[2].into(),
                target_pos: number(3)?,
                minus: f[4] == "-",
                score: number(5)?,
            }),
            _ => None,
        }
    };
    lines
        .enumerate()
        .map(|(i, line)| {
            parse(line).ok_or_else(|| Error::parse(path, format!("line {}: bad row", i + 2)))
        })
        .collect()
}

/// Writes every k-mer on the given strand that occurs at least `min` times.
///
/// With `positions`, adds a column of comma-separated `contig:offset`.
pub fn write_kmers(
    path: &Path,
    genome: &Genome,
    index: &GenomeIndex,
    k: usize,
    min: usize,
    positions: bool,
) -> Result<()> {
    let write = || -> io::Result<()> {
        let mut out = BufWriter::new(fs::File::create(path)?);
        let header = if positions { "\tpositions" } else { "" };
        writeln!(out, "kmer\tcount{header}")?;
        for (kmer, places) in index.positions.iter() {
            if places.len() < min {
                continue;
            }
            write!(out, "{}\t{}", decode(kmer, k), places.len())?;
            if positions {
                for (i, &p) in places.iter().enumerate() {
                    let contig = index.contig(p);
                    let (name, at) = (&genome.contigs[contig].name, p - index.starts[contig]);
                    write!(out, "{}{name}:{at}", if i == 0 { '\t' } else { ',' })?;
                }
            }
            writeln!(out)?;
        }
        out.flush()
    };
    write().map_err(Error::io(path))
}

pub fn read_summary(path: &Path) -> Result<Summary> {
    let text = fs::read_to_string(path).map_err(Error::io(path))?;
    serde_json::from_str(&text).map_err(|e| Error::parse(path, e))
}

pub fn write_json(path: &Path, value: &impl Serialize) -> Result<()> {
    let text = serde_json::to_string_pretty(value).map_err(|e| Error::parse(path, e))?;
    write(path, &(text + "\n"))
}

pub fn write(path: &Path, text: &str) -> Result<()> {
    let mut f = fs::File::create(path).map_err(Error::io(path))?;
    f.write_all(text.as_bytes()).map_err(Error::io(path))
}
