//! Output files: one TSV of hits per comparison and a JSON summary per run.

use std::fs;
use std::io::Write;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::config::Params;
use crate::matching::Hit;
use crate::stats::Stats;
use crate::storm::Storm;
use crate::{Error, Result};

pub const HITS_HEADER: &str = "refloc\ttargetloc\tmatchcount";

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
}

/// Formats hits like the original's Stormhits table, without its trailing blank line.
pub fn hits_tsv(storms: &[Storm], hits: &[Hit]) -> String {
    let mut out = format!("{HITS_HEADER}\n");
    for h in hits {
        out += &format!(
            "{}\t{}\t{}\n",
            storms[h.storm].ref_pos, h.location, h.matches
        );
    }
    out
}

/// Reads `(refloc, targetloc, matchcount)` rows.
pub fn read_hits_tsv(path: &Path) -> Result<Vec<[i64; 3]>> {
    let text = fs::read_to_string(path).map_err(Error::io(path))?;
    let mut lines = text.lines();
    if lines.next() != Some(HITS_HEADER) {
        return Err(Error::parse(path, "not a hits table"));
    }
    lines
        .enumerate()
        .map(|(i, line)| {
            let row: Vec<i64> = line.split('\t').filter_map(|f| f.parse().ok()).collect();
            row.try_into()
                .map_err(|_| Error::parse(path, format!("line {}: expected 3 integers", i + 2)))
        })
        .collect()
}

pub fn read_summary(path: &Path) -> Result<Summary> {
    let text = fs::read_to_string(path).map_err(Error::io(path))?;
    serde_json::from_str(&text).map_err(|e| Error::parse(path, e))
}

pub fn write_summary(path: &Path, summary: &Summary) -> Result<()> {
    let text = serde_json::to_string_pretty(summary).map_err(|e| Error::parse(path, e))?;
    write(path, &(text + "\n"))
}

pub fn write(path: &Path, text: &str) -> Result<()> {
    let mut f = fs::File::create(path).map_err(Error::io(path))?;
    f.write_all(text.as_bytes()).map_err(Error::io(path))
}
