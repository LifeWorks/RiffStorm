//! Comparing a set of genomes.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::time::{Duration, Instant};

use crate::config::Params;
use crate::io::{genome_name, read_compat, Genome};
use crate::kmer::Interner;
use crate::matching::{find_hits_compat, Hit};
use crate::report::Comparison;
use crate::stats::summarize_compat;
use crate::storm::{seed_storms_compat, Storm};
use crate::{Error, Result};

#[derive(Debug, Default, Clone, Copy)]
pub struct Timings {
    pub index: Duration,
    pub matching: Duration,
}

/// Removes repeated files, keeping the first, and rejects distinct files with the same name.
pub fn unique_genomes(paths: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut seen = HashSet::new();
    let mut names = HashMap::new();
    let mut out = vec![];
    for path in paths {
        let real = path.canonicalize().map_err(Error::io(path))?;
        if !seen.insert(real) {
            continue;
        }
        if let Some(other) = names.insert(genome_name(path)?, path) {
            return Err(Error::Invalid(format!(
                "{} and {} have the same name, so their results would overwrite each other",
                other.display(),
                path.display()
            )));
        }
        out.push(path.clone());
    }
    Ok(out)
}

/// Compares every genome, or only `reference`, with all genomes including itself.
///
/// Each genome is read and indexed once. `emit` receives every comparison as it finishes.
pub fn run_compat(
    paths: &[PathBuf],
    reference: Option<&str>,
    params: &Params,
    mut warn: impl FnMut(String),
    mut emit: impl FnMut(Comparison, &[Storm], &[Hit]) -> Result<()>,
) -> Result<Timings> {
    params.validate()?;
    let paths = unique_genomes(paths)?;
    if paths.is_empty() {
        return Err(Error::Invalid("no genomes to compare".into()));
    }
    let names = paths
        .iter()
        .map(|p| genome_name(p))
        .collect::<Result<Vec<_>>>()?;
    if let Some(r) = reference.filter(|r| !names.iter().any(|n| n == r)) {
        return Err(Error::Invalid(format!(
            "reference {r} is not among the genomes: {}",
            names.join(", ")
        )));
    }

    let mut timings = Timings::default();
    let start = Instant::now();
    let mut interner = Interner::default();
    let genomes = paths
        .iter()
        .map(|p| read_compat(p, params, &mut interner))
        .collect::<Result<Vec<Genome>>>()?;
    timings.index = start.elapsed();
    for g in &genomes {
        for w in &g.warnings {
            warn(format!("{}: {w}", g.name));
        }
        if g.contigs.iter().all(|c| c.total == 0) {
            warn(format!("{}: no k-mers found", g.name));
        }
    }

    for r in &genomes {
        if reference.is_some_and(|name| name != r.name) {
            continue;
        }
        let start = Instant::now();
        let storms = seed_storms_compat(r, params);
        timings.matching += start.elapsed();
        for target in &genomes {
            let start = Instant::now();
            let hits = find_hits_compat(&storms, target, params);
            let stats = summarize_compat(&hits);
            timings.matching += start.elapsed();
            let comparison = Comparison {
                reference: r.name.clone(),
                target: target.name.clone(),
                target_length: target.sequence_length,
                storms: storms.len(),
                stats,
            };
            emit(comparison, &storms, &hits)?;
        }
    }
    Ok(timings)
}
