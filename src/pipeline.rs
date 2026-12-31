//! Comparing a set of genomes.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::time::{Duration, Instant};

use crate::config::Params;
use crate::io::{genome_name, read, read_compat, Genome};
use crate::kmer::Interner;
use crate::matching::{find_hits, find_hits_compat, Hit};
use crate::report::Comparison;
use crate::stats::{summarize_clouds, summarize_compat};
use crate::storm::{seed_storms, seed_storms_compat, Storm};
use crate::{Error, Result};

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

/// Reads and indexes each genome once.
pub fn load(paths: &[PathBuf], params: &Params, compat: bool) -> Result<Vec<Genome>> {
    if compat {
        params.validate()?;
    } else {
        params.validate_default()?;
    }
    let paths = unique_genomes(paths)?;
    if paths.is_empty() {
        return Err(Error::Invalid("no genomes to compare".into()));
    }
    let mut interner = Interner::default();
    let mut genomes = vec![];
    for path in &paths {
        let mut genome = if compat {
            read_compat(path, params, &mut interner)?
        } else {
            read(path, params)?
        };
        if genome.contigs.iter().all(|c| c.total == 0) {
            genome.warnings.push("no k-mers found".into());
        }
        genomes.push(genome);
    }
    Ok(genomes)
}

/// The result of comparing two genomes.
pub struct Compared<'a> {
    pub summary: Comparison,
    pub reference: &'a Genome,
    pub target: &'a Genome,
    pub storms: &'a [Storm],
    pub hits: &'a [Hit],
}

/// Compares every genome, or only `reference`, with all genomes including itself.
///
/// `emit` receives every comparison as it finishes. Returns the time spent matching.
pub fn compare(
    genomes: &[Genome],
    reference: Option<&str>,
    params: &Params,
    compat: bool,
    mut emit: impl FnMut(Compared) -> Result<()>,
) -> Result<Duration> {
    if let Some(r) = reference.filter(|r| !genomes.iter().any(|g| g.name == *r)) {
        let names: Vec<&str> = genomes.iter().map(|g| g.name.as_str()).collect();
        return Err(Error::Invalid(format!(
            "reference {r} is not among the genomes: {}",
            names.join(", ")
        )));
    }
    let mut matching = Duration::ZERO;
    for r in genomes {
        if reference.is_some_and(|name| name != r.name) {
            continue;
        }
        let start = Instant::now();
        let (storms, unsearchable) = if compat {
            (seed_storms_compat(r, params), 0)
        } else {
            seed_storms(r, params)
        };
        matching += start.elapsed();
        for target in genomes {
            let start = Instant::now();
            let hits = if compat {
                find_hits_compat(&storms, target, params)
            } else {
                find_hits(&storms, target, params)
            };
            let summary = Comparison {
                reference: r.name.clone(),
                target: target.name.clone(),
                target_length: target.sequence_length,
                storms: storms.len(),
                stats: summarize_compat(&hits),
                cloud_stats: (!compat)
                    .then(|| summarize_clouds(&storms, unsearchable, &hits, params.k)),
            };
            matching += start.elapsed();
            emit(Compared {
                summary,
                reference: r,
                target,
                storms: &storms,
                hits: &hits,
            })?;
        }
    }
    Ok(matching)
}
