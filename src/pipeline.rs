//! Comparing a set of genomes.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

use rayon::prelude::*;

use crate::config::Params;
use crate::io::{genome_name, read, read_compat, Genome, Index};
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
    let mut genomes: Vec<Genome> = if compat {
        // K-mers with ambiguous bases get ids shared by all genomes.
        let mut interner = Interner::default();
        paths
            .iter()
            .map(|p| read_compat(p, params, &mut interner))
            .collect::<Result<_>>()?
    } else {
        paths
            .par_iter()
            .map(|p| read(p, params))
            .collect::<Result<_>>()?
    };
    for genome in &mut genomes {
        if genome.contigs.iter().all(|c| c.total == 0) {
            genome.warnings.push("no k-mers found".into());
        }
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
/// Runs in the current rayon thread pool. `emit` receives every comparison as it finishes, in
/// no particular order; the summaries are returned in the order of the genomes.
pub fn compare(
    genomes: &[Genome],
    reference: Option<&str>,
    params: &Params,
    emit: impl Fn(&Compared) -> Result<()> + Sync,
) -> Result<Vec<Comparison>> {
    if let Some(r) = reference.filter(|r| !genomes.iter().any(|g| g.name == *r)) {
        let names: Vec<&str> = genomes.iter().map(|g| g.name.as_str()).collect();
        return Err(Error::Invalid(format!(
            "reference {r} is not among the genomes: {}",
            names.join(", ")
        )));
    }
    let rows: Vec<Vec<Comparison>> = genomes
        .par_iter()
        .filter(|g| reference.is_none_or(|name| name == g.name))
        .map(|r| {
            let (storms, unsearchable) = match r.index {
                Index::Compat(_) => (seed_storms_compat(r, params), 0),
                Index::Default(_) => seed_storms(r, params),
            };
            genomes
                .par_iter()
                .map(|target| {
                    let (hits, cloud_stats) = match &target.index {
                        Index::Compat(index) => (find_hits_compat(&storms, index, params), None),
                        Index::Default(index) => {
                            let hits = find_hits(&storms, index, params);
                            let stats = summarize_clouds(&storms, unsearchable, &hits, params.k);
                            (hits, Some(stats))
                        }
                    };
                    let compared = Compared {
                        summary: Comparison {
                            reference: r.name.clone(),
                            target: target.name.clone(),
                            target_length: target.sequence_length,
                            storms: storms.len(),
                            stats: summarize_compat(&hits),
                            cloud_stats,
                        },
                        reference: r,
                        target,
                        storms: &storms,
                        hits: &hits,
                    };
                    emit(&compared)?;
                    Ok(compared.summary)
                })
                .collect()
        })
        .collect::<Result<_>>()?;
    Ok(rows.into_iter().flatten().collect())
}
