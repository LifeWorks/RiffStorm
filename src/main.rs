use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};
use rayon::prelude::*;
use riffstorm::config::{Config, Format};
use riffstorm::io::Index;
use riffstorm::performance::Performance;
use riffstorm::report::{self, Comparison, Summary};
use riffstorm::significance::Background;
use riffstorm::{legacy, pipeline, plot, Error, Result};

/// Alignment-free homology detection with k-mer storms.
#[derive(Parser)]
#[command(version)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Compare genomes and write hit tables and a summary.
    Run(Box<RunArgs>),
    /// Draw a hit table (three panels) as SVG.
    PlotHits { hits: PathBuf, out: PathBuf },
    /// Draw mean matches per hit (or, in the default mode, the match rate in %) from summary.json as an SVG heatmap.
    PlotHeatmap { summary: PathBuf, out: PathBuf },
}

#[derive(Args)]
struct RunArgs {
    /// Sequence files, optionally gzipped; replaces the list in the configuration file.
    genomes: Vec<PathBuf>,
    /// Reproduce the original Hydroplane, including its bugs.
    #[arg(long)]
    compat: bool,
    /// TOML configuration file.
    #[arg(long, conflicts_with = "legacy_control")]
    config: Option<PathBuf>,
    /// Hydroplane control file.
    #[arg(long)]
    legacy_control: Option<PathBuf>,
    /// Hydroplane mode file [default: `mode` next to the control file].
    #[arg(long, requires = "legacy_control")]
    legacy_mode: Option<PathBuf>,
    /// Use only this genome (file name without extension) as reference.
    #[arg(long = "ref", value_name = "NAME")]
    reference: Option<String>,
    /// Output directory.
    #[arg(short, long)]
    out_dir: Option<PathBuf>,
    #[arg(short)]
    k: Option<usize>,
    #[arg(long)]
    storm_size: Option<usize>,
    #[arg(long)]
    boundary: Option<i64>,
    #[arg(long)]
    extend_to_side: Option<i64>,
    #[arg(long)]
    good_min: Option<usize>,
    /// Random sequence model for E-values.
    #[arg(long, conflicts_with = "compat")]
    background: Option<Background>,
    /// Skip k-mers that occur more often than this in the target, counting both strands.
    #[arg(long, conflicts_with = "compat")]
    max_occurrences: Option<usize>,
    /// Input is FASTQ rather than FASTA.
    #[arg(long)]
    fastq: bool,
    /// Number of threads; 0 uses all available cores. Results do not depend on it.
    #[arg(short, long, default_value_t = 0)]
    threads: usize,
    /// Also draw every hit table and the heatmap.
    #[arg(long)]
    plots: bool,
    /// Also write the k-mer counts of each genome.
    #[arg(long, conflicts_with = "compat")]
    kmer_counts: bool,
    /// Also write the k-mer counts and positions of each genome.
    #[arg(long, conflicts_with = "compat")]
    kmer_positions: bool,
    /// Leave out k-mers with a lower count from these files.
    #[arg(long, default_value_t = 1)]
    kmer_min: usize,
}

fn main() -> ExitCode {
    let result = match Cli::parse().command {
        Command::Run(args) => run(*args),
        Command::PlotHits { hits, out } => {
            report::read_hits_tsv(&hits).and_then(|rows| plot::hits(&rows, &out))
        }
        Command::PlotHeatmap { summary, out } => {
            report::read_summary(&summary).and_then(|s| plot::heatmap(&s, &out))
        }
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run(args: RunArgs) -> Result<()> {
    let mut config = if let Some(control) = &args.legacy_control {
        let mode = args
            .legacy_mode
            .unwrap_or_else(|| control.with_file_name("mode"));
        let loaded = legacy::load(control, &mode)?;
        eprintln!("ignored legacy parameters: {}", loaded.ignored.join(", "));
        loaded.config
    } else if let Some(path) = &args.config {
        Config::load(path)?
    } else {
        Config::default()
    };
    if !args.genomes.is_empty() {
        config.genomes = args.genomes;
    }
    let p = &mut config.params;
    p.k = args.k.unwrap_or(p.k);
    p.storm_size = args.storm_size.unwrap_or(p.storm_size);
    p.boundary = args.boundary.unwrap_or(p.boundary);
    p.extend_to_side = args.extend_to_side.unwrap_or(p.extend_to_side);
    p.good_min = args.good_min.unwrap_or(p.good_min);
    p.background = args.background.unwrap_or(p.background);
    p.max_occurrences = args.max_occurrences.or(p.max_occurrences);
    if args.fastq {
        p.format = Format::Fastq;
    }
    let out = args
        .out_dir
        .or(config.out_dir)
        .ok_or_else(|| Error::Invalid("no output directory; use --out-dir".into()))?;
    std::fs::create_dir_all(&out).map_err(Error::io(&out))?;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build()
        .map_err(|e| Error::Invalid(format!("cannot start threads: {e}")))?;
    let mut performance = Performance {
        threads: pool.current_num_threads(),
        comparisons: 0,
        stages: vec![],
    };
    let params = &config.params;

    let genomes = performance.time("indexing", || {
        pool.install(|| pipeline::load(&config.genomes, params, args.compat))
    })?;
    for g in &genomes {
        for w in &g.warnings {
            eprintln!("warning: {}: {w}", g.name);
        }
        for (wanted, positions, suffix) in [
            (args.kmer_counts, false, "kcounts"),
            (args.kmer_positions, true, "pcounts"),
        ] {
            if let (true, Index::Default(index)) = (wanted, &g.index) {
                let file = out.join(format!("{}.{suffix}.tsv", g.name));
                report::write_kmers(&file, g, index, params.k, args.kmer_min, positions)?;
            }
        }
    }

    let table_path = |c: &Comparison, extension: &str| {
        out.join(format!("{}__{}.{extension}", c.reference, c.target))
    };
    let comparisons = performance.time("matching", || {
        pool.install(|| {
            pipeline::compare(&genomes, args.reference.as_deref(), params, |c| {
                report::write(&table_path(&c.summary, "hits.tsv"), &c.hits_tsv())?;
                match c.blocks_tsv() {
                    Some(blocks) => report::write(&table_path(&c.summary, "blocks.tsv"), &blocks),
                    None => Ok(()),
                }
            })
        })
    })?;
    drop(genomes);
    performance.comparisons = comparisons.len();
    let summary = Summary {
        version: env!("CARGO_PKG_VERSION").into(),
        compat: args.compat,
        params: params.clone(),
        comparisons,
    };
    report::write_json(&out.join("summary.json"), &summary)?;

    if args.plots {
        performance.time("plotting", || {
            pool.install(|| {
                summary.comparisons.par_iter().try_for_each(|c| {
                    let rows = report::read_hits_tsv(&table_path(c, "hits.tsv"))?;
                    plot::hits(&rows, &table_path(c, "hits.svg"))
                })
            })?;
            plot::heatmap(&summary, &out.join("heatmap.svg"))
        })?;
    }
    report::write_json(&out.join("performance.json"), &performance)?;
    eprintln!("{performance}; results in {}", out.display());
    Ok(())
}
