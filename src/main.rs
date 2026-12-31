use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand};
use riffstorm::config::{Config, Format};
use riffstorm::report::{self, Summary};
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
    Run(RunArgs),
    /// Draw a hit table (three panels) as SVG.
    PlotHits { hits: PathBuf, out: PathBuf },
    /// Draw mean matches per hit (or, in the default mode, the match rate in %) from summary.json as an SVG heatmap.
    PlotHeatmap { summary: PathBuf, out: PathBuf },
}

#[derive(Args)]
struct RunArgs {
    /// Sequence files; replaces the list in the configuration file.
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
    /// Input is FASTQ rather than FASTA.
    #[arg(long)]
    fastq: bool,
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
        Command::Run(args) => run(args),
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
    if args.fastq {
        p.format = Format::Fastq;
    }
    let out = args
        .out_dir
        .or(config.out_dir)
        .ok_or_else(|| Error::Invalid("no output directory; use --out-dir".into()))?;
    std::fs::create_dir_all(&out).map_err(Error::io(&out))?;

    let compat = args.compat;
    let start = Instant::now();
    let genomes = pipeline::load(&config.genomes, &config.params, compat)?;
    let indexing = start.elapsed();
    for g in &genomes {
        for w in &g.warnings {
            eprintln!("warning: {}: {w}", g.name);
        }
        for (wanted, positions, suffix) in [
            (args.kmer_counts, false, "kcounts"),
            (args.kmer_positions, true, "pcounts"),
        ] {
            if wanted {
                let file = out.join(format!("{}.{suffix}.tsv", g.name));
                report::write_kmers(&file, g, config.params.k, args.kmer_min, positions)?;
            }
        }
    }

    let mut comparisons = vec![];
    let matching = pipeline::compare(
        &genomes,
        args.reference.as_deref(),
        &config.params,
        compat,
        |c| {
            let names = format!("{}__{}", c.reference.name, c.target.name);
            let table = if compat {
                report::hits_tsv_compat(c.storms, c.hits)
            } else {
                report::hits_tsv(c.reference, c.target, c.storms, c.hits)
            };
            report::write(&out.join(names + ".hits.tsv"), &table)?;
            comparisons.push(c.summary);
            Ok(())
        },
    )?;
    let n = comparisons.len();
    report::write_summary(
        &out.join("summary.json"),
        &Summary {
            version: env!("CARGO_PKG_VERSION").into(),
            compat,
            params: config.params,
            comparisons,
        },
    )?;
    eprintln!(
        "{n} comparisons; indexing {:.2?}, matching {:.2?}; results in {}",
        indexing,
        matching,
        out.display()
    );
    Ok(())
}
