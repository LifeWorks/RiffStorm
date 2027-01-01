use std::io::Write;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};
use rayon::prelude::*;
use riffstorm::config::{Config, Format, Params};
use riffstorm::expand::{self, Clouds};
use riffstorm::io::Index;
use riffstorm::performance::Performance;
use riffstorm::reads;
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
    /// Collect variants of a reference's k-mers from related genomes, for `run --clouds`.
    Expand(ExpandArgs),
    /// Estimate which fraction of the reads of a sample comes from genomes like the references.
    Reads(ReadsArgs),
    /// Draw a hit table (three panels) as SVG.
    PlotHits {
        /// A table made by `run`, ending in .hits.tsv.
        hits: PathBuf,
        /// The SVG file to write.
        out: PathBuf,
    },
    /// Draw mean matches per hit (or, in the default mode, the match rate in %) from summary.json as an SVG heatmap.
    PlotHeatmap {
        /// The summary.json made by `run`.
        summary: PathBuf,
        /// The SVG file to write.
        out: PathBuf,
    },
}

#[derive(Args)]
struct ParamArgs {
    /// Length of k-mers, at most 31 [default: 12].
    #[arg(short)]
    k: Option<usize>,
    /// Number of adjacent k-mers (clouds) of the reference in a storm [default: 100].
    #[arg(long)]
    storm_size: Option<usize>,
    /// A match joins a hit if it is closer than this to it, in bases [default: 6000].
    #[arg(long)]
    boundary: Option<i64>,
    /// How many clouds to either side of the middle of a storm may start a hit [default: 10].
    #[arg(long)]
    extend_to_side: Option<i64>,
    /// Fewest matches in a hit [default: 5].
    #[arg(long)]
    good_min: Option<usize>,
    /// Random sequence model for E-values.
    #[arg(long)]
    background: Option<Background>,
    /// Skip k-mers that occur more often than this in the target, counting both strands.
    #[arg(long)]
    max_occurrences: Option<usize>,
    /// Input is FASTQ rather than FASTA.
    #[arg(long)]
    fastq: bool,
}

impl ParamArgs {
    fn apply(&self, p: &mut Params) {
        p.k = self.k.unwrap_or(p.k);
        p.storm_size = self.storm_size.unwrap_or(p.storm_size);
        p.boundary = self.boundary.unwrap_or(p.boundary);
        p.extend_to_side = self.extend_to_side.unwrap_or(p.extend_to_side);
        p.good_min = self.good_min.unwrap_or(p.good_min);
        p.background = self.background.unwrap_or(p.background);
        p.max_occurrences = self.max_occurrences.or(p.max_occurrences);
        if self.fastq {
            p.format = Format::Fastq;
        }
    }
}

#[derive(Args)]
struct ExpandArgs {
    /// Sequence files, optionally gzipped, including the reference.
    #[arg(required = true)]
    genomes: Vec<PathBuf>,
    /// The genome whose clouds are expanded (file name without extension).
    #[arg(long = "ref", value_name = "NAME")]
    reference: String,
    /// Output directory.
    #[arg(short, long)]
    out_dir: PathBuf,
    /// Number of rounds of searching and adding variants.
    #[arg(long, default_value_t = 2)]
    rounds: usize,
    /// Most variants of one cloud.
    #[arg(long, default_value_t = 20)]
    max_variants: usize,
    /// Fewest genomes in which a variant must be seen.
    #[arg(long, default_value_t = 1)]
    min_genomes: usize,
    #[command(flatten)]
    params: ParamArgs,
    /// Number of threads; 0 uses all available cores. Results do not depend on it.
    #[arg(short, long, default_value_t = 0)]
    threads: usize,
}

#[derive(Args)]
struct ReadsArgs {
    /// Reference genomes in FASTA, optionally gzipped.
    #[arg(required = true)]
    references: Vec<PathBuf>,
    /// Reads in FASTA or FASTQ, optionally gzipped.
    #[arg(long)]
    reads: PathBuf,
    /// The second reads of the pairs, in the same order.
    #[arg(long)]
    mates: Option<PathBuf>,
    /// Output directory.
    #[arg(short, long)]
    out_dir: PathBuf,
    /// Length of k-mers, at most 31.
    #[arg(short, default_value_t = 12)]
    k: usize,
    /// Fewest matching k-mers of a hit [default: 2, or 3 for pairs].
    #[arg(long)]
    min_matches: Option<usize>,
    /// Longest distance between the starts of two mates.
    #[arg(long, default_value_t = 1000)]
    max_insert: usize,
    /// Skip k-mers that occur in more clouds of the references than this.
    #[arg(long)]
    max_occurrences: Option<usize>,
    /// Also write the hits of every read.
    #[arg(long)]
    hits: bool,
    /// Number of threads; 0 uses all available cores. Results do not depend on it.
    #[arg(short, long, default_value_t = 0)]
    threads: usize,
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
    #[command(flatten)]
    params: ParamArgs,
    /// Clouds with variants, made by `expand` for the reference.
    #[arg(long, requires = "reference", conflicts_with = "compat")]
    clouds: Option<PathBuf>,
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
        Command::Expand(args) => expand(&args),
        Command::Reads(args) => compare_reads(&args),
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
    if args.compat && (args.params.background.is_some() || args.params.max_occurrences.is_some()) {
        return Err(Error::Invalid(
            "--background and --max-occurrences are not available with --compat".into(),
        ));
    }
    args.params.apply(&mut config.params);
    let out = args
        .out_dir
        .or(config.out_dir)
        .ok_or_else(|| Error::Invalid("no output directory; use --out-dir".into()))?;
    std::fs::create_dir_all(&out).map_err(Error::io(&out))?;

    let pool = threads(args.threads)?;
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

    let clouds = match (&args.clouds, &args.reference) {
        (Some(path), Some(name)) => {
            let reference = pipeline::find(&genomes, name)?;
            Some(Clouds::read(path, reference, params.k)?)
        }
        _ => None,
    };
    let table_path = |c: &Comparison, extension: &str| {
        out.join(format!("{}__{}.{extension}", c.reference, c.target))
    };
    let comparisons = performance.time("matching", || {
        pool.install(|| {
            pipeline::compare(
                &genomes,
                args.reference.as_deref(),
                clouds.as_ref(),
                params,
                |c| {
                    report::write(&table_path(&c.summary, "hits.tsv"), &c.hits_tsv())?;
                    match c.blocks_tsv() {
                        Some(blocks) => {
                            report::write(&table_path(&c.summary, "blocks.tsv"), &blocks)
                        }
                        None => Ok(()),
                    }
                },
            )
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

fn threads(n: usize) -> Result<rayon::ThreadPool> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build()
        .map_err(|e| Error::Invalid(format!("cannot start threads: {e}")))
}

fn expand(args: &ExpandArgs) -> Result<()> {
    let mut params = Params::default();
    args.params.apply(&mut params);
    let limits = expand::Limits {
        rounds: args.rounds,
        variants: args.max_variants,
        genomes: args.min_genomes,
    };
    let out = &args.out_dir;
    std::fs::create_dir_all(out).map_err(Error::io(out))?;
    threads(args.threads)?.install(|| {
        let genomes = pipeline::load(&args.genomes, &params, false)?;
        for g in &genomes {
            for w in &g.warnings {
                eprintln!("warning: {}: {w}", g.name);
            }
        }
        let reference = pipeline::find(&genomes, &args.reference)?;
        let (clouds, rounds) = expand::expand(&genomes, reference, &limits, &params)?;
        for r in &rounds {
            eprintln!(
                "round {}: {} new variants in genomes, {} in reversed genomes; {} added",
                r.round, r.seen, r.seen_reversed, r.added
            );
        }
        let path = out.join(format!("{}.clouds.tsv", reference.name));
        report::write(&path, &clouds.to_tsv(reference, params.k))?;
        report::write_json(
            &out.join(format!("{}.expand.json", reference.name)),
            &rounds,
        )
    })
}

fn compare_reads(args: &ReadsArgs) -> Result<()> {
    let params = Params {
        k: args.k,
        ..Default::default()
    };
    let options = reads::Options {
        k: args.k,
        min_matches: args.min_matches,
        max_insert: args.max_insert,
        max_occurrences: args.max_occurrences,
    };
    let out = &args.out_dir;
    std::fs::create_dir_all(out).map_err(Error::io(out))?;
    let sample = threads(args.threads)?.install(|| {
        let mut references = vec![];
        for g in pipeline::load(&args.references, &params, false)? {
            for w in &g.warnings {
                eprintln!("warning: {}: {w}", g.name);
            }
            references.push(reads::Reference {
                name: g.name,
                contigs: g.contigs,
            });
        }
        let mates = args.mates.as_ref();
        if !args.hits {
            return reads::compare(&references, &args.reads, mates, &options, None);
        }
        let path = out.join("read_hits.tsv");
        let file = std::fs::File::create(&path).map_err(Error::io(&path))?;
        let mut file = std::io::BufWriter::new(file);
        let table = Some((path.as_path(), &mut file as &mut (dyn Write + Send)));
        let sample = reads::compare(&references, &args.reads, mates, &options, table)?;
        file.flush().map_err(Error::io(&path))?;
        Ok(sample)
    })?;
    report::write_json(&out.join("reads.json"), &sample)?;
    for s in &sample.sources {
        match (&s.fraction, &s.kappa_ud) {
            (Some(f), Some(kappa)) if s.reliable => eprintln!(
                "{}: {:.3}% ({:.3} to {:.3}) of the reads; kappa {:.3}",
                s.reference,
                100.0 * f.value,
                100.0 * f.low,
                100.0 * f.high,
                kappa.value,
            ),
            (Some(_), _) if !s.similar.is_empty() => eprintln!(
                "{}: too similar to {} to tell whose the reads are; only the sum of their fractions is known",
                s.reference,
                s.similar.join(", ")
            ),
            (Some(_), _) => eprintln!(
                "{}: {:.3}% of the reads found; too few or too diverged for a reliable estimate",
                s.reference,
                100.0 * s.detected
            ),
            _ if s.at_most.is_some() => eprintln!(
                "{}: {:.3}% of the reads found; too diverged to estimate how many were missed",
                s.reference,
                100.0 * s.detected
            ),
            _ => eprintln!("{}: no hits beyond those expected by chance", s.reference),
        }
    }
    Ok(())
}
