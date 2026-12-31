//! Compares compat mode with the output of the original Go program (see tests/golden).

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Command;

use riffstorm::config::Params;
use riffstorm::{pipeline, report};
use serde_json::Value;

const GENOMES: &str = "references/109PromarinusGenomes18Nov2023";

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

fn fna_files(dir: &Path) -> Vec<PathBuf> {
    let mut out = vec![];
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            out.extend(fna_files(&path));
        } else if path.extension().is_some_and(|e| e == "fna") {
            out.push(path);
        }
    }
    out.sort();
    out
}

/// Contig order is random in the original, so multi-contig tables are compared sorted.
fn lines(text: &str, sort: bool) -> Vec<&str> {
    let mut v: Vec<&str> = text.lines().collect();
    if sort {
        v.sort();
    }
    v
}

fn check(case: &str, inputs: PathBuf, params: Params) {
    let golden = root().join("tests/golden/data").join(case);
    let stats: HashMap<String, Value> =
        serde_json::from_str(&std::fs::read_to_string(golden.join("stats.json")).unwrap()).unwrap();
    let genomes = fna_files(&inputs);
    assert_eq!(genomes.len(), 2, "{case}");
    let mut compared = 0;
    pipeline::run_compat(
        &genomes,
        None,
        &params,
        |_| {},
        |c, storms, hits| {
            let label = format!("{case}: {} vs {}", c.reference, c.target);
            let file = golden.join(format!("{}__{}.tsv", c.reference, c.target));
            let expected = std::fs::read_to_string(file).unwrap();
            let sort = case == "multicontig";
            assert!(
                lines(&report::hits_tsv(storms, hits), sort) == lines(&expected, sort),
                "{label}: hits differ"
            );
            match &stats[&c.reference] {
                // The original lost its summary because some variance was NaN.
                Value::Null => assert_eq!(c.stats.variance_matches.is_none(), c.stats.hits == 1),
                by_target => {
                    let want = &by_target[&c.target];
                    let float = |name: &str| want[name].as_f64().unwrap();
                    assert_eq!(c.storms as f64, float("StormCount"), "{label}");
                    assert_eq!(c.target_length as f64, float("SequenceLength"), "{label}");
                    assert_eq!(c.stats.hits as f64, float("NumberOfMatchPoints"), "{label}");
                    assert_eq!(
                        c.stats.max_matches as f64,
                        float("MaxMatchScore"),
                        "{label}"
                    );
                    // Exact: the same operations in the same order.
                    assert_eq!(c.stats.mean_matches, float("MeanMatchScore"), "{label}");
                    assert_eq!(
                        c.stats.variance_matches,
                        Some(float("VarianceMatchScore")),
                        "{label}"
                    );
                }
            }
            compared += 1;
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(compared, 4, "{case}");
}

fn synthetic(case: &str) {
    check(
        case,
        root().join("tests/golden/data/inputs").join(case),
        Params::default(),
    );
}

#[test]
fn prochlorococcus() {
    check("prochlorococcus", root().join(GENOMES), Params::default());
}

macro_rules! synthetic {
    ($($name:ident)*) => { $(#[test] fn $name() { synthetic(stringify!($name)); })* };
}
synthetic!(mutated revcomp multicontig longline lowercase nrun shortline singlehit);

#[test]
fn small_storms() {
    let params = Params {
        storm_size: 20,
        good_min: 3,
        boundary: 240,
        ..Default::default()
    };
    check(
        "mutated_s20",
        root().join("tests/golden/data/inputs/mutated"),
        params,
    );
}

#[test]
fn short_kmers() {
    let params = Params {
        k: 8,
        storm_size: 30,
        good_min: 2,
        boundary: 400,
        extend_to_side: 3,
        ..Default::default()
    };
    check(
        "mutated_k8",
        root().join("tests/golden/data/inputs/mutated"),
        params,
    );
}

fn riffstorm(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_riffstorm"))
        .current_dir(root())
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn legacy_control_file_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().to_str().unwrap();
    let run = riffstorm(&[
        "run",
        "--compat",
        "--legacy-control",
        "hydroplane/control",
        "-o",
        out,
    ]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let summary = report::read_summary(&dir.path().join("summary.json")).unwrap();
    // firstseq duplicates a genome, which is compared only once.
    assert_eq!(summary.comparisons.len(), 4);
    let pair = "GCA_027359595.1_ASM2735959v1_genomic__GCA_000012465.1_ASM1246v1_genomic";
    let hits = dir.path().join(format!("{pair}.hits.tsv"));
    let golden = root().join(format!("tests/golden/data/prochlorococcus/{pair}.tsv"));
    assert!(std::fs::read(&hits).unwrap() == std::fs::read(golden).unwrap());

    let svg = dir.path().join("hits.svg");
    let heat = dir.path().join("heat.svg");
    let summary = dir.path().join("summary.json");
    let s = |p: &Path| p.to_str().unwrap().to_owned();
    assert!(riffstorm(&["plot-hits", &s(&hits), &s(&svg)])
        .status
        .success());
    assert!(riffstorm(&["plot-heatmap", &s(&summary), &s(&heat)])
        .status
        .success());
    assert!(std::fs::read_to_string(svg).unwrap().contains("<circle"));
    assert!(std::fs::read_to_string(heat).unwrap().contains("28.7"));
}

#[test]
fn toml_config_and_errors() {
    let dir = tempfile::tempdir().unwrap();
    let config = dir.path().join("run.toml");
    let input = root().join("tests/golden/data/inputs/mutated");
    std::fs::write(
        &config,
        format!(
            "genomes = [{:?}, {:?}]\nout_dir = \"out\"\n[params]\nstorm_size = 20\ngood_min = 3\nboundary = 240\n",
            input.join("GCA_ref.fna"),
            input.join("GCA_tgt.fna")
        ),
    )
    .unwrap();
    let c = config.to_str().unwrap();
    let run = riffstorm(&["run", "--compat", "--config", c, "--ref", "GCA_ref"]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let got = std::fs::read(dir.path().join("out/GCA_ref__GCA_tgt.hits.tsv")).unwrap();
    let golden = root().join("tests/golden/data/mutated_s20/GCA_ref__GCA_tgt.tsv");
    assert!(got == std::fs::read(golden).unwrap());
    assert!(!dir.path().join("out/GCA_tgt__GCA_ref.hits.tsv").exists());

    for (args, message) in [
        (vec!["run", "--config", c], "not implemented"),
        (
            vec!["run", "--compat", "--config", c, "--ref", "nope"],
            "not among",
        ),
        (
            vec!["run", "--compat", "--config", c, "-k", "32"],
            "between 1 and 31",
        ),
        (
            vec!["run", "--compat", "-o", "/tmp", "missing.fna"],
            "missing.fna",
        ),
    ] {
        let run = riffstorm(&args);
        let err = String::from_utf8_lossy(&run.stderr).into_owned();
        assert!(
            !run.status.success() && err.contains(message),
            "{args:?}: {err}"
        );
    }
    std::fs::write(&config, "[params]\nstormsize = 3\n").unwrap();
    assert!(!riffstorm(&["run", "--compat", "--config", c])
        .status
        .success());
}
