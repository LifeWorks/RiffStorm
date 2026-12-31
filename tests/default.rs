//! Each test shows a defect of the original in compat mode, then that the default mode fixes it.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Mutex;

use riffstorm::config::{Format, Params};
use riffstorm::report::Comparison;
use riffstorm::{pipeline, report};

/// ref_contig, ref_pos, target_contig, target_pos, strand, clouds, storm_clouds, matchcount
type Row = (String, i64, String, i64, char, usize, usize, usize);

fn inputs(case: &str) -> [PathBuf; 2] {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/golden/data/inputs")
        .join(case);
    [dir.join("GCA_ref.fna"), dir.join("GCA_tgt.fna")]
}

fn sequence(path: &Path) -> String {
    let text = std::fs::read_to_string(path).unwrap();
    text.lines().filter(|l| !l.starts_with('>')).collect()
}

fn reverse_complement(s: &str) -> String {
    let pair = |c| match c {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        c => c,
    };
    s.chars().rev().map(pair).collect()
}

/// A deterministic random sequence.
fn random(length: usize, seed: u64) -> String {
    let mut x = seed;
    let mut next = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        b"ACGT"[(x >> 33) as usize % 4] as char
    };
    (0..length).map(|_| next()).collect()
}

/// Compares the first genome with the second.
fn compare_with(
    paths: &[PathBuf; 2],
    params: &Params,
    compat: bool,
) -> riffstorm::Result<(Comparison, String)> {
    let genomes = pipeline::load(paths, params, compat)?;
    let out = Mutex::new(None);
    pipeline::compare(&genomes, Some(&genomes[0].name), params, |c| {
        if c.target.name != genomes[1].name {
            return Ok(());
        }
        *out.lock().unwrap() = Some((c.summary.clone(), c.hits_tsv()));
        Ok(())
    })?;
    let result = out.lock().unwrap().take();
    Ok(result.unwrap())
}

fn compat(paths: &[PathBuf; 2]) -> (Comparison, String) {
    compare_with(paths, &Params::default(), true).unwrap()
}

fn rows(table: &str) -> Vec<Row> {
    let row = |line: &str| {
        let f: Vec<&str> = line.split('\t').collect();
        (
            f[0].into(),
            f[1].parse().unwrap(),
            f[2].into(),
            f[3].parse().unwrap(),
            f[4].parse().unwrap(),
            f[5].parse().unwrap(),
            f[6].parse().unwrap(),
            f[7].parse().unwrap(),
        )
    };
    table.lines().skip(1).map(row).collect()
}

fn default(paths: &[PathBuf; 2]) -> (Comparison, Vec<Row>) {
    let (summary, table) = compare_with(paths, &Params::default(), false).unwrap();
    (summary, rows(&table))
}

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

/// The target is the reference in another layout, so every storm hits its own position.
fn assert_identical(case: &str) {
    let (summary, rows) = default(&inputs(case));
    let storms = summary.storms;
    assert!(storms > 0);
    assert_eq!(rows.len(), storms, "{case}");
    for r in rows {
        assert_eq!((r.1, r.4), (r.3, '+'), "{case}");
        assert_eq!((r.5, r.7), (r.6, r.6), "{case}");
    }
    let stats = summary.cloud_stats.unwrap();
    assert_eq!(stats.storms_hit, storms);
    assert_eq!(stats.over_storms.unwrap().kappa_ud, Some(0.0));
}

#[test]
fn reverse_complement_is_found() {
    let paths = inputs("revcomp");
    assert_eq!(compat(&paths).0.stats.hits, 0);
    let (summary, rows) = default(&paths);
    assert_eq!(rows.len(), summary.storms);
    for r in rows {
        assert_eq!(r.4, '-');
        assert_eq!(r.3, 24500 - 12 - r.1);
        assert_eq!(r.5, r.6);
    }
}

/// Covers substitutions, a deletion, an inversion and a duplication.
#[test]
fn reversing_the_target_mirrors_the_hits() {
    let paths = inputs("mutated");
    let dir = tempfile::tempdir().unwrap();
    let target = sequence(&paths[1]);
    let text = format!(">c0\n{}\n", reverse_complement(&target));
    let flipped = write(dir.path(), "flipped.fna", &text);
    let (_, forward) = default(&paths);
    let (_, reverse) = default(&[paths[0].clone(), flipped]);
    for strand in ['+', '-'] {
        assert!(forward.iter().any(|r| r.4 == strand));
    }
    let mut mirrored: Vec<Row> = reverse
        .into_iter()
        .map(|mut r| {
            r.3 = target.len() as i64 - 12 - r.3;
            r.4 = if r.4 == '+' { '-' } else { '+' };
            r
        })
        .collect();
    let mut forward = forward;
    forward.sort();
    mirrored.sort();
    assert_eq!(forward, mirrored);
}

#[test]
fn coordinates_are_local_to_each_contig() {
    let paths = inputs("multicontig");
    // The target's contigs are the reference's c1, c0 and c2, each found at the same offset.
    let (summary, table) = compat(&paths);
    assert_eq!(summary.storms, 21);
    let columns = |line: &str| -> Vec<i64> { line.split('\t').flat_map(str::parse).collect() };
    assert!(table
        .lines()
        .skip(1)
        .any(|l| columns(l)[0] != columns(l)[1]));

    let (summary, rows) = default(&paths);
    assert_eq!(rows.len(), 21);
    for r in &rows {
        let expected = ["c1", "c0", "c2"][r.0[1..].parse::<usize>().unwrap()];
        assert_eq!(r.2, expected);
        assert_eq!(r.1, r.3);
    }
    let order: Vec<_> = rows.iter().map(|r| (r.0.clone(), r.1)).collect();
    assert!(order.is_sorted());
    // Counting distinct reference positions, as the original intended, would give 8 of 21.
    let stats = summary.cloud_stats.unwrap();
    assert_eq!(
        (stats.storms_hit, stats.storms_hit_fraction),
        (21, Some(1.0))
    );
}

#[test]
fn long_lines_are_read() {
    assert_eq!(compat(&inputs("longline")).0.stats.hits, 0);
    assert_identical("longline");
}

#[test]
fn lower_case_matches() {
    let (summary, _) = compat(&inputs("lowercase"));
    assert!(summary.stats.hits < summary.storms);
    assert_identical("lowercase");
}

#[test]
fn runs_of_n_do_not_match() {
    let paths = inputs("nrun");
    assert!(compat(&paths).0.stats.hits > 0);
    let (summary, rows) = default(&paths);
    assert!(rows.is_empty());
    let stats = summary.cloud_stats.unwrap();
    // 3000 of the 15000 bases are N: two storms are entirely N, one is half N.
    assert_eq!((summary.storms, stats.unsearchable_storms), (11, 2));
    assert_eq!((stats.mean_clouds, stats.over_hits), (None, None));
    assert_eq!(stats.over_storms.unwrap().match_rate, 0.0);

    // Clouds with N do not lower the match rate of an identical storm.
    let dir = tempfile::tempdir().unwrap();
    let copy = dir.path().join("copy.fna");
    std::fs::copy(&paths[0], &copy).unwrap();
    let (summary, rows) = default(&[paths[0].clone(), copy]);
    assert!(rows.iter().any(|r| r.6 < 100));
    assert!(rows.iter().all(|r| r.5 == r.6));
    assert_eq!(
        summary.cloud_stats.unwrap().over_hits.unwrap().match_rate,
        1.0
    );
}

#[test]
fn a_single_hit_has_a_summary() {
    let (summary, rows) = default(&inputs("singlehit"));
    assert_eq!(rows.len(), 1);
    let json = serde_json::to_string(&summary).unwrap();
    let back: Comparison = serde_json::from_str(&json).unwrap();
    assert_eq!(back, summary);
    let stats = back.cloud_stats.unwrap();
    assert_eq!(
        (stats.mean_clouds, stats.variance_clouds),
        (Some(58.0), None)
    );
}

#[test]
fn lines_shorter_than_k_do_not_shift_positions() {
    let (_, table) = compat(&inputs("shortline"));
    let same = |l: &str| l.split('\t').next() == l.split('\t').nth(1);
    assert!(!table.lines().skip(1).all(same));
    assert_identical("shortline");
}

#[test]
fn repeats_do_not_inflate_the_score() {
    let dir = tempfile::tempdir().unwrap();
    let unit = random(12, 1);
    let paths = [
        write(
            dir.path(),
            "a.fna",
            &format!(">a\n{}{unit}{}\n", random(600, 2), random(588, 5)),
        ),
        // One cloud of the storm, six times, in an otherwise unrelated sequence.
        write(
            dir.path(),
            "b.fna",
            &format!(
                ">b\n{}{}{}\n",
                random(600, 3),
                unit.repeat(6),
                random(600, 4)
            ),
        ),
    ];
    let params = Params::default();
    let (summary, _) = compare_with(&paths, &params, true).unwrap();
    assert_eq!((summary.stats.hits, summary.stats.max_matches), (1, 6));
    let (_, table) = compare_with(&paths, &params, false).unwrap();
    assert_eq!(rows(&table).len(), 0);

    // Both counts are reported.
    let params = Params {
        good_min: 1,
        ..params
    };
    let (_, table) = compare_with(&paths, &params, false).unwrap();
    let rows = rows(&table);
    assert_eq!(rows.len(), 1);
    assert_eq!((rows[0].5, rows[0].7), (1, 6));
}

fn riffstorm(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_riffstorm"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(args)
        .output()
        .unwrap()
}

fn succeeds(args: &[&str]) {
    let run = riffstorm(args);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{args:?}: {err}");
}

#[test]
fn kmer_files_have_contents() {
    let dir = tempfile::tempdir().unwrap();
    let text = ">x\nACGTACGN\n>y\ncgtaa\n";
    let input = write(dir.path(), "g.fna", text);
    let (input, out) = (input.to_str().unwrap(), dir.path().to_str().unwrap());
    let args = ["run", input, "-o", out, "-k", "4", "--kmer-counts"];
    succeeds(&args);
    let read = |name: &str| std::fs::read_to_string(dir.path().join(name)).unwrap();
    assert_eq!(
        read("g.kcounts.tsv"),
        "kmer\tcount\nACGT\t1\nCGTA\t2\nGTAA\t1\nGTAC\t1\nTACG\t1\n"
    );
    assert!(!dir.path().join("g.pcounts.tsv").exists());
    succeeds(&[
        "run",
        input,
        "-o",
        out,
        "-k",
        "4",
        "--kmer-positions",
        "--kmer-min",
        "2",
    ]);
    assert_eq!(
        read("g.pcounts.tsv"),
        "kmer\tcount\tpositions\nCGTA\t2\tx:1,y:0\n"
    );
}

/// The shipped control file names one genome twice; the original compared it twice.
#[test]
fn real_genomes_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().to_str().unwrap();
    succeeds(&["run", "--legacy-control", "hydroplane/control", "-o", out]);
    let summary = report::read_summary(&dir.path().join("summary.json")).unwrap();
    assert!(!summary.compat);
    assert_eq!(summary.comparisons.len(), 4);
    for c in &summary.comparisons {
        let stats = c.cloud_stats.as_ref().unwrap();
        let rate = stats.over_hits.as_ref().unwrap().match_rate;
        if c.reference == c.target {
            assert_eq!(stats.storms_hit, c.storms);
            // Not exactly 1: see issue #1 in docs/ISSUES.md.
            assert!(stats.over_storms.as_ref().unwrap().match_rate > 0.999);
        } else {
            assert!((0.2..0.4).contains(&rate), "{rate}");
        }
    }
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_owned();
    let pair = "GCA_027359595.1_ASM2735959v1_genomic__GCA_000012465.1_ASM1246v1_genomic";
    let (hits, heat) = (path("hits.svg"), path("heat.svg"));
    succeeds(&["plot-hits", &path(&format!("{pair}.hits.tsv")), &hits]);
    succeeds(&["plot-heatmap", &path("summary.json"), &heat]);
    // Both strands are drawn.
    let svg = std::fs::read_to_string(hits).unwrap();
    assert!(svg.contains("#0000FF") && svg.contains("#FF0000"));
    assert!(std::fs::read_to_string(heat).unwrap().contains("93.3"));
}

#[test]
fn bad_input_and_settings_are_errors() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().to_str().unwrap();
    let file = |name: &str, text: &str| write(dir.path(), name, text).to_str().unwrap().to_owned();
    let good = file("good.fna", ">a\nACGT\n");
    let twice = file("twice.fna", ">a 1\nACGT\n>a 2\nACGT\n");
    let empty = file("empty.fna", "");
    for (args, message) in [
        (vec![twice.as_str()], "repeat the name"),
        (vec![&empty], "no sequences"),
        (vec![&good, "--fastq"], "line 1"),
        (vec![&good, "--good-min", "101"], "good_min"),
        (vec![&good, "--boundary", "0"], "boundary"),
        (vec![&good, "--extend-to-side=-1"], "extend_to_side"),
    ] {
        let run = riffstorm(&[&["run", "-o", out], &args[..]].concat());
        let err = String::from_utf8_lossy(&run.stderr).into_owned();
        assert!(
            !run.status.success() && err.contains(message),
            "{args:?}: {err}"
        );
    }
}

#[test]
fn paired_reads_may_share_names() {
    let dir = tempfile::tempdir().unwrap();
    let text = "@r 1\nACGTN\n+\nIIIII\n@r 2\nACG\n+\nIII\n";
    let path = write(dir.path(), "reads.fq", text);
    let params = Params {
        k: 4,
        format: Format::Fastq,
        ..Default::default()
    };
    let genomes = pipeline::load(&[path], &params, false).unwrap();
    assert_eq!(genomes[0].contigs.len(), 2);
    let warnings = genomes[0].warnings.join("\n");
    for w in ["repeat the name", "shorter than k", "1 of 8 bases"] {
        assert!(warnings.contains(w), "{warnings}");
    }
}

fn gzip(data: &[u8]) -> Vec<u8> {
    let mut out = flate2::write::GzEncoder::new(vec![], Default::default());
    out.write_all(data).unwrap();
    out.finish().unwrap()
}

#[test]
fn gzipped_input_gives_the_same_results() {
    let dir = tempfile::tempdir().unwrap();
    let plain = inputs("mutated");
    let text = std::fs::read(&plain[1]).unwrap();
    // Several gzip members, as written by bgzip.
    let (a, b) = text.split_at(5000);
    let packed = dir.path().join("GCA_tgt.fna.gz");
    std::fs::write(&packed, [gzip(a), gzip(b)].concat()).unwrap();
    let mixed = [plain[0].clone(), packed.clone()];
    for compat in [false, true] {
        let params = Params::default();
        let expected = compare_with(&plain, &params, compat).unwrap();
        assert_eq!(compare_with(&mixed, &params, compat).unwrap(), expected);
    }

    let whole = std::fs::read(&packed).unwrap();
    std::fs::write(&packed, &whole[..whole.len() - 20]).unwrap();
    let error = compare_with(&mixed, &Params::default(), false).unwrap_err();
    assert!(error.to_string().contains("GCA_tgt.fna.gz"));
}

#[test]
fn results_do_not_depend_on_threads() {
    let input = tempfile::tempdir().unwrap();
    let paths: Vec<String> = ["mutated", "multicontig", "nrun"]
        .iter()
        .flat_map(|case| {
            let [a, b] = inputs(case);
            [(a, "ref"), (b, "tgt")].map(|(path, role)| (path, format!("{case}_{role}.fna")))
        })
        .map(|(path, name)| {
            let copy = input.path().join(name);
            std::fs::copy(path, &copy).unwrap();
            copy.to_str().unwrap().to_owned()
        })
        .collect();
    for mode in [None, Some("--compat")] {
        let outputs = ["1", "2", "7"].map(|threads| {
            let dir = tempfile::tempdir().unwrap();
            let out = dir.path().to_str().unwrap();
            let mut args = vec!["run", "-o", out, "--threads", threads, "--plots"];
            args.extend(mode);
            args.extend(paths.iter().map(String::as_str));
            succeeds(&args);
            let mut files = BTreeMap::new();
            for entry in std::fs::read_dir(dir.path()).unwrap() {
                let path = entry.unwrap().path();
                let name = path.file_name().unwrap().to_str().unwrap().to_owned();
                files.insert(name, std::fs::read(path).unwrap());
            }
            let performance = files.remove("performance.json").unwrap();
            let performance: serde_json::Value = serde_json::from_slice(&performance).unwrap();
            assert_eq!(performance["threads"].to_string(), threads);
            let stages = performance["stages"].as_array().unwrap();
            let names: Vec<_> = stages.iter().map(|s| s["name"].as_str().unwrap()).collect();
            assert_eq!(names, ["indexing", "matching", "plotting"]);
            files
        });
        // 36 tables, 36 plots, the heatmap and the summary.
        assert_eq!(outputs[0].len(), 74);
        assert!(outputs[0] == outputs[1] && outputs[0] == outputs[2]);
    }
}

/// Reversed without complementing, a genome keeps its composition but has no homology.
#[test]
fn evalues_tell_homology_from_chance() {
    let dir = tempfile::tempdir().unwrap();
    let root =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("references/109PromarinusGenomes18Nov2023");
    let a = root.join("GCA_027359595.1/GCA_027359595.1_ASM2735959v1_genomic.fna");
    let b = root.join("GCA_000012465.1/GCA_000012465.1_ASM1246v1_genomic.fna");
    let reversed: String = sequence(&b).chars().rev().collect();
    let decoy = write(dir.path(), "decoy.fna", &format!(">d\n{reversed}\n"));
    let evalues = |target: PathBuf| -> Vec<f64> {
        let (_, table) = compare_with(&[a.clone(), target], &Params::default(), false).unwrap();
        let last = |line: &str| line.rsplit('\t').next().unwrap().parse().unwrap();
        table.lines().skip(1).map(last).collect()
    };
    let significant = |e: Vec<f64>| e.iter().filter(|&&e| e < 0.01).count();
    assert!(significant(evalues(b)) > 1000);
    assert_eq!(significant(evalues(decoy)), 0);
}

#[test]
fn frequent_kmers_can_be_skipped() {
    let paths = inputs("mutated");
    let base = Params {
        k: 6,
        boundary: 600,
        ..Default::default()
    };
    let all = compare_with(&paths, &base, false).unwrap();
    let limit = |n| Params {
        max_occurrences: Some(n),
        ..base.clone()
    };
    // Nothing is this frequent.
    assert_eq!(compare_with(&paths, &limit(100_000), false).unwrap(), all);
    let (summary, table) = compare_with(&paths, &limit(8), false).unwrap();
    let stats = summary.cloud_stats.unwrap();
    assert!(stats.masked_clouds > 0);
    assert!(rows(&table).iter().all(|r| r.5 <= r.6 && r.6 < 100));
    assert!(compare_with(&paths, &limit(8), true).is_err());
}

#[test]
fn small_k_gives_a_warning() {
    let paths = inputs("mutated");
    let warnings = |k| {
        let params = Params {
            k,
            ..Default::default()
        };
        pipeline::load(&paths, &params, false).unwrap()[0]
            .warnings
            .join("")
    };
    assert!(warnings(6).contains("consider k = 9"), "{}", warnings(6));
    assert_eq!(warnings(9), "");
}
