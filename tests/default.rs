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
    pipeline::compare(&genomes, Some(&genomes[0].name), None, params, |c| {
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
        // 36 tables of hits, 36 plots, the heatmap and the summary; also 36 tables of blocks.
        let blocks = if mode.is_none() { 36 } else { 0 };
        assert_eq!(outputs[0].len(), 74 + blocks);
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

/// Two unrelated random genomes; parts of the target are as poor in GC as the reference.
#[test]
fn evalues_follow_the_local_composition_of_the_target() {
    let dir = tempfile::tempdir().unwrap();
    // Of the two random sequences, the second only tells which bases to replace by A or T.
    let poor = |length: usize, seed: u64| -> String {
        let change = random(length, seed + 1000);
        let bases = random(length, seed);
        bases
            .chars()
            .zip(change.chars())
            .map(|(b, c)| match (b, c) {
                ('G', 'A' | 'C') => 'A',
                ('C', 'A' | 'C') => 'T',
                _ => b,
            })
            .collect()
    };
    let mut found = [0; 2];
    for seed in 1..=4 {
        let reference = poor(1_000_000, seed);
        let target: String = (0..10)
            .map(|i| random(190_000, 100 * seed + i) + &poor(10_000, 100 * seed + 50 + i))
            .collect();
        let paths = [
            write(dir.path(), "a.fna", &format!(">a\n{reference}\n")),
            write(dir.path(), "b.fna", &format!(">b\n{target}\n")),
        ];
        let (_, table) = compare_with(&paths, &Params::default(), false).unwrap();
        for line in table.lines().skip(1) {
            let evalue: f64 = line.rsplit('\t').next().unwrap().parse().unwrap();
            found[0] += usize::from(evalue <= 1.0);
            found[1] += usize::from(evalue <= 10.0);
        }
    }
    eprintln!("{found:?}");
    // 4 and 40 are expected.
    assert!(found[0] <= 10 && (20..=60).contains(&found[1]), "{found:?}");
}

/// Adjacent k-mers of a tandem repeat can be the same sequence, shifted by one base each.
#[test]
fn overlapping_matches_are_one_coincidence() {
    let dir = tempfile::tempdir().unwrap();
    let repeat = "GATTCCAGTACTG".repeat(80);
    let reference = random(30_000, 41) + &repeat + &random(30_000, 42);
    let evalue = |inserted: &str| {
        let target = random(30_000, 43) + inserted + &random(30_000, 44);
        let paths = [
            write(dir.path(), "r.fna", &format!(">r\n{reference}\n")),
            write(dir.path(), "t.fna", &format!(">t\n{target}\n")),
        ];
        let (_, table) = compare_with(&paths, &Params::default(), false).unwrap();
        let hit = table.lines().nth(1).unwrap();
        let fields: Vec<f64> = hit.split('\t').filter_map(|f| f.parse().ok()).collect();
        let [.., clouds, _, _, _, evalue] = fields[..] else {
            panic!("{hit}")
        };
        assert!(clouds >= 9.0, "{hit}");
        evalue
    };
    // Nine different k-mers of the repeat match in 20 bases, which are hardly rarer than one.
    assert!(evalue(&repeat[..20]) > 0.01);
    assert!(evalue(&reference[29_000..30_000]) < 1e-10);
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

/// ref_start, ref_end, target_contig, target_start, target_end, strand, matches, clouds
type BlockRow = (i64, i64, String, i64, i64, char, usize, usize);

fn blocks(paths: &[PathBuf; 2], params: &Params) -> (Comparison, Vec<BlockRow>) {
    let genomes = pipeline::load(paths, params, false).unwrap();
    let out = Mutex::new(None);
    pipeline::compare(&genomes, Some(&genomes[0].name), None, params, |c| {
        if c.target.name == genomes[1].name {
            *out.lock().unwrap() = Some((c.summary.clone(), c.blocks_tsv().unwrap()));
        }
        Ok(())
    })
    .unwrap();
    let (summary, table) = out.into_inner().unwrap().unwrap();
    let row = |line: &str| {
        let f: Vec<&str> = line.split('\t').collect();
        (
            f[1].parse().unwrap(),
            f[2].parse().unwrap(),
            f[3].into(),
            f[4].parse().unwrap(),
            f[5].parse().unwrap(),
            f[6].parse().unwrap(),
            f[7].parse().unwrap(),
            f[9].parse().unwrap(),
        )
    };
    let rows = table.lines().skip(1).map(row).collect();
    (summary, rows)
}

/// Issue #1: a copy of the seed k-mer before the true position takes over the hit.
#[test]
fn blocks_are_not_misplaced_by_repeats() {
    let dir = tempfile::tempdir().unwrap();
    let mut genome = random(12_000, 11);
    // The seed of the storm at 6000 to 7200 is at 6600. Its copy is 5900 bases earlier.
    let seed = genome[6600..6612].to_owned();
    genome.replace_range(700..712, &seed);
    let paths = [
        write(dir.path(), "a.fna", &format!(">a\n{genome}\n")),
        write(dir.path(), "b.fna", &format!(">b\n{genome}\n")),
    ];
    let (_, hits) = default(&paths);
    let hit = hits.iter().find(|h| h.1 == 6600).unwrap();
    assert_eq!(hit.3, 700);
    assert!(hit.5 < hit.6);
    let (summary, blocks) = blocks(&paths, &Params::default());
    assert_eq!(blocks, [(0, 12000, "b".into(), 0, 12000, '+', 1000, 1000)]);
    let chained = summary.cloud_stats.unwrap().chained;
    assert_eq!(chained.over_genome.unwrap().match_rate, 1.0);
}

/// Issues #3 and #5: each match is in one block, and both sequences have exact positions.
#[test]
fn blocks_show_rearrangements() {
    let dir = tempfile::tempdir().unwrap();
    let g = random(48_000, 12);
    let piece = |a: usize, b: usize| &g[a..b];
    // 12000..24000 is inverted, and 36000..42000 is moved to another contig.
    let target = format!(
        ">x\n{}{}{}{}\n>y\n{}\n",
        piece(0, 12_000),
        reverse_complement(piece(12_000, 24_000)),
        piece(24_000, 36_000),
        piece(42_000, 48_000),
        piece(36_000, 42_000)
    );
    let paths = [
        write(dir.path(), "a.fna", &format!(">a\n{g}\n")),
        write(dir.path(), "b.fna", &target),
    ];
    let row = |a, b, contig: &str, c, d, strand| {
        let clouds = (b - a) as usize / 12;
        (a, b, contig.into(), c, d, strand, clouds, clouds)
    };
    let expected: [BlockRow; 5] = [
        row(0, 12_000, "x", 0, 12_000, '+'),
        row(12_000, 24_000, "x", 12_000, 24_000, '-'),
        row(24_000, 36_000, "x", 24_000, 36_000, '+'),
        row(36_000, 42_000, "y", 0, 6_000, '+'),
        row(42_000, 48_000, "x", 36_000, 42_000, '+'),
    ];
    let (summary, found) = blocks(&paths, &Params::default());
    assert_eq!(found, expected);
    let chained = summary.cloud_stats.unwrap().chained;
    assert_eq!((chained.blocks, chained.covered), (5, Some(1.0)));
}

/// Issue #7: the k-mer of 13 clouds occurs once in the target.
#[test]
fn one_match_is_not_a_block() {
    let dir = tempfile::tempdir().unwrap();
    let motif = "GCTTTCTTCTCT";
    let (mut a, mut b) = (random(1200, 13), random(12_000, 14));
    a.replace_range(540..696, &motif.repeat(13));
    b.replace_range(6000..6012, motif);
    let paths = [
        write(dir.path(), "a.fna", &format!(">a\n{a}\n")),
        write(dir.path(), "b.fna", &format!(">b\n{b}\n")),
    ];
    let (_, hits) = default(&paths);
    assert_eq!((hits.len(), hits[0].5), (1, 13));
    assert_eq!(blocks(&paths, &Params::default()).1, []);
}

/// With 12-mers alone, the diverged middle splits the block or ends it.
#[test]
fn blocks_cross_diverged_regions() {
    let dir = tempfile::tempdir().unwrap();
    let g = random(36_000, 15);
    // One base in nine changes between 12000 and 24000, so no 12-mer is left there.
    let mut copy = g.clone().into_bytes();
    for b in copy[12_000..24_000].iter_mut().skip(3).step_by(9) {
        *b = if *b == b'A' { b'C' } else { b'A' };
    }
    let copy = String::from_utf8(copy).unwrap();
    for minus in [false, true] {
        let target = if minus {
            reverse_complement(&copy)
        } else {
            copy.clone()
        };
        let paths = [
            write(dir.path(), "a.fna", &format!(">a\n{g}\n")),
            write(dir.path(), "b.fna", &format!(">b\n{target}\n")),
        ];
        let (_, found) = blocks(&paths, &Params::default());
        assert_eq!(found.len(), 1);
        let b = &found[0];
        assert_eq!((b.0, b.1, b.3, b.4), (0, 36_000, 0, 36_000));
        assert_eq!((b.5 == '-', b.7), (minus, 3000));
        assert!((2000..2010).contains(&b.6), "{}", b.6);
    }
}

/// Copies of a tandem repeat match next to the main diagonal. Their blocks must not continue along it.
#[test]
fn repeats_do_not_duplicate_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let mut g = random(36_000, 16);
    // Ten copies of 84 bases, so that a shift by one copy still leaves 63 matching clouds.
    let unit = g[12_000..12_084].to_owned();
    g.replace_range(12_000..12_840, &unit.repeat(10));
    let mut copy = g.clone();
    // The target has two copies less, so both ends of the repeat are aligned with different copies.
    copy.replace_range(12_000..12_168, "");
    let paths = [
        write(dir.path(), "a.fna", &format!(">a\n{g}\n")),
        write(dir.path(), "b.fna", &format!(">b\n{copy}\n")),
    ];
    let (_, found) = blocks(&paths, &Params::default());
    let bases: i64 = found.iter().map(|b| b.1 - b.0).sum();
    assert!(bases < 36_000 + 2 * 840, "{found:?}");
}

/// Changes about one base in `every`, always to the same base at the same site.
fn mutate(s: &str, every: usize, seed: u64) -> String {
    let choice = random(s.len() * 8, seed).into_bytes();
    let changed = |i: usize| {
        let digits = choice[i * 8..i * 8 + 8].iter();
        let n = digits.fold(0, |n, &b| {
            4 * n + b"ACGT".iter().position(|&c| c == b).unwrap()
        });
        n % every == 0
    };
    let next = |b| match b {
        b'A' => 'G',
        b'G' => 'A',
        b'C' => 'T',
        _ => 'C',
    };
    s.bytes()
        .enumerate()
        .map(|(i, b)| if changed(i) { next(b) } else { b as char })
        .collect()
}

/// Every storm has several random hits, so storms of the missing half have hits as well.
#[test]
fn kappa_is_right_if_random_hits_are_frequent() {
    let dir = tempfile::tempdir().unwrap();
    let reference = random(400_000, 31);
    let target = mutate(&reference[..200_000], 20, 32) + &random(200_000, 33);
    let paths = [
        write(dir.path(), "r.fna", &format!(">r\n{reference}\n")),
        write(dir.path(), "t.fna", &format!(">t\n{target}\n")),
    ];
    let params = Params {
        k: 8,
        storm_size: 20,
        boundary: 400,
        good_min: 3,
        ..Params::default()
    };
    let (c, _) = compare_with(&paths, &params, false).unwrap();
    let stats = c.cloud_stats.unwrap();
    assert!(stats.expected_random_hits > 2.0 * c.storms as f64);
    let fit = stats.corrected.unwrap();
    assert!((fit.kappa_ud.value - 0.05).abs() < 0.005, "{fit:?}");
    assert!((fit.absent.value - 0.5).abs() < 0.05, "{fit:?}");
}

#[test]
fn expanded_clouds_find_more_and_do_not_depend_on_order() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().to_str().unwrap();
    // An ancestor with many changes, and its close relatives.
    let genome = random(60_000, 21);
    let relative = mutate(&genome, 8, 22);
    let fasta = |name: &str, seq: &str| {
        let path = write(dir.path(), &format!("{name}.fna"), &format!(">s\n{seq}\n"));
        path.to_str().unwrap().to_owned()
    };
    let a = fasta("a", &genome);
    let training = [
        fasta("t1", &mutate(&relative, 40, 23)),
        fasta("t2", &reverse_complement(&mutate(&relative, 40, 24))),
        fasta("t3", &mutate(&genome, 30, 25)),
    ];
    let other = fasta("other", &mutate(&relative, 40, 26));
    let expand = |out: &str, order: [&String; 4]| {
        let out = format!("{root}/{out}");
        let mut args = vec!["expand", "--ref", "a", "-o", &out];
        args.extend(order.map(String::as_str));
        succeeds(&args);
        ["a.clouds.tsv", "a.expand.json"]
            .map(|f| std::fs::read_to_string(format!("{out}/{f}")).unwrap())
    };
    let [t1, t2, t3] = &training;
    let clouds = expand("x", [&a, t1, t2, t3]);
    assert_eq!(clouds, expand("y", [t3, t2, &a, t1]));
    assert!(clouds[0].lines().count() > 1000);

    let file = format!("{root}/x/a.clouds.tsv");
    let run = |out: &str, extra: &[&str]| {
        let out = format!("{root}/{out}");
        let mut args = vec!["run", "--ref", "a", "-o", &out, &a, &other];
        args.extend(extra);
        succeeds(&args);
        report::read_summary(Path::new(&format!("{out}/summary.json"))).unwrap()
    };
    let (plain, full) = (run("p", &[]), run("f", &["--clouds", &file]));
    assert!(full.comparisons[1].stats.mean_matches > 1.5 * plain.comparisons[1].stats.mean_matches);
    // Divergence uses seeds only.
    let kappa = |s: &riffstorm::report::Summary| {
        let stats = s.comparisons[1].cloud_stats.clone().unwrap();
        (stats.over_storms, stats.corrected)
    };
    assert_eq!(kappa(&plain), kappa(&full));

    // Clouds of another genome are refused.
    let wrong = ["run", "--ref", "t3", "-o", root, "--clouds", &file, t3, &a];
    let output = Command::new(env!("CARGO_BIN_EXE_riffstorm"))
        .args(wrong)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("another seed"));
}

mod reads {
    use super::*;
    use riffstorm::reads::{compare, Options, Reference, Sample, HITS_HEADER};

    const OPTIONS: Options = Options {
        k: 12,
        min_matches: None,
        max_insert: 1000,
        max_occurrences: None,
    };

    fn reference(name: &str, seq: &str) -> Reference {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(format!("{name}.fna"));
        std::fs::write(&path, format!(">c\n{seq}\n")).unwrap();
        let g = riffstorm::io::read(&path, &Params::default()).unwrap();
        Reference {
            name: g.name,
            contigs: g.contigs,
        }
    }

    /// Fragments of 300 bases every `step` bases, alternating between strands, as FASTA of both mates.
    fn pairs(seq: &str, step: usize, name: &str) -> [String; 2] {
        let mut out = [String::new(), String::new()];
        for (i, at) in (0..seq.len() - 300).step_by(step).enumerate() {
            let mut fragment = seq[at..at + 300].to_owned();
            if i % 2 == 1 {
                fragment = reverse_complement(&fragment);
            }
            out[0] += &format!(">{name}{at}/1\n{}\n", &fragment[..150]);
            let mate = reverse_complement(&fragment[150..]);
            out[1] += &format!(">{name}{at}/2\n{mate}\n");
        }
        out
    }

    fn run(
        references: &[Reference],
        files: &[&str],
        options: &Options,
    ) -> riffstorm::Result<(Sample, String)> {
        let dir = tempfile::tempdir().unwrap();
        let paths: Vec<PathBuf> = (0..files.len())
            .map(|i| dir.path().join(format!("{i}")))
            .collect();
        for (path, text) in paths.iter().zip(files) {
            std::fs::write(path, text).unwrap();
        }
        let mut table = vec![];
        let to: &mut (dyn Write + Send) = &mut table;
        let sample = compare(
            references,
            &paths[0],
            paths.get(1),
            options,
            Some((Path::new("table"), to)),
        )?;
        Ok((sample, String::from_utf8(table).unwrap()))
    }

    #[test]
    fn positions_of_pairs_on_both_strands() {
        let genome = random(50_000, 5);
        let [a, b] = pairs(&genome, 500, "r");
        let (sample, table) = run(&[reference("g", &genome)], &[&a, &b], &OPTIONS).unwrap();
        assert_eq!((sample.fragments, sample.fragments_hit), (100, 100));
        let mut lines = table.lines();
        assert_eq!(lines.next(), Some(HITS_HEADER));
        for (i, line) in lines.enumerate() {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f[0], format!("r{}/1", i * 500));
            assert_eq!(f[3], (i * 500).to_string(), "{line}");
            assert_eq!(f[4], if i % 2 == 0 { "+" } else { "-" }, "{line}");
            // Every cloud within the mates matches.
            assert_eq!(f[5], f[6], "{line}");
        }
    }

    #[test]
    fn fraction_of_a_mixture() {
        let genome = random(200_000, 6);
        let [a, b] = pairs(&genome, 100, "r");
        let [c, d] = pairs(&random(800_000, 7), 100, "o");
        let (sample, _) = run(
            &[reference("g", &genome)],
            &[&(a + &c), &(b + &d)],
            &OPTIONS,
        )
        .unwrap();
        let source = &sample.sources[0];
        let fraction = source.fraction.unwrap();
        assert!((fraction.value - 0.2).abs() < 0.005, "{fraction:?}");
        assert!(fraction.low <= 0.2 && 0.2 <= fraction.high, "{fraction:?}");
        assert!(source.kappa_ud.unwrap().value < 0.002, "{source:?}");
    }

    #[test]
    fn reads_shared_by_references_are_split_by_their_own_reads() {
        // The second half is the same in both; only the first has reads in its own part.
        let shared = random(100_000, 8);
        let [one, two] = [9, 10].map(|seed| random(100_000, seed) + &shared);
        let references = [reference("one", &one), reference("two", &two)];
        let [a, b] = pairs(&one, 100, "r");
        let (sample, _) = run(&references, &[&a, &b], &OPTIONS).unwrap();
        let hits: Vec<f64> = sample.sources.iter().map(|s| s.hits).collect();
        assert!(hits[0] > 1.8 * 1000.0 && hits[1] < 0.1 * 1000.0, "{hits:?}");
    }

    #[test]
    fn results_do_not_depend_on_threads() {
        let genome = random(100_000, 11);
        let [a, b] = pairs(&genome, 50, "r");
        let go = |threads| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
            pool.unwrap().install(|| {
                let (sample, table) = run(&[reference("g", &genome)], &[&a, &b], &OPTIONS).unwrap();
                (serde_json::to_string(&sample).unwrap(), table)
            })
        };
        assert_eq!(go(1), go(8));
    }

    #[test]
    fn single_reads_as_fastq_and_no_hits() {
        let genome = random(20_000, 12);
        let other = random(150, 13);
        let quality = "I".repeat(150);
        let text = format!(
            "@a x\n{}\n+\n{quality}\n@b\n{other}\n+\n{quality}\n",
            genome[1000..1150].to_lowercase()
        );
        let references = [reference("g", &genome), reference("h", &random(20_000, 14))];
        let (sample, table) = run(&references, &[&text], &OPTIONS).unwrap();
        assert_eq!((sample.fragments, sample.fragments_hit), (2, 1));
        assert_eq!(table.lines().count(), 2);
        assert!(sample.sources[1].fraction.is_none());
        assert!(!sample.sources[0].reliable);
        assert_eq!(sample.sources[0].detected, 0.5);
        assert_eq!(sample.sources[1].detected, 0.0);
    }

    /// A copy in which each base changes with the given chance.
    fn diverge(seq: &str, seed: u64, rate: f64) -> String {
        let (dice, bases) = (random(12 * seq.len(), seed), random(seq.len(), seed + 1));
        let number = |i: usize| {
            let digits = dice.as_bytes()[12 * i..12 * i + 12].iter();
            let value = digits.fold(0, |n, &b| {
                4 * n + b"ACGT".iter().position(|c| *c == b).unwrap()
            });
            value as f64 / f64::from(1 << 24)
        };
        // A quarter of the new bases equals the old.
        let change = |(i, (old, new))| match number(i) * 0.75 < rate {
            true => new,
            false => old,
        };
        seq.chars()
            .zip(bases.chars())
            .enumerate()
            .map(change)
            .collect()
    }

    #[test]
    fn close_and_distant_relatives() {
        let genome = random(400_000, 18);
        let close = pairs(&diverge(&genome, 19, 0.01), 40, "c");
        let distant = pairs(&diverge(&genome, 21, 0.1), 40, "d");
        let other = pairs(&random(3_200_000, 23), 40, "o");
        let files = [0, 1].map(|i| [&close[i][..], &distant[i], &other[i]].concat());
        let references = [reference("g", &genome)];
        let (sample, _) = run(&references, &[&files[0], &files[1]], &OPTIONS).unwrap();
        let source = &sample.sources[0];
        let fraction = source.fraction.unwrap();
        assert!((fraction.value - 0.2).abs() < 0.01, "{source:?}");
        assert!(fraction.low <= 0.2 && 0.2 <= fraction.high, "{source:?}");
        assert_eq!(source.groups.len(), 2, "{source:?}");
        for (group, kappa) in source.groups.iter().zip([0.01, 0.1]) {
            assert!((group.fraction - 0.1).abs() < 0.015, "{source:?}");
            assert!((group.kappa_ud - kappa).abs() < 0.015, "{source:?}");
        }

        // One group stays one.
        let files = [0, 1].map(|i| [&distant[i][..], &other[i]].concat());
        let (sample, _) = run(&references, &[&files[0], &files[1]], &OPTIONS).unwrap();
        assert_eq!(sample.sources[0].groups.len(), 1, "{:?}", sample.sources[0]);
    }

    #[test]
    fn unknown_bases_are_not_divergence() {
        let genome = random(200_000, 17);
        let hide = |text: String| -> String {
            let line = |l: &str| match l.starts_with('>') {
                true => format!("{l}\n"),
                false => format!("{}{}\n", &l[..80], "N".repeat(l.len() - 80)),
            };
            text.lines().map(line).collect()
        };
        let [a, b] = pairs(&genome, 100, "r").map(hide);
        let (sample, table) = run(&[reference("g", &genome)], &[&a, &b], &OPTIONS).unwrap();
        for line in table.lines().skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f[5], f[6], "{line}");
        }
        let source = &sample.sources[0];
        assert!(source.kappa_ud.unwrap().value < 0.002, "{source:?}");
        assert!(source.fraction.unwrap().value > 0.99, "{source:?}");
    }

    #[test]
    fn nearly_identical_references_are_not_told_apart() {
        let genome = random(200_000, 26);
        // The sample has a relative of the first, and more of the second.
        let twin = diverge(&genome, 27, 0.001);
        let own = pairs(&diverge(&genome, 29, 0.05), 400, "a");
        let others = pairs(&twin, 40, "b");
        let files = [0, 1].map(|i| own[i].clone() + &others[i]);
        let truth = [500.0 / 5500.0, 5000.0 / 5500.0];
        let references = [
            reference("one", &genome),
            reference("two", &twin),
            reference("far", &random(200_000, 31)),
        ];
        let (sample, _) = run(&references, &[&files[0], &files[1]], &OPTIONS).unwrap();
        let sum: f64 = sample.sources[..2]
            .iter()
            .map(|s| s.fraction.unwrap().value)
            .sum();
        assert!((sum - 1.0).abs() < 0.02, "{sum}");
        for (i, other) in [(0, "two"), (1, "one")] {
            let source = &sample.sources[i];
            assert_eq!(source.similar, [other]);
            assert!(!source.reliable);
            let fraction = source.fraction.unwrap();
            assert!(
                fraction.low <= truth[i] && truth[i] <= fraction.high,
                "{fraction:?}"
            );
        }
        assert!(sample.sources[2].similar.is_empty());
    }

    #[test]
    fn references_without_hits_of_their_own_have_no_fraction() {
        // The second reference has a piece in common with the first, whose reads fit the first better.
        let genome = random(200_000, 33);
        let piece = diverge(&genome[50_000..60_000], 34, 0.05);
        let absent = random(190_000, 36) + &piece;
        let [a, b] = pairs(&genome, 20, "r");
        let references = [reference("here", &genome), reference("absent", &absent)];
        let (sample, _) = run(&references, &[&a, &b], &OPTIONS).unwrap();
        assert!(sample.sources[0].fraction.unwrap().value > 0.99);
        let source = &sample.sources[1];
        assert!(source.hits > 0.0 && source.hits < 1.0, "{source:?}");
        assert!(source.fraction.is_none(), "{source:?}");
        assert!(source.kappa_ud.is_none() && source.sensitivity.is_none());
        assert!(source.groups.is_empty() && !source.reliable);
    }

    #[test]
    fn chance_hits_of_reads_from_other_references_do_not_hide_a_rare_one() {
        // Single matches are common by chance, but the reads of the first reference match it much better.
        let genome = random(200_000, 40);
        let rare = random(100_000, 41);
        let absent = random(100_000, 42);
        let [a, b] = pairs(&genome, 10, "a");
        let [c, d] = pairs(&rare, 2_500, "r");
        let references = [
            reference("common", &genome),
            reference("rare", &rare),
            reference("absent", &absent),
        ];
        let options = Options {
            min_matches: Some(1),
            ..OPTIONS
        };
        let files = [a + &c, b + &d];
        let (sample, _) = run(&references, &[&files[0], &files[1]], &options).unwrap();
        let fragments = sample.fragments as f64;
        let [_, rare, absent] = &sample.sources[..] else {
            panic!()
        };
        assert!(rare.hits_reversed > 1000, "{rare:?}");
        let found = rare.detected * fragments;
        // Its own reads, reversed, have some of their hits by chance in it, which are subtracted.
        let chance = rare.hits_reversed as f64 / fragments;
        assert!(found > 40.0 * (1.0 - 2.0 * chance), "{rare:?}");
        assert!(found < 41.0, "{rare:?}");
        let fraction = rare.fraction.unwrap();
        assert!(
            (fraction.value * fragments - 40.0).abs() < 4.0,
            "{fraction:?}"
        );
        assert!(absent.detected * fragments < 1.0, "{absent:?}");
        assert!(absent.fraction.is_none(), "{absent:?}");
    }

    #[test]
    fn fraction_is_not_extrapolated_if_nearly_all_reads_are_missed() {
        // Half of the reads come from a relative that is so distant that few of them have a hit.
        let genome = random(300_000, 50);
        let [a, b] = pairs(&diverge(&genome, 51, 0.3), 20, "r");
        let [c, d] = pairs(&random(300_000, 53), 20, "o");
        let files = [a + &c, b + &d];
        let references = [reference("g", &genome)];
        let (sample, _) = run(&references, &[&files[0], &files[1]], &OPTIONS).unwrap();
        let source = &sample.sources[0];
        assert!(source.hits > 10.0, "{source:?}");
        assert!(source.sensitivity.unwrap() < 0.1, "{source:?}");
        assert!(source.fraction.is_none(), "{source:?}");
        assert!(source.fraction_beta.is_none() && source.fraction_gamma.is_none());
        assert!(source.kappa_ud.is_none() && source.kappa_cud.is_none());
        assert!(source.groups.is_empty() && !source.reliable);
        assert!(source.at_most.unwrap() >= 0.5, "{source:?}");
        assert!(source.detected > 0.0 && source.detected < 0.05);
    }

    #[test]
    fn chance_hits_of_reads_from_elsewhere_are_subtracted() {
        // The same with reads that no reference explains.
        let [a, b] = pairs(&random(3_000_000, 43), 300, "a");
        let rare = random(100_000, 44);
        let [c, d] = pairs(&rare, 250, "r");
        let references = [
            reference("other", &random(200_000, 45)),
            reference("rare", &rare),
        ];
        let options = Options {
            min_matches: Some(1),
            ..OPTIONS
        };
        let files = [a + &c, b + &d];
        let (sample, _) = run(&references, &[&files[0], &files[1]], &options).unwrap();
        let source = &sample.sources[1];
        assert!(source.hits_reversed > 1000, "{source:?}");
        let found = source.detected * sample.fragments as f64;
        let deviation = (2.0 * source.hits_reversed as f64).sqrt();
        assert!((found - 400.0).abs() < 3.0 * deviation, "{source:?}");
    }

    #[test]
    fn mates_that_are_not_found_cover_as_many_clouds_as_others() {
        let genome = random(200_000, 24);
        let [a, _] = pairs(&genome, 37, "r");
        let noise = random(150 * a.lines().count(), 25);
        let mates = a
            .lines()
            .enumerate()
            .map(|(i, line)| match line.starts_with('>') {
                true => format!("{line}\n"),
                false => format!("{}\n", &noise[150 * i..150 * (i + 1)]),
            });
        let b: String = mates.collect::<String>().replace("/1", "/2");
        let (_, table) = run(&[reference("g", &genome)], &[&a, &b], &OPTIONS).unwrap();
        let clouds: Vec<f64> = table
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(6).unwrap().parse().unwrap())
            .collect();
        assert!(clouds.len() > 5000);
        // A read of 150 bases covers 11 clouds, or 12 if it starts at one of 7 of the 12 bases.
        let mean = clouds.iter().sum::<f64>() / clouds.len() as f64;
        assert!((mean - 2.0 * (11.0 + 7.0 / 12.0)).abs() < 0.03, "{mean}");
    }

    #[test]
    fn malformed_reads_are_errors() {
        let g = [reference("g", &random(5_000, 15))];
        let read = random(100, 16);
        let fail = |files: &[&str]| run(&g, files, &OPTIONS).err().unwrap().to_string();
        assert!(fail(&[""]).contains("no reads"));
        assert!(fail(&["ACGT\n"]).contains("neither"));
        assert!(fail(&[&format!("@a\n{read}\n+\nII\n")]).contains("line 4"));
        assert!(fail(&[&format!("@a\n{read}\n")]).contains("line"));
        let one = format!(">a/1\n{read}\n");
        assert!(fail(&[&one, &format!(">b/2\n{read}\n")]).contains("not the mate"));
        assert!(
            fail(&[&one, &format!(">a/2\n{read}\n>b/2\n{read}\n")]).contains("different numbers")
        );
        let options = Options {
            min_matches: Some(0),
            ..OPTIONS
        };
        assert!(run(&g, &[&one], &options).is_err());
    }
}
