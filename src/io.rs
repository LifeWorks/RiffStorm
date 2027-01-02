//! Reading sequence files into k-mer indexes.

use std::collections::HashSet;
use std::io::Read;
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::config::{Format, Params};
use crate::kmer::{for_each_kmer, scan, Interner, PositionIndex, MAX_K};
use crate::{Error, Result};

/// Go's `bufio.Scanner` stops at the first line of this many bytes or more.
const GO_LINE_LIMIT: usize = 64 * 1024;

#[derive(Debug)]
pub struct Contig {
    pub name: String,
    /// Number of usable k-mers.
    pub total: usize,
    /// Every k-th k-mer: the candidates for cloud seeds. `None` if it is not all `ACGT`,
    /// which happens only in the default mode.
    pub seeds: Vec<Option<u64>>,
    /// The sequence in upper case; empty in compat mode.
    pub seq: Vec<u8>,
}

#[derive(Debug)]
pub enum Index {
    Default(Box<GenomeIndex>),
    /// One index per contig, with the original's positions.
    Compat(Vec<PositionIndex<i64>>),
}

/// Positions in the concatenation of all contigs, in file order.
#[derive(Debug)]
pub struct GenomeIndex {
    pub positions: PositionIndex<u32>,
    /// Where each contig starts, followed by the total length.
    pub starts: Vec<u32>,
    /// Numbers of A, C, G and T.
    pub bases: [u64; 4],
    /// `pairs[a][b]` is the number of times that base `b` follows `a`.
    pub pairs: [[u64; 4]; 4],
    /// `pairs` of each piece of `PIECE` positions of each contig.
    pub pieces: Vec<Piece>,
}

/// Length of the pieces of a genome whose composition is counted.
pub const PIECE: usize = 500;

/// A short part of a contig.
#[derive(Debug)]
pub struct Piece {
    /// Position of its first base.
    pub start: u32,
    pub contig: u32,
    /// Numbers of pairs of neighbouring bases that begin in it.
    pub pairs: [[u16; 4]; 4],
}

impl GenomeIndex {
    /// The contig that contains a position.
    pub fn contig(&self, position: u32) -> usize {
        self.starts.partition_point(|&s| s <= position) - 1
    }
}

#[derive(Debug)]
pub struct Genome {
    /// File name without its extension.
    pub name: String,
    pub sequence_length: usize,
    pub contigs: Vec<Contig>,
    pub index: Index,
    /// Problems the original program would have hidden, and input that cannot be used.
    pub warnings: Vec<String>,
}

/// The file name without `.gz` and without its extension.
pub fn genome_name(path: &Path) -> Result<String> {
    let unzipped = match path.extension() {
        Some(e) if e == "gz" => path.with_extension(""),
        _ => path.to_owned(),
    };
    unzipped
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .ok_or_else(|| Error::parse(path, "not a file name"))
}

/// Reads a file, decompressing it if it starts like a gzip file.
fn read_bytes(path: &Path) -> Result<Vec<u8>> {
    let data = std::fs::read(path).map_err(Error::io(path))?;
    if !data.starts_with(&[0x1f, 0x8b]) {
        return Ok(data);
    }
    let mut out = vec![];
    MultiGzDecoder::new(&data[..])
        .read_to_end(&mut out)
        .map_err(Error::io(path))?;
    Ok(out)
}

/// Reads and indexes a genome. Positions are 0-based offsets within each contig.
///
/// Bases may be in either case. K-mers with anything but `ACGT` are left out.
pub fn read(path: &Path, params: &Params) -> Result<Genome> {
    let data = read_bytes(path)?;
    let records = match params.format {
        Format::Fasta => parse_fasta(&data),
        Format::Fastq => parse_fastq(&data),
    }
    .map_err(|message| Error::parse(path, message))?;
    drop(data);
    if records.is_empty() {
        return Err(Error::parse(path, "no sequences"));
    }
    build(path, genome_name(path)?, records, params)
}

/// The genome with every contig reversed but not complemented: the same composition, but no homology.
pub fn reversed(genome: &Genome, params: &Params) -> Genome {
    let reverse = |c: &Contig| Record {
        name: c.name.clone(),
        seq: c.seq.iter().rev().copied().collect(),
    };
    let records = genome.contigs.iter().map(reverse).collect();
    let name = format!("{} reversed", genome.name);
    build(Path::new(&name), name.clone(), records, params)
        .expect("the genome itself has passed all checks")
}

fn build(path: &Path, name: String, records: Vec<Record>, params: &Params) -> Result<Genome> {
    let mut warnings = vec![];
    let mut names = HashSet::new();
    let repeated = records.iter().filter(|r| !names.insert(&r.name)).count();
    if repeated > 0 {
        let message = format!("{repeated} sequences repeat the name of an earlier one");
        // Paired reads often share names; contigs must not, or coordinates are ambiguous.
        match params.format {
            Format::Fasta => return Err(Error::parse(path, message)),
            Format::Fastq => warnings.push(message),
        }
    }
    let length: usize = records.iter().map(|r| r.seq.len()).sum();
    if u32::try_from(length).is_err() {
        return Err(Error::parse(
            path,
            format!("{length} bases; at most {} are supported", u32::MAX),
        ));
    }
    let short = records.iter().filter(|r| r.seq.len() < params.k).count();
    if short > 0 {
        warnings.push(format!("{short} sequences are shorter than k"));
    }
    let mut byte_counts = [0u64; 256];
    for r in &records {
        r.seq.iter().for_each(|&b| byte_counts[b as usize] += 1);
    }
    let bases = b"ACGT".map(|b| byte_counts[b as usize]);
    let mut pairs = [[0u64; 4]; 4];
    let mut pieces: Vec<Piece> = vec![];
    let mut contig_start = 0;
    for (contig, r) in records.iter().enumerate() {
        let first = pieces.len();
        pieces.extend((0..r.seq.len()).step_by(PIECE).map(|at| Piece {
            start: (contig_start + at) as u32,
            contig: contig as u32,
            pairs: [[0; 4]; 4],
        }));
        scan(&r.seq, 2, |offset, code| {
            if let Some(code) = code {
                let (a, b) = ((code >> 2) as usize, (code & 3) as usize);
                pairs[a][b] += 1;
                pieces[first + offset / PIECE].pairs[a][b] += 1;
            }
        });
        contig_start += r.seq.len();
    }
    let other = length as u64 - bases.iter().sum::<u64>();
    if other > 0 {
        warnings.push(format!(
            "{other} of {length} bases are not ACGT; k-mers containing them are not used"
        ));
    }
    // Matches by chance become common, and matching slow, as the length nears 4^k.
    let suitable = |k: usize| length as f64 <= 4f64.powi(k as i32) / 4.0;
    if !suitable(params.k) {
        if let Some(k) = (params.k..=MAX_K).find(|&k| suitable(k)) {
            warnings.push(format!(
                "{length} bases are many for k = {}; consider k = {k}",
                params.k
            ));
        }
    }
    let mut occurrences = Vec::with_capacity(length);
    let mut starts = vec![0];
    let mut contigs = vec![];
    for record in records {
        let start = starts[starts.len() - 1];
        starts.push(start + record.seq.len() as u32);
        contigs.push(add_contig(record, params.k, start, &mut occurrences));
    }
    Ok(Genome {
        name,
        sequence_length: length,
        contigs,
        index: Index::Default(Box::new(GenomeIndex {
            positions: PositionIndex::new(occurrences),
            starts,
            bases,
            pairs,
            pieces,
        })),
        warnings,
    })
}

struct Record {
    name: String,
    /// Upper case.
    seq: Vec<u8>,
}

fn add_contig(record: Record, k: usize, start: u32, occurrences: &mut Vec<(u64, u32)>) -> Contig {
    let mut seeds = Vec::with_capacity(record.seq.len() / k);
    let before = occurrences.len();
    scan(&record.seq, k, |offset, code| {
        if offset.is_multiple_of(k) {
            seeds.push(code);
        }
        if let Some(code) = code {
            occurrences.push((code, start + offset as u32));
        }
    });
    Contig {
        name: record.name,
        total: occurrences.len() - before,
        seeds,
        seq: record.seq,
    }
}

/// The name is the header up to the first white space.
fn record_name(header: &[u8], line: usize) -> std::result::Result<String, String> {
    let header = String::from_utf8_lossy(header);
    match header.split_whitespace().next() {
        Some(name) if !header.starts_with(char::is_whitespace) => Ok(name.to_owned()),
        _ => Err(format!("line {line}: sequence without a name")),
    }
}

fn add_bases(seq: &mut Vec<u8>, line: &[u8], number: usize) -> std::result::Result<(), String> {
    for &b in line {
        if b.is_ascii_alphabetic() || b == b'-' || b == b'*' {
            seq.push(b.to_ascii_uppercase());
        } else if !b.is_ascii_whitespace() {
            return Err(format!(
                "line {number}: unexpected {:?} in a sequence",
                char::from(b)
            ));
        }
    }
    Ok(())
}

fn parse_fasta(data: &[u8]) -> std::result::Result<Vec<Record>, String> {
    let mut records: Vec<Record> = vec![];
    for (i, line) in data.split(|&b| b == b'\n').enumerate() {
        if let Some(header) = line.strip_prefix(b">") {
            records.push(Record {
                name: record_name(header, i + 1)?,
                seq: vec![],
            });
        } else if let Some(record) = records.last_mut() {
            add_bases(&mut record.seq, line, i + 1)?;
        } else if !line.trim_ascii().is_empty() {
            return Err(format!("line {}: expected a line starting with >", i + 1));
        }
    }
    Ok(records)
}

/// Reads records of exactly four lines.
fn parse_fastq(data: &[u8]) -> std::result::Result<Vec<Record>, String> {
    let mut records = vec![];
    let mut lines = data
        .split(|&b| b == b'\n')
        .map(<[u8]>::trim_ascii_end)
        .enumerate();
    while let Some((i, line)) = lines.next() {
        if line.is_empty() {
            continue;
        }
        let number = i + 1;
        let header = line
            .strip_prefix(b"@")
            .ok_or_else(|| format!("line {number}: expected a line starting with @"))?;
        let mut next = || lines.next().map(|l| l.1);
        let (Some(bases), Some(plus), Some(quality)) = (next(), next(), next()) else {
            return Err(format!("line {number}: incomplete record"));
        };
        if !plus.starts_with(b"+") {
            return Err(format!(
                "line {}: expected a line starting with +",
                number + 2
            ));
        }
        if quality.len() != bases.len() {
            return Err(format!(
                "line {}: quality and sequence lengths differ",
                number + 3
            ));
        }
        let mut seq = vec![];
        add_bases(&mut seq, bases, number + 1)?;
        records.push(Record {
            name: record_name(header, number)?,
            seq,
        });
    }
    Ok(records)
}

/// Reads and indexes a genome exactly as Hydroplane does.
pub fn read_compat(path: &Path, params: &Params, interner: &mut Interner) -> Result<Genome> {
    let data = read_bytes(path)?;
    Ok(index_compat(genome_name(path)?, &data, params, interner))
}

#[derive(Default)]
struct Builder {
    name: String,
    total: usize,
    seeds: Vec<Option<u64>>,
    occurrences: Vec<(u64, i64)>,
}

/// Kmerizes line by line, carrying the last k-1 bases over to the next line.
///
/// Reproduced quirks: positions run on across contigs and skip k-1 at each contig start;
/// when a line leaves fewer than k-1 bases, they are carried over twice and positions shift.
fn index_compat(name: String, data: &[u8], params: &Params, interner: &mut Interner) -> Genome {
    let k = params.k;
    let (marker, line_limit) = match params.format {
        Format::Fasta => (b'>', usize::MAX),
        Format::Fastq => (b'@', 1),
    };
    let mut contigs: Vec<Builder> = vec![];
    let mut by_name = std::collections::HashMap::<String, usize>::new();
    let mut warnings = vec![];
    let mut header = String::new();
    let mut carry: Vec<u8> = vec![];
    let mut position = 0i64;
    let mut sequence_length = 0;
    let mut entry_line = 0;

    let body = data.strip_suffix(b"\n").unwrap_or(data);
    for (number, line) in body.split(|&b| b == b'\n').enumerate() {
        if data.is_empty() {
            break;
        }
        if line.len() >= GO_LINE_LIMIT {
            warnings.push(format!(
                "line {} has {} bytes; compat mode ignores it and the rest of the file, as the original does",
                number + 1,
                line.len()
            ));
            break;
        }
        let trimmed = trim(line);
        if line.first() == Some(&marker) {
            header = String::from_utf8_lossy(&trimmed[1..]).into_owned();
            entry_line = 1;
            carry.clear();
            continue;
        }
        if entry_line > line_limit {
            continue;
        }
        entry_line += 1;
        sequence_length += trimmed.len();

        let mut seq = carry.clone();
        seq.extend_from_slice(trimmed);
        let slot = *by_name.entry(header.clone()).or_insert_with(|| {
            contigs.push(Builder {
                name: header.clone(),
                ..Default::default()
            });
            contigs.len() - 1
        });
        let contig = &mut contigs[slot];
        let mut at = position;
        for_each_kmer(&seq, k, interner, |kmer| {
            if contig.total.is_multiple_of(k) {
                contig.seeds.push(Some(kmer));
            }
            contig.occurrences.push((kmer, at));
            contig.total += 1;
            at += 1;
        });
        position += seq.len() as i64 - k as i64 + 1;
        if seq.len() + 1 < k {
            carry.extend_from_slice(&seq);
        } else {
            carry = seq.split_off(seq.len() + 1 - k);
        }
    }
    let (contigs, indexes) = contigs
        .into_iter()
        .map(|b| {
            let contig = Contig {
                name: b.name,
                total: b.total,
                seeds: b.seeds,
                seq: vec![],
            };
            (contig, PositionIndex::new(b.occurrences))
        })
        .unzip();
    Genome {
        name,
        sequence_length,
        contigs,
        index: Index::Compat(indexes),
        warnings,
    }
}

fn trim(mut line: &[u8]) -> &[u8] {
    let space = |b: &u8| matches!(b, b' ' | b'\t'..=b'\r');
    while line.first().is_some_and(space) {
        line = &line[1..];
    }
    while line.last().is_some_and(space) {
        line = &line[..line.len() - 1];
    }
    line
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index(text: &str, k: usize, format: Format) -> Genome {
        let params = Params {
            k,
            format,
            ..Default::default()
        };
        index_compat(
            "g".into(),
            text.as_bytes(),
            &params,
            &mut Interner::default(),
        )
    }

    #[test]
    fn lines_of_a_contig_are_joined() {
        let one = index(">a\nACGTACGGT\n", 4, Format::Fasta);
        let many = index(">a\r\nACGTA\r\n\r\nCGGT", 4, Format::Fasta);
        assert_eq!(one.contigs[0].total, 6);
        assert_eq!(many.contigs[0].total, 6);
        assert_eq!(one.contigs[0].seeds, many.contigs[0].seeds);
        assert_eq!((one.sequence_length, many.sequence_length), (9, 9));
    }

    #[test]
    fn fastq_uses_only_the_line_after_the_header() {
        let g = index(
            "@r1\nACGTA\n+\nIIIII\n@r2\nACGTC\n+\nIIIII\n",
            4,
            Format::Fastq,
        );
        assert_eq!(g.sequence_length, 10);
        assert_eq!(g.contigs.len(), 2);
    }

    #[test]
    fn overlong_line_ends_the_file_with_a_warning() {
        let line = |n| format!(">a\nACGT\n{}\n", "A".repeat(n));
        let ok = index(&line(GO_LINE_LIMIT - 1), 4, Format::Fasta);
        assert!(ok.warnings.is_empty());
        assert_eq!(ok.sequence_length, GO_LINE_LIMIT + 3);
        let cut = index(&line(GO_LINE_LIMIT), 4, Format::Fasta);
        assert_eq!(cut.warnings.len(), 1);
        assert_eq!(cut.sequence_length, 4);
    }

    #[test]
    fn fasta_records() {
        let r = parse_fasta(b"\n>a desc\r\nacg\r\n\r\nTN\n>b\n").unwrap();
        assert_eq!(
            (r[0].name.as_str(), r[0].seq.as_slice()),
            ("a", &b"ACGTN"[..])
        );
        assert_eq!((r[1].name.as_str(), r[1].seq.len()), ("b", 0));
    }

    #[test]
    fn malformed_input_is_an_error() {
        for (text, message) in [
            ("ACGT\n>a\n", "line 1"),
            (">a\nAC@T\n", "line 2"),
            ("> \nACGT\n", "line 1"),
        ] {
            let e = parse_fasta(text.as_bytes()).err().unwrap();
            assert!(e.contains(message), "{e}");
        }
        for (text, message) in [
            ("@a\nACGT\n", "incomplete record"),
            ("@a\nACGT\n+\nIII\n", "line 4"),
            ("@a\nACGT\nACGT\n+\nIIIIIIII\n", "line 3"),
        ] {
            let e = parse_fastq(text.as_bytes()).err().unwrap();
            assert!(e.contains(message), "{e}");
        }
    }

    #[test]
    fn fastq_records() {
        let r = parse_fastq(b"@a 1\nACgt\n+a\n@@@@\n@b\nA\n+\nI").unwrap();
        assert_eq!(
            (r[0].name.as_str(), r[0].seq.as_slice()),
            ("a", &b"ACGT"[..])
        );
        assert_eq!(r[1].name, "b");
    }

    #[test]
    fn empty_file_has_no_contigs() {
        assert!(index("", 4, Format::Fasta).contigs.is_empty());
    }
}
