//! Reading sequence files into k-mer indexes.

use std::path::Path;

use crate::config::{Format, Params};
use crate::kmer::{for_each_kmer, Interner, PositionIndex};
use crate::{Error, Result};

/// Go's `bufio.Scanner` stops at the first line of this many bytes or more.
const GO_LINE_LIMIT: usize = 64 * 1024;

#[derive(Debug)]
pub struct Contig {
    pub name: String,
    /// Number of k-mers.
    pub total: usize,
    /// Every k-th k-mer: the candidates for cloud seeds.
    pub seeds: Vec<u64>,
    pub index: PositionIndex,
}

#[derive(Debug)]
pub struct Genome {
    /// File name without its extension.
    pub name: String,
    pub sequence_length: usize,
    pub contigs: Vec<Contig>,
    /// Problems the original program would have hidden.
    pub warnings: Vec<String>,
}

pub fn genome_name(path: &Path) -> Result<String> {
    path.file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .ok_or_else(|| Error::parse(path, "not a file name"))
}

/// Reads and indexes a genome exactly as Hydroplane does.
pub fn read_compat(path: &Path, params: &Params, interner: &mut Interner) -> Result<Genome> {
    let data = std::fs::read(path).map_err(Error::io(path))?;
    Ok(index_compat(genome_name(path)?, &data, params, interner))
}

#[derive(Default)]
struct Builder {
    name: String,
    total: usize,
    seeds: Vec<u64>,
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
                contig.seeds.push(kmer);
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
    Genome {
        name,
        sequence_length,
        contigs: contigs
            .into_iter()
            .map(|b| Contig {
                name: b.name,
                total: b.total,
                seeds: b.seeds,
                index: PositionIndex::new(b.occurrences),
            })
            .collect(),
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
    fn empty_file_has_no_contigs() {
        assert!(index("", 4, Format::Fasta).contigs.is_empty());
    }
}
