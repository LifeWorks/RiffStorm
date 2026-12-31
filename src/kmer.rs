//! K-mer encoding and the per-contig position index.

use std::collections::HashMap;

/// Largest supported k: 2 bits per base, with the top bit reserved for interned k-mers.
pub const MAX_K: usize = 31;
const INTERNED: u64 = 1 << 63;

fn encode(base: u8) -> Option<u64> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Assigns ids to k-mers containing anything but `ACGT`.
///
/// Hydroplane compares k-mers as strings, so `N` matches `N` and `a` does not match `A`.
/// Compat mode reproduces that; one interner must be shared by all genomes compared.
#[derive(Debug, Default)]
pub struct Interner(HashMap<Box<[u8]>, u64>);

impl Interner {
    fn id(&mut self, kmer: &[u8]) -> u64 {
        if let Some(&id) = self.0.get(kmer) {
            return id;
        }
        let id = INTERNED | self.0.len() as u64;
        self.0.insert(kmer.into(), id);
        id
    }
}

/// Calls `f` with the id of each k-mer in `seq`, in order.
pub fn for_each_kmer(seq: &[u8], k: usize, interner: &mut Interner, mut f: impl FnMut(u64)) {
    scan(seq, k, |offset, code| {
        f(code.unwrap_or_else(|| interner.id(&seq[offset..offset + k])))
    });
}

/// Calls `f` with the offset and code of each k-mer; the code is `None` unless all bases are `ACGT`.
pub fn scan(seq: &[u8], k: usize, mut f: impl FnMut(usize, Option<u64>)) {
    let mask = (1u64 << (2 * k)) - 1;
    let (mut code, mut valid) = (0u64, 0usize);
    for (i, &base) in seq.iter().enumerate() {
        match encode(base) {
            Some(bits) => {
                code = (code << 2 | bits) & mask;
                valid += 1;
            }
            None => valid = 0,
        }
        if i + 1 >= k {
            f(i + 1 - k, (valid >= k).then_some(code));
        }
    }
}

pub fn reverse_complement(mut code: u64, k: usize) -> u64 {
    let mut out = 0;
    for _ in 0..k {
        out = out << 2 | (3 - (code & 3));
        code >>= 2;
    }
    out
}

/// The bases of an encoded `ACGT` k-mer.
pub fn decode(code: u64, k: usize) -> String {
    (0..k)
        .rev()
        .map(|i| ['A', 'C', 'G', 'T'][(code >> (2 * i) & 3) as usize])
        .collect()
}

/// Maps k-mers to positions using sorted arrays.
#[derive(Debug, Default)]
pub struct PositionIndex {
    /// Distinct k-mers, ascending.
    kmers: Vec<u64>,
    /// `positions[starts[i]..starts[i + 1]]` belong to `kmers[i]`.
    starts: Vec<u32>,
    positions: Vec<i64>,
}

impl PositionIndex {
    /// Positions of one k-mer keep their order in `occurrences`.
    ///
    /// # Panics
    /// If there are more than `u32::MAX` occurrences in one contig.
    pub fn new(mut occurrences: Vec<(u64, i64)>) -> Self {
        assert!(u32::try_from(occurrences.len()).is_ok(), "contig too long");
        occurrences.sort_by_key(|o| o.0);
        let mut index = PositionIndex::default();
        for (i, &(kmer, _)) in occurrences.iter().enumerate() {
            if index.kmers.last() != Some(&kmer) {
                index.kmers.push(kmer);
                index.starts.push(i as u32);
            }
        }
        index.starts.push(occurrences.len() as u32);
        index.positions = occurrences.into_iter().map(|o| o.1).collect();
        index
    }

    pub fn get(&self, kmer: u64) -> &[i64] {
        match self.kmers.binary_search(&kmer) {
            Ok(i) => &self.positions[self.starts[i] as usize..self.starts[i + 1] as usize],
            Err(_) => &[],
        }
    }

    /// Distinct k-mers in ascending order, with their positions.
    pub fn iter(&self) -> impl Iterator<Item = (u64, &[i64])> {
        self.kmers
            .iter()
            .zip(self.starts.windows(2))
            .map(|(&kmer, w)| (kmer, &self.positions[w[0] as usize..w[1] as usize]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ids(seq: &[u8], k: usize, interner: &mut Interner) -> Vec<u64> {
        let mut out = vec![];
        for_each_kmer(seq, k, interner, |id| out.push(id));
        out
    }

    #[test]
    fn encodes_acgt_and_interns_the_rest() {
        let mut interner = Interner::default();
        assert_eq!(ids(b"ACGT", 2, &mut interner), [0b0001, 0b0110, 0b1011]);
        let n = ids(b"ANNNA", 2, &mut interner);
        assert_eq!(n[1], n[2]);
        assert!(n.iter().all(|id| id & INTERNED != 0));
        assert_eq!(ids(b"NN", 2, &mut interner), [n[1]]);
        assert_ne!(ids(b"ac", 2, &mut interner), ids(b"AC", 2, &mut interner));
        assert!(ids(b"A", 2, &mut interner).is_empty());
    }

    #[test]
    fn reverse_complements() {
        let code = |s: &[u8]| ids(s, s.len(), &mut Interner::default())[0];
        assert_eq!(reverse_complement(code(b"AACGT"), 5), code(b"ACGTT"));
        assert_eq!(decode(code(b"AACGT"), 5), "AACGT");
        let long = code(&[b'A'; MAX_K]);
        assert_eq!(reverse_complement(long, MAX_K), code(&[b'T'; MAX_K]));
    }

    #[test]
    fn supports_the_largest_k() {
        let seq = [b'T'; MAX_K];
        assert_eq!(ids(&seq, MAX_K, &mut Interner::default()), [(1 << 62) - 1]);
    }

    #[test]
    fn index_keeps_occurrence_order() {
        let index = PositionIndex::new(vec![(5, 9), (1, 0), (5, 3)]);
        assert_eq!(index.get(5), [9, 3]);
        assert_eq!(index.get(1), [0]);
        assert!(index.get(2).is_empty());
        assert!(PositionIndex::new(vec![]).get(0).is_empty());
    }
}
