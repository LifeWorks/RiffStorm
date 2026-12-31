//! K-mer encoding and the position index.

use std::collections::HashMap;

/// Largest supported k: 2 bits per base, with the top bit reserved for interned k-mers.
pub const MAX_K: usize = 31;
const INTERNED: u64 = 1 << 63;

/// The code of a k-mer, unless it has other bases than `ACGT`.
pub fn encode_kmer(bases: &[u8]) -> Option<u64> {
    let add = |code, &base| Some(code << 2 | encode(base)?);
    bases.iter().try_fold(0, add)
}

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
#[derive(Debug)]
pub struct PositionIndex<P> {
    /// Distinct k-mers, ascending.
    kmers: Vec<u64>,
    /// `positions[starts[i]..starts[i + 1]]` belong to `kmers[i]`.
    starts: Vec<u32>,
    positions: Vec<P>,
    /// K-mers with `kmer >> shift == b` are at `buckets[b]..buckets[b + 1]`.
    buckets: Vec<u32>,
    shift: u32,
}

impl<P: Copy> PositionIndex<P> {
    /// Positions of one k-mer keep their order in `occurrences`.
    ///
    /// # Panics
    /// If there are more than `u32::MAX` occurrences.
    pub fn new(occurrences: Vec<(u64, P)>) -> Self {
        assert!(
            u32::try_from(occurrences.len()).is_ok(),
            "too many k-mers for one index"
        );
        let largest = occurrences.iter().map(|o| o.0).max().unwrap_or(0);
        let bits = u64::BITS - largest.leading_zeros();
        let occurrences = sort_by_kmer(occurrences, bits);

        let mut kmers = vec![];
        let mut starts = vec![];
        for (i, &(kmer, _)) in occurrences.iter().enumerate() {
            if kmers.last() != Some(&kmer) {
                kmers.push(kmer);
                starts.push(i as u32);
            }
        }
        starts.push(occurrences.len() as u32);
        kmers.shrink_to_fit();
        starts.shrink_to_fit();

        // About one k-mer per bucket.
        let shift = bits
            .saturating_sub(kmers.len().max(1).ilog2())
            .min(u64::BITS - 1);
        let mut buckets = vec![0u32; (largest >> shift) as usize + 2];
        for &kmer in &kmers {
            buckets[(kmer >> shift) as usize + 1] += 1;
        }
        for b in 1..buckets.len() {
            buckets[b] += buckets[b - 1];
        }
        PositionIndex {
            kmers,
            starts,
            positions: occurrences.into_iter().map(|o| o.1).collect(),
            buckets,
            shift,
        }
    }

    pub fn get(&self, kmer: u64) -> &[P] {
        let bucket = (kmer >> self.shift) as usize;
        if bucket >= self.buckets.len() - 1 {
            return &[];
        }
        let first = self.buckets[bucket] as usize;
        let last = self.buckets[bucket + 1] as usize;
        match self.kmers[first..last].binary_search(&kmer) {
            Ok(i) => self.at(first + i),
            Err(_) => &[],
        }
    }

    fn at(&self, i: usize) -> &[P] {
        &self.positions[self.starts[i] as usize..self.starts[i + 1] as usize]
    }

    /// Distinct k-mers in ascending order, with their positions.
    pub fn iter(&self) -> impl Iterator<Item = (u64, &[P])> {
        self.kmers.iter().enumerate().map(|(i, &k)| (k, self.at(i)))
    }
}

/// Stable sort by k-mer, all of which have at most `bits` bits.
fn sort_by_kmer<P: Copy>(mut items: Vec<(u64, P)>, bits: u32) -> Vec<(u64, P)> {
    const DIGIT: u32 = 11;
    const RADIX: usize = 1 << DIGIT;
    // Counting is not worth it for few items, or for compat ids that use the top bit.
    if items.len() < 4 * RADIX || bits > 2 * MAX_K as u32 {
        items.sort_by_key(|o| o.0);
        return items;
    }
    let mut other = items.clone();
    for shift in (0..bits).step_by(DIGIT as usize) {
        let digit = |kmer: u64| (kmer >> shift) as usize % RADIX;
        let mut next = [0usize; RADIX];
        for item in &items {
            next[digit(item.0)] += 1;
        }
        let mut sum = 0;
        for n in &mut next {
            sum += std::mem::replace(n, sum);
        }
        for item in &items {
            let slot = &mut next[digit(item.0)];
            other[*slot] = *item;
            *slot += 1;
        }
        std::mem::swap(&mut items, &mut other);
    }
    items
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

    /// Enough items for the radix sort, for several key widths.
    #[test]
    fn large_index_matches_a_map() {
        for bits in [1, 10, 11, 12, 24, 62] {
            let mut x = 7u64;
            let occurrences: Vec<(u64, u32)> = (0..20_000)
                .map(|i| {
                    x = x
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    (x >> (64 - bits), i)
                })
                .collect();
            let mut map = std::collections::BTreeMap::<u64, Vec<u32>>::new();
            for &(kmer, i) in &occurrences {
                map.entry(kmer).or_default().push(i);
            }
            let index = PositionIndex::new(occurrences);
            assert!(index.iter().eq(map.iter().map(|(&k, v)| (k, v.as_slice()))));
            for (&kmer, v) in &map {
                assert_eq!(index.get(kmer), v);
                for missing in [kmer + 1, kmer.wrapping_sub(1)] {
                    assert_eq!(index.get(missing).is_empty(), !map.contains_key(&missing));
                }
            }
        }
    }

    #[test]
    fn index_keeps_occurrence_order() {
        let index = PositionIndex::new(vec![(5, 9), (1, 0), (5, 3)]);
        assert_eq!(index.get(5), [9, 3]);
        assert_eq!(index.get(1), [0]);
        assert!(index.get(2).is_empty());
        assert!(PositionIndex::<i64>::new(vec![]).get(0).is_empty());
        // The id of an ambiguous k-mer uses all 64 bits.
        let index = PositionIndex::new(vec![(INTERNED, 4)]);
        assert_eq!(index.get(INTERNED), [4]);
        assert!(index.get(0).is_empty());
    }
}
