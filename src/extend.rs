//! Following homology beyond the ends of a block with shorter k-mers.
//!
//! Next to a block, the place of homologous sequence is known up to small indels. Few positions are
//! compared, so much shorter k-mers than those of the index are specific enough.

use crate::io::Contig;
use crate::kmer::scan;
use crate::matching::Strand;
use crate::significance::Significance;

/// Length of the shorter k-mers.
pub const SHORT_K: usize = 8;
/// Bases looked at in one step.
const WINDOW: usize = 1200;
/// Largest change of the diagonal in one step.
pub const BAND: i64 = 100;
/// Matches this close to a diagonal count for it.
const NEAR: i64 = 5;
/// Accepted chance that a step in unrelated sequence succeeds.
const MAX_CHANCE: f64 = 0.001;

const SHIFTS: usize = 2 * BAND as usize + 1;
const WIDTH: usize = 2 * (BAND + NEAR) as usize + 1;

/// The sequences of a contig of the reference and one strand of a contig of the target.
///
/// Positions `y` in the target are those of `chain::Match::at`: on the minus strand they are negative and
/// ascend with the reference.
pub struct Pair<'a> {
    pub reference: &'a Contig,
    pub target: &'a Contig,
    pub strand: Strand,
    pub k: usize,
}

/// Where a step ends.
#[derive(Debug, PartialEq)]
pub struct Step {
    /// Base of the reference up to which there is homology.
    pub edge: usize,
    /// Diagonal, `y - x`, there.
    pub diagonal: i64,
}

impl Pair<'_> {
    /// The target base that belongs to position `y`, on the strand.
    pub fn base(&self, y: i64) -> u8 {
        let at = match self.strand {
            Strand::Plus => y,
            Strand::Minus => self.k as i64 - 1 - y,
        };
        let base = usize::try_from(at)
            .ok()
            .and_then(|i| self.target.seq.get(i));
        match (base, self.strand) {
            (Some(&b), Strand::Plus) => b,
            (Some(b'A'), Strand::Minus) => b'T',
            (Some(b'C'), Strand::Minus) => b'G',
            (Some(b'G'), Strand::Minus) => b'C',
            (Some(b'T'), Strand::Minus) => b'A',
            _ => b'N',
        }
    }

    /// Whether the k-mer at `x` in the reference is also on the diagonal in the target.
    pub fn matches(&self, x: usize, diagonal: i64) -> bool {
        let kmer = &self.reference.seq[x..x + self.k];
        (x as i64 + diagonal..)
            .zip(kmer)
            .all(|(y, &b)| b != b'N' && self.base(y) == b)
    }

    /// Looks for homology in the window next to base `x` of the reference, near a diagonal.
    pub fn step(
        &self,
        x: usize,
        forward: bool,
        diagonal: i64,
        significance: &Significance,
    ) -> Option<Step> {
        let (from, to) = if forward {
            (x, (x + WINDOW).min(self.reference.seq.len()))
        } else {
            (x.saturating_sub(WINDOW), x)
        };
        let mut words = vec![];
        scan(&self.reference.seq[from..to], SHORT_K, |i, code| {
            if let (0, Some(code)) = (i % SHORT_K, code) {
                words.push((i, code));
            }
        });
        // Entry i of `near` is the word at the lowest diagonal in reach and base i of the window.
        let lowest = from as i64 + diagonal - BAND - NEAR;
        let bases: Vec<u8> = (lowest..lowest + (to - from + WIDTH) as i64)
            .map(|y| self.base(y))
            .collect();
        let mut near = vec![None; bases.len()];
        scan(&bases, SHORT_K, |i, code| near[i] = code);

        // For each diagonal, the number of words that match on it or next to it.
        let mut counts = [0usize; SHIFTS];
        let mut found = vec![];
        let mut expected = 0.0;
        for &(i, word) in &words {
            expected += (2 * NEAR + 1) as f64 * significance.modelled(word, SHORT_K);
            let mut next = 0;
            for s in (0..WIDTH).filter(|s| near[i + s] == Some(word)) {
                found.push((i, s));
                // Diagonal d of `counts` takes entries d to d + 2 NEAR.
                let first = s.saturating_sub(2 * NEAR as usize).max(next);
                let last = s.min(SHIFTS - 1);
                for c in &mut counts[first.min(last + 1)..last + 1] {
                    *c += 1;
                }
                next = last + 1;
            }
        }
        let middle = BAND as usize;
        let best =
            (0..SHIFTS).max_by_key(|&s| (counts[s], std::cmp::Reverse(s.abs_diff(middle))))?;
        let tests = SHIFTS as f64 / (2 * NEAR + 1) as f64;
        if tests * poisson_tail(expected, counts[best]) > MAX_CHANCE {
            return None;
        }
        let on_best = found
            .into_iter()
            .filter(|&(_, s)| (best..=best + 2 * NEAR as usize).contains(&s));
        let centre = best + NEAR as usize;
        // The outermost word; of several matches, the closest to the diagonal.
        let (i, s) = on_best.max_by_key(|&(i, s)| {
            let outwards = if forward { i as i64 } else { -(i as i64) };
            (outwards, std::cmp::Reverse(s.abs_diff(centre)))
        })?;
        Some(Step {
            edge: from + if forward { i + SHORT_K } else { i },
            diagonal: diagonal + s as i64 - BAND - NEAR,
        })
    }
}

/// Chance of at least `n` events.
fn poisson_tail(mean: f64, n: usize) -> f64 {
    if n == 0 {
        return 1.0;
    }
    // Summed from the first term, which avoids the rounding of 1 - P(fewer).
    let mut term = (1..=n).fold((-mean).exp(), |t, i| t * mean / i as f64);
    let mut sum = 0.0;
    for i in n + 1.. {
        sum += term;
        term *= mean / i as f64;
        if term <= sum * 1e-12 && i as f64 > mean {
            break;
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poisson_tails() {
        assert!((poisson_tail(2.0, 1) - 0.864_664_716_8).abs() < 1e-9);
        assert!((poisson_tail(0.1, 3) - 1.546_530_702e-4).abs() < 1e-12);
        assert_eq!(poisson_tail(0.0, 1), 0.0);
        assert_eq!(poisson_tail(0.0, 0), 1.0);
    }
}
