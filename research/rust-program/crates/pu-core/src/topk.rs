//! Bounded top-K selection.
//!
//! The heap holds at most K entries, so ranking 1000 (or 10^9) results costs
//! `O(K)` memory. Scores are non-negative finite `f32`; their IEEE-754 bit
//! patterns are monotone in that range, so the key can be a `u32` and the
//! whole entry is 8 bytes with `Eq`/`Ord` and no float comparison pitfalls.

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

/// A compact `(score bits, theory id)` pair.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ranked {
    pub key: u32,
    pub id: u16,
}

impl Ranked {
    pub fn new(id: u16, score: f32) -> Self {
        let key = if score.is_finite() && score >= 0.0 {
            score.to_bits()
        } else {
            0
        };
        Self { key, id }
    }

    pub fn score(self) -> f32 {
        f32::from_bits(self.key)
    }
}

impl Ord for Ranked {
    fn cmp(&self, other: &Self) -> Ordering {
        // Higher score is better; on a tie, lower id is better.
        self.key
            .cmp(&other.key)
            .then_with(|| other.id.cmp(&self.id))
    }
}

impl PartialOrd for Ranked {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Fixed-capacity "best K so far" accumulator.
pub struct TopK {
    cap: usize,
    heap: BinaryHeap<Reverse<Ranked>>,
}

impl TopK {
    pub fn new(cap: usize) -> Self {
        Self {
            cap,
            heap: BinaryHeap::with_capacity(cap),
        }
    }

    pub fn push(&mut self, id: u16, score: f32) {
        if self.cap == 0 {
            return;
        }
        let item = Ranked::new(id, score);
        if self.heap.len() < self.cap {
            self.heap.push(Reverse(item));
        } else if let Some(&Reverse(worst)) = self.heap.peek() {
            if item > worst {
                self.heap.pop();
                self.heap.push(Reverse(item));
            }
        }
    }

    pub fn len(&self) -> usize {
        self.heap.len()
    }

    pub fn is_empty(&self) -> bool {
        self.heap.is_empty()
    }

    pub fn cap(&self) -> usize {
        self.cap
    }

    /// Best first: score descending, id ascending on ties.
    pub fn into_sorted(self) -> Vec<Ranked> {
        let mut items: Vec<Ranked> = self.heap.into_iter().map(|Reverse(r)| r).collect();
        items.sort_unstable_by(|a, b| b.cmp(a));
        items
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference(items: &[(u16, f32)], k: usize) -> Vec<(u16, f32)> {
        let mut v = items.to_vec();
        v.sort_by(|a, b| {
            b.1.partial_cmp(&a.1)
                .unwrap_or(Ordering::Equal)
                .then_with(|| a.0.cmp(&b.0))
        });
        v.truncate(k);
        v
    }

    #[test]
    fn matches_full_sort() {
        let mut items = Vec::new();
        for i in 0..1000u16 {
            // Deterministic pseudo-random scores, including exact ties.
            let s = (((i as u32).wrapping_mul(2_654_435_761) % 977) as f32) / 977.0;
            items.push((i, s));
        }
        for k in [0usize, 1, 7, 16, 64, 1000, 1200] {
            let mut top = TopK::new(k);
            for &(id, s) in &items {
                top.push(id, s);
            }
            let got: Vec<(u16, f32)> = top
                .into_sorted()
                .into_iter()
                .map(|r| (r.id, r.score()))
                .collect();
            let want = reference(&items, k);
            assert_eq!(got, want, "k={k}");
        }
    }

    #[test]
    fn result_is_independent_of_insertion_order() {
        let items: Vec<(u16, f32)> = (0..500)
            .map(|i| (i, ((i as f32) * 0.37).sin().abs()))
            .collect();
        let reference = {
            let mut top = TopK::new(17);
            for &(id, s) in &items {
                top.push(id, s);
            }
            top.into_sorted()
        };
        for shift in [1usize, 7, 123, 499] {
            let mut top = TopK::new(17);
            for j in 0..items.len() {
                let (id, s) = items[(j + shift) % items.len()];
                top.push(id, s);
            }
            assert_eq!(top.into_sorted(), reference, "shift={shift}");
        }
    }

    #[test]
    fn tie_goes_to_lower_id() {
        let mut top = TopK::new(2);
        top.push(9, 0.5);
        top.push(3, 0.5);
        top.push(7, 0.5);
        let got: Vec<u16> = top.into_sorted().into_iter().map(|r| r.id).collect();
        assert_eq!(got, vec![3, 7]);
    }

    #[test]
    fn ranked_is_8_bytes() {
        assert_eq!(core::mem::size_of::<Ranked>(), 8);
    }
}
