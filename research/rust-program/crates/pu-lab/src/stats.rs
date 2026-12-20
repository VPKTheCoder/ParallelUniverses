//! Small, allocation-conscious statistics helpers: summaries and a
//! distribution-free permutation p-value.

/// Five-number-ish summary used for injection-recovery intervals.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Summary {
    pub median: f64,
    pub q16: f64,
    pub q84: f64,
}

impl Summary {
    /// Width of the central 68% interval (roughly 1 sigma).
    pub fn width68(&self) -> f64 {
        self.q84 - self.q16
    }
}

/// Median and 16/84 percentiles of an unsorted sample. Sorts in place.
pub fn summarize(mut xs: Vec<f64>) -> Summary {
    assert!(!xs.is_empty(), "cannot summarize an empty sample");
    xs.sort_by(|a, b| a.total_cmp(b));
    Summary {
        median: quantile_sorted(&xs, 0.50),
        q16: quantile_sorted(&xs, 0.16),
        q84: quantile_sorted(&xs, 0.84),
    }
}

/// Linear-interpolation quantile of a sorted slice.
pub fn quantile_sorted(sorted: &[f64], q: f64) -> f64 {
    assert!(!sorted.is_empty());
    let pos = q.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let w = pos - lo as f64;
    sorted[lo] * (1.0 - w) + sorted[hi] * w
}

/// Distribution-free p-value with the standard add-one correction:
/// `(1 + #{null >= observed}) / (1 + n_null)`.
pub fn permutation_p(observed: f64, null: &[f64]) -> f64 {
    let at_least = null.iter().filter(|&&x| x >= observed).count();
    (1.0 + at_least as f64) / (1.0 + null.len() as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantiles_interpolate() {
        let xs = [0.0, 1.0, 2.0, 3.0];
        assert_eq!(quantile_sorted(&xs, 0.0), 0.0);
        assert_eq!(quantile_sorted(&xs, 1.0), 3.0);
        assert_eq!(quantile_sorted(&xs, 0.5), 1.5);
    }

    #[test]
    fn summary_is_order_independent() {
        let a = summarize(vec![5.0, 1.0, 3.0, 2.0, 4.0]);
        let b = summarize(vec![1.0, 2.0, 3.0, 4.0, 5.0]);
        assert_eq!(a, b);
        assert_eq!(a.median, 3.0);
    }

    #[test]
    fn p_value_brackets() {
        let null = [0.1, 0.2, 0.3];
        assert_eq!(permutation_p(0.05, &null), 1.0);
        assert!((permutation_p(0.25, &null) - 2.0 / 4.0).abs() < 1e-12);
        assert!((permutation_p(0.5, &null) - 1.0 / 4.0).abs() < 1e-12);
    }
}
