//! A short span can sit between every fixed probe on a uniform subdivision.
//! Inspect each side's original knots and the resulting span midpoints in
//! the proposed affine map. Only the existing whole-interval test can accept it.
use gensolid_core::{Error, Result};

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Pass {
    First,
    Uniform,
    Knots,
}

pub(super) fn probe(
    knots: &[f64],
    start: f64,
    end: f64,
    budget: &mut usize,
    mut visit: impl FnMut(f64) -> Result<()>,
) -> Result<()> {
    let first = knots.partition_point(|&k| k <= start);
    let last = knots.partition_point(|&k| k < end);
    if first >= last {
        return Ok(());
    }
    let mut left = start;
    for &right in knots[first..last].iter().chain([&end]) {
        if right > left {
            for t in [left.midpoint(right), right] {
                if t < end {
                    *budget = budget
                        .checked_sub(1)
                        .ok_or_else(|| Error::unimplemented("XT knot probe budget exhausted"))?;
                    visit((t - start) / (end - start))?;
                }
            }
            left = right;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
