//! One-sided normal fields along a knot, including periodic seams.
//! Work with Bernstein polynomials over each complete boundary span.
//! Test *oriented* agreement, not merely collinearity of the normals.
use super::*;

// Polar form of the local B-spline, with the last r arguments equal
// to the right endpoint. Varying r extracts the span's Bezier net.
pub(super) fn blossom(poles: &[H], k: &[f64], span: usize, ends: [f64; 2], r: usize) -> Result<H> {
    let d = poles.len() - 1;
    let mut q = poles.to_vec();
    for layer in 1..=d {
        let t = I::point(ends[usize::from(layer > d - r)]);
        for j in (layer..=d).rev() {
            let a = I::point(k[span - d + j]);
            let b = I::point(k[span + 1 + j - layer]);
            if t == b {
                continue;
            }
            if t == a {
                q[j] = q[j - 1];
                continue;
            }
            let u = divide(t - a, b - a)?;
            let (x, y) = (q[j - 1], q[j]);
            q[j] = std::array::from_fn(|i| x[i] + (y[i] - x[i]) * u);
        }
    }
    Ok(q[d])
}

fn boundary(net: &Net, g: &Grid<'_>, span: [usize; 2], axis: usize, t: f64) -> Result<Vec<H>> {
    let other = 1 - axis;
    let mut points = Vec::new();
    for j in 0..=net.degree[other] {
        let mut row = Vec::new();
        for i in 0..=net.degree[axis] {
            let [u, v] = if axis == 0 { [i, j] } else { [j, i] };
            row.push(net.poles[u * (net.degree[1] + 1) + v]);
        }
        points.push(blossom(&row, g.knots[axis], span[axis], [t, t], 0)?);
    }
    let k = g.knots[other];
    let i = span[other];
    (0..points.len())
        .map(|j| blossom(&points, k, i, [k[i], k[i + 1]], j))
        .collect()
}

// Keep the binomial factors in the coefficients. Products are then
// ordinary convolutions, and all coefficients of equal index and degree
// have the same strictly positive scaling. Degrees here are at most 32.
fn scaled(mut p: Vec<H>) -> Vec<H> {
    let d = p.len() - 1;
    let mut c = 1u64;
    for (i, x) in p.iter_mut().enumerate() {
        *x = x.map(|q| q * I::point(c as f64));
        c = c * (d - i) as u64 / (i + 1) as u64;
    }
    p
}

// Numerator of a Cartesian derivative when b is a homogeneous
// derivative; also the position difference numerator for two traces.
fn numerator(a: &[H], b: &[H]) -> Vec<V> {
    let mut v = vec![[I::point(0.); 3]; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let z = std::array::from_fn(|k| y[k] * x[3] - x[k] * y[3]);
            v[i + j] = add(v[i + j], z);
        }
    }
    v
}

fn product(a: &[V], b: &[V]) -> Vec<V> {
    let mut v = vec![[I::point(0.); 3]; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            v[i + j] = add(v[i + j], cross(x, y));
        }
    }
    v
}

struct Trace {
    position: Vec<H>,
    normal: Vec<V>,
}

fn trace(g: &Grid<'_>, axis: usize, span: [usize; 2], t: f64, origin: usize) -> Result<Trace> {
    let net = Net::relative(g, span, origin);
    let h = boundary(&net, g, span, axis, t)?;
    let dh = boundary(&net.derivative(axis, g, span)?, g, span, axis, t)?;
    // The omitted factor degree / span_length is positive and the same
    // on both sides. For a sweep the transverse curves are straight.
    let difference = h
        .windows(2)
        .map(|w| std::array::from_fn(|i| w[1][i] - w[0][i]))
        .collect();
    let position = scaled(h);
    let tangent = match g.sweep {
        Some(v) => vec![[v.x, v.y, v.z].map(I::point)],
        None => numerator(&position, &scaled(difference)),
    };
    let normal = product(&numerator(&position, &scaled(dh)), &tangent);
    Ok(Trace { position, normal })
}

fn agree(a: Trace, b: Trace, seam: bool, distance: f64, p: &Precision) -> Result<()> {
    let half = I::point(p.solver()) * I::point(0.5);
    if seam {
        let gap = numerator(&a.position, &b.position);
        let mut weight = vec![I::point(0.); gap.len()];
        for (i, x) in a.position.iter().enumerate() {
            for (j, y) in b.position.iter().enumerate() {
                weight[i + j] = weight[i + j] + x[3] * y[3];
            }
        }
        for (w, v) in weight.into_iter().zip(gap) {
            if !positive(w * half - norm(v)) {
                return Err(unsupported());
            }
        }
    }
    // Bernstein bases are nonnegative. The coefficientwise cone bound
    // thus bounds |A x B| / (A . B) = tan(angle) everywhere, with a
    // positive dot product. This also bounds the unit-normal difference.
    let c = product(&a.normal, &b.normal);
    let mut d = vec![I::point(0.); c.len()];
    for (i, &x) in a.normal.iter().enumerate() {
        for (j, &y) in b.normal.iter().enumerate() {
            d[i + j] = d[i + j] + dot(x, y);
        }
    }
    let valid = |&[x, y, z, dot]: &H| {
        let s = norm([x, y, z]);
        positive(dot)
            && positive(I::point(p.angular()) * dot - s)
            && positive(half * dot - I::point(distance.abs()) * s)
    };
    let degree = c.len() - 1;
    let mut poles: Vec<_> = d
        .into_iter()
        .zip(c)
        .map(|(dot, [x, y, z])| [x, y, z, dot])
        .collect();
    if poles.iter().all(valid) {
        return Ok(());
    }
    // A mixed coefficient is not necessarily attained. Undo the
    // binomial scaling before refining the joint cone by de Casteljau.
    let mut inv = I::point(1.);
    for (i, h) in poles.iter_mut().enumerate() {
        if i != 0 {
            inv = divide(inv * I::point(i as f64), I::point((degree + 1 - i) as f64))?;
        }
        *h = h.map(|x| x * inv);
    }
    let mut pending = vec![(
        Net {
            degree: [degree, 0],
            poles,
        },
        0,
    )];
    while let Some((net, depth)) = pending.pop() {
        if net.poles.iter().all(valid) {
            continue;
        }
        if depth >= 8 || !valid(&net.poles[0]) || !valid(&net.poles[degree]) {
            return Err(unsupported());
        }
        let (a, b) = net.split(0);
        pending.push((a, depth + 1));
        pending.push((b, depth + 1));
    }
    Ok(())
}

pub(super) fn prove(g: &Grid<'_>, distance: f64, p: &Precision) -> Result<()> {
    if g.degree.into_iter().any(|d| d > 32) {
        return Err(unsupported());
    }
    let mut budget = 65536usize;
    for axis in 0..2 {
        let d = g.degree[axis];
        if d == 0 {
            continue;
        }
        let k = g.knots[axis];
        let mut compare = |left: usize, right: usize, seam: bool| -> Result<()> {
            let o = 1 - axis;
            for j in g.degree[o]..g.n[o] {
                if g.knots[o][j] >= g.knots[o][j + 1] {
                    continue;
                }
                budget = budget.checked_sub(1).ok_or_else(unsupported)?;
                let span = |i| if axis == 0 { [i, j] } else { [j, i] };
                let [u, v] = span(right);
                let origin = (u - g.degree[0]) * g.n[1] + v - g.degree[1];
                let a = trace(g, axis, span(left), k[left + 1], origin)?;
                let b = trace(g, axis, span(right), k[right], origin)?;
                agree(a, b, seam, distance, p)?;
            }
            Ok(())
        };
        let mut spans = (d..g.n[axis]).filter(|&i| k[i] < k[i + 1]);
        let first = spans.next().ok_or_else(unsupported)?;
        let mut last = first;
        for i in spans {
            // Higher multiplicity would permit a positional break.
            // At multiplicity d the position is shared but G1 needs proof.
            if k[i - d] >= k[i] {
                return Err(unsupported());
            }
            if k[i - d + 1] >= k[i] {
                compare(last, i, false)?;
            }
            last = i;
        }
        if g.periodic[axis] {
            compare(last, first, true)?;
        }
    }
    Ok(())
}
