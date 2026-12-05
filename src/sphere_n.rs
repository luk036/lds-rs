//! Generates points on n-dimensional spheres.
//!
//! # Algorithm Overview
//!
//! ```text
//!          VdCorput Sequence
//!                 |
//!                 v
//!   [0,1] ------------------> [0,π] -----> Sphere(n)
//!                    Mapping      Interpolation
//! ```
//!
//! This module implements sphere generators for arbitrary dimensions using
//! low-discrepancy sequences.

use crate::{Sphere, VdCorput};
use std::sync::{Arc, LazyLock, Mutex};

pub use std::f64::consts::PI;

/// Number of interpolation points in the sphere mapping tables.
pub const TABLE_SIZE: usize = 300;

/// Half of π.
pub const HALF_PI: f64 = PI / 2.0;

/// Simple implementation of `numpy.linspace`.
///
/// Returns `num` evenly spaced values over the inclusive interval
/// `[start, stop]`. A single point yields `[start]`.
pub fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    if num == 1 {
        return vec![start];
    }
    let step = (stop - start) / (num as f64 - 1.0);
    (0..num).map(|i| start + i as f64 * step).collect()
}

/// Simple implementation of `numpy.interp` for one-dimensional data.
///
/// Values outside the range of `xp` are clamped to the first/last `yp`
/// value, matching the C++ `simple_interp` helper.
///
/// # Panics
///
/// Panics when `xp` or `yp` is empty or their lengths differ.
pub fn simple_interp(x: f64, xp: &[f64], yp: &[f64]) -> f64 {
    assert!(
        !xp.is_empty() && xp.len() == yp.len(),
        "x_points and y_points must be non-empty and same size"
    );
    if x <= xp[0] {
        return yp[0];
    }
    if x >= xp[xp.len() - 1] {
        return yp[yp.len() - 1];
    }

    // Binary search for the interval (O(log n) instead of O(n) linear scan)
    let i = match xp.binary_search_by(|&v| v.partial_cmp(&x).unwrap()) {
        Ok(i) => i,
        Err(i) => i - 1,
    };

    // Linear interpolation
    let t = (x - xp[i]) / (xp[i + 1] - xp[i]);
    yp[i] + t * (yp[i + 1] - yp[i])
}

/// Precomputed angle table `X = linspace(0, PI, TABLE_SIZE)`.
pub static X: LazyLock<Vec<f64>> = LazyLock::new(|| linspace(0.0, PI, TABLE_SIZE));

/// Precomputed table of `-cos(X)` values.
pub static NEG_COSINE: LazyLock<Vec<f64>> = LazyLock::new(|| X.iter().map(|&x| -x.cos()).collect());

/// Precomputed table of `sin(X)` values.
pub static SINE: LazyLock<Vec<f64>> = LazyLock::new(|| X.iter().map(|&x| x.sin()).collect());

/// Precomputed table of `(X + NEG_COSINE * SINE) / 2` values.
pub static F2: LazyLock<Vec<f64>> = LazyLock::new(|| {
    X.iter()
        .zip(NEG_COSINE.iter())
        .zip(SINE.iter())
        .map(|((&x, &neg_cosine), &sine)| (x + neg_cosine * sine) / 2.0)
        .collect()
});

/// Accessors for the precomputed tables used by the sphere generators.
struct SphereTables;

impl SphereTables {
    fn get(
        &self,
    ) -> (
        &'static [f64],
        &'static [f64],
        &'static [f64],
        &'static [f64],
        f64,
    ) {
        (
            X.as_slice(),
            NEG_COSINE.as_slice(),
            SINE.as_slice(),
            F2.as_slice(),
            HALF_PI,
        )
    }
}

/// Thread-safe access to the sphere mapping tables.
static SPHERE_TABLES: SphereTables = SphereTables;

const TP_CACHE_MAX: usize = 64;

/// Shared cached reference-counted tp tables (bounded to prevent unbounded growth).
fn tp_cache_get(n: usize) -> Arc<[f64]> {
    static TP_CACHE: LazyLock<Mutex<Vec<Arc<[f64]>>>> = LazyLock::new(|| Mutex::new(Vec::new()));

    let mut cache = TP_CACHE.lock().unwrap();

    while cache.len() <= n && cache.len() < TP_CACHE_MAX {
        let new_n = cache.len();
        let x = X.as_slice();
        let neg_cosine = NEG_COSINE.as_slice();
        let sine = SINE.as_slice();

        let tp: Arc<[f64]> = if new_n == 0 {
            Arc::from(x)
        } else if new_n == 1 {
            Arc::from(neg_cosine)
        } else {
            let tp_minus2 = &cache[new_n - 2];
            let v: Vec<f64> = x
                .iter()
                .enumerate()
                .map(|(i, _xi)| {
                    ((new_n - 1) as f64 * tp_minus2[i]
                        + neg_cosine[i] * sine[i].powi((new_n - 1) as i32))
                        / new_n as f64
                })
                .collect();
            Arc::from(v.into_boxed_slice())
        };
        cache.push(tp);
    }

    if n < cache.len() {
        cache[n].clone()
    } else {
        compute_tp_arc(n)
    }
}

/// Compute tp(n) from scratch without using the cache (slow path for n >= TP_CACHE_MAX).
///
/// Tp(n) depends only on Tp(n-2), so we iterate by step 2 from the
/// appropriate parity base case (Tp(0)=X for even n, Tp(1)=neg_cosine for odd).
fn compute_tp_arc(n: usize) -> Arc<[f64]> {
    if n == 0 {
        return Arc::from(X.as_slice());
    }
    if n == 1 {
        return Arc::from(NEG_COSINE.as_slice());
    }

    let x = X.as_slice();
    let neg_cosine = NEG_COSINE.as_slice();
    let sine = SINE.as_slice();

    let even = n % 2 == 0;
    let mut prev: Vec<f64> = if even {
        x.to_vec()
    } else {
        neg_cosine.to_vec()
    };
    let start: usize = if even { 2 } else { 3 };

    for k in (start..=n).step_by(2) {
        let tp_k: Vec<f64> = x
            .iter()
            .enumerate()
            .map(|(i, _xi)| {
                ((k - 1) as f64 * prev[i] + neg_cosine[i] * sine[i].powi((k - 1) as i32)) / k as f64
            })
            .collect();
        if k == n {
            return Arc::from(tp_k.into_boxed_slice());
        }
        prev = tp_k;
    }
    unreachable!()
}

/// Compute the `Tp(n)` recurrence table used for sphere mapping.
///
/// This is the public equivalent of the C++ `ldsgen::get_tp` helper. The
/// result always has [`TABLE_SIZE`] entries.
///
/// # Arguments
///
/// * `n` - The recurrence index.
pub fn get_tp(n: usize) -> Vec<f64> {
    tp_cache_get(n).to_vec()
}

/// Base trait for sphere generators
///
/// This trait defines the common interface for all sphere sequence generators.
/// Implementors must be thread-safe (`Send + Sync`).
pub trait SphereGen: Send + Sync {
    /// Generates and returns the next point on the n-sphere
    ///
    /// Returns a vector of f64 values representing coordinates on the sphere.
    /// The dimension of the output depends on the specific implementation.
    fn pop(&mut self) -> Vec<f64>;

    /// Reseeds the generator with a new seed
    ///
    /// # Arguments
    ///
    /// * `seed` - The seed value that determines the starting point of the sequence
    fn reseed(&mut self, seed: u64);

    /// Number of coordinates in each generated point.
    fn dim(&self) -> usize;

    /// Generates `n` points into a row-major buffer of size at least `n * dim()`.
    ///
    /// # Panics
    ///
    /// Panics when `out` is shorter than `n * dim()`, mirroring the C++
    /// `pop_batch(n, span)` contract.
    fn pop_batch_into(&mut self, n: usize, out: &mut [f64]) {
        let d = self.dim();
        assert!(
            out.len() >= n * d,
            "pop_batch_into: output buffer too small"
        );
        for i in 0..n {
            let point = self.pop();
            debug_assert_eq!(point.len(), d);
            out[i * d..(i + 1) * d].copy_from_slice(&point);
        }
    }

    /// Generates `n` points into a freshly allocated row-major buffer.
    ///
    /// The returned vector has `n * dim()` elements; point `i` occupies
    /// `out[i * dim()..(i + 1) * dim()]`.
    fn pop_batch(&mut self, n: usize) -> Vec<f64> {
        let mut out = vec![0.0; n * self.dim()];
        self.pop_batch_into(n, &mut out);
        out
    }
}

impl SphereGen for Sphere {
    #[inline]
    fn pop(&mut self) -> Vec<f64> {
        Sphere::pop(self).to_vec()
    }

    #[inline]
    fn reseed(&mut self, seed: u64) {
        Sphere::reseed(self, seed);
    }

    #[inline]
    fn dim(&self) -> usize {
        3
    }

    fn pop_batch_into(&mut self, n: usize, out: &mut [f64]) {
        assert!(
            out.len() >= n * 3,
            "Sphere::pop_batch_into: output buffer too small"
        );
        for i in 0..n {
            let point = Sphere::pop(self);
            out[i * 3..(i + 1) * 3].copy_from_slice(&point);
        }
    }
}

/// Adapter exposing [`Sphere`] through the [`SphereGen`] interface.
///
/// This mirrors the C++ `SphereWrapper` class and always produces
/// three-dimensional points.
///
/// # Examples
///
/// ```
/// use lds_rs::sphere_n::{SphereGen, SphereWrapper};
/// let mut sgen = SphereWrapper::new(&[2, 3]);
/// sgen.reseed(0);
/// let point = sgen.pop();
/// assert_eq!(point.len(), 3);
/// assert_eq!(sgen.dim(), 3);
/// ```
pub struct SphereWrapper {
    sphere: Sphere,
}

impl SphereWrapper {
    /// Creates a new wrapper around a [`Sphere`] generator.
    ///
    /// # Arguments
    ///
    /// * `base` - At least two bases; the first two are used for the sphere
    ///   generator.
    pub fn new(base: &[u64]) -> Self {
        assert!(base.len() >= 2, "SphereWrapper requires at least 2 bases");
        Self {
            sphere: Sphere::new([base[0], base[1]]),
        }
    }
}

impl SphereGen for SphereWrapper {
    #[inline]
    fn pop(&mut self) -> Vec<f64> {
        Sphere::pop(&mut self.sphere).to_vec()
    }

    #[inline]
    fn reseed(&mut self, seed: u64) {
        Sphere::reseed(&mut self.sphere, seed);
    }

    #[inline]
    fn dim(&self) -> usize {
        3
    }

    fn pop_batch_into(&mut self, n: usize, out: &mut [f64]) {
        assert!(
            out.len() >= n * 3,
            "SphereWrapper::pop_batch_into: output buffer too small"
        );
        for i in 0..n {
            let point = Sphere::pop(&mut self.sphere);
            out[i * 3..(i + 1) * 3].copy_from_slice(&point);
        }
    }
}

/// 3-Sphere sequence generator
///
/// # Examples
///
/// ```
/// use lds_rs::sphere_n::{Sphere3, SphereGen};
/// let mut sgen = Sphere3::new(&[2, 3, 5]);
/// sgen.reseed(0);
/// let point = sgen.pop();
/// assert_eq!(point.len(), 4);
/// ```
pub struct Sphere3 {
    vdc: VdCorput,
    sphere2: Sphere,
}

impl Sphere3 {
    /// Dimension of every generated point (always 4).
    #[inline]
    pub const fn dim() -> usize {
        4
    }

    /// Creates a new 3-Sphere generator
    ///
    /// # Arguments
    ///
    /// * `base` - Array of 3 integers used as bases for the sequence
    pub fn new(base: &[u64]) -> Self {
        assert!(base.len() >= 3, "Sphere3 requires at least 3 bases");
        Self {
            vdc: VdCorput::new(base[0]),
            sphere2: Sphere::new([base[1], base[2]]),
        }
    }

    /// Generates the next point as a fixed-size array (no heap allocation).
    ///
    /// The point lies on the unit 3-sphere $$ S^3 $$ using the
    /// covariance-mapping technique:
    ///
    /// $$ \theta = \frac{\pi}{2} v, \quad \chi = F_2^{-1}(\theta), \quad (\sin\chi \cdot \mathbf{s},\; \cos\chi) $$
    ///
    /// where $$ \mathbf{s} \in S^2 $$ is a uniform point on the 2-sphere
    /// and $$ F_2(\chi) $$ is the marginal CDF for dimension 2.
    pub fn pop_array(&mut self) -> [f64; 4] {
        let tables = SPHERE_TABLES.get();
        let ti = tables.4 * self.vdc.pop();
        let xi = simple_interp(ti, tables.3, tables.0);
        let (sinxi, cosxi) = xi.sin_cos();

        let point = self.sphere2.pop();
        [sinxi * point[0], sinxi * point[1], sinxi * point[2], cosxi]
    }

    /// Returns the current index (number of points generated so far)
    #[inline]
    pub fn get_index(&self) -> u64 {
        self.vdc.get_index()
    }

    /// Advances the sequence by `n` points without computing them
    ///
    /// # Arguments
    ///
    /// * `n` - The number of points to advance
    pub fn advance(&self, n: u64) {
        self.vdc.advance(n);
        self.sphere2.advance(n);
    }
}

impl SphereGen for Sphere3 {
    #[inline]
    fn pop(&mut self) -> Vec<f64> {
        self.pop_array().to_vec()
    }

    fn reseed(&mut self, seed: u64) {
        self.vdc.reseed(seed);
        self.sphere2.reseed(seed);
    }

    #[inline]
    fn dim(&self) -> usize {
        Self::dim()
    }

    fn pop_batch_into(&mut self, n: usize, out: &mut [f64]) {
        const D: usize = 4;
        assert!(
            out.len() >= n * D,
            "Sphere3::pop_batch_into: output buffer too small"
        );
        for i in 0..n {
            out[i * D..(i + 1) * D].copy_from_slice(&self.pop_array());
        }
    }
}

/// Sphere-N sequence generator for arbitrary dimensions
///
/// # Examples
///
/// ```
/// use lds_rs::sphere_n::{SphereN, SphereGen};
/// let mut sgen = SphereN::new(&[2, 3, 5, 7]);
/// sgen.reseed(0);
/// let point = sgen.pop();
/// assert_eq!(point.len(), 5); // 4 bases produce 5D point
/// ```
pub struct SphereN {
    vdc: VdCorput,
    s_gen: Box<dyn SphereGen>,
    n: usize,
    tp: Arc<[f64]>,
    tp_start: f64,
    range: f64,
}

impl SphereN {
    /// Creates a new n-sphere generator
    ///
    /// # Arguments
    ///
    /// * `base` - Array of integers used as bases for the sequence
    ///   Length must be at least 3 (produces n+1 dimensional sphere)
    pub fn new(base: &[u64]) -> Self {
        let n = base.len() - 1;
        assert!(n >= 2, "SphereN requires at least 3 bases (n >= 2)");

        let vdc = VdCorput::new(base[0]);

        let s_gen: Box<dyn SphereGen> = if n == 2 {
            Box::new(Sphere::new([base[1], base[2]]))
        } else {
            Box::new(SphereN::new(&base[1..]))
        };

        let tp = tp_cache_get(n);
        let tp_start = tp[0];
        let range = tp[tp.len() - 1] - tp_start;

        Self {
            vdc,
            s_gen,
            n,
            tp,
            tp_start,
            range,
        }
    }
}

impl SphereGen for SphereN {
    /// Next point uniformly distributed on $$ S^{n-1} $$.
    ///
    /// $$ \theta = v \in \[0,1\], \quad \chi = T_n^{-1}(\theta), \quad (\sin\chi \cdot \mathbf{s}_{n-2},\; \cos\chi) $$
    ///
    /// where $$ \mathbf{s}_{n-2} \in S^{n-2} $$ is generated recursively.
    fn pop(&mut self) -> Vec<f64> {
        if self.n == 2 {
            let tables = SPHERE_TABLES.get();
            let ti = tables.4 * self.vdc.pop(); // map to [t0, tm-1]
            let xi = simple_interp(ti, tables.3, tables.0);
            let cosxi = xi.cos();
            let sinxi = xi.sin();

            let sphere_point = self.s_gen.pop();
            let mut result = Vec::with_capacity(sphere_point.len() + 1);
            for &s in &sphere_point {
                result.push(sinxi * s);
            }
            result.push(cosxi);
            return result;
        }

        let vd = self.vdc.pop();
        let ti = self.tp_start + self.range * vd; // map to [t0, tm-1]
        let xi = simple_interp(ti, &self.tp, X.as_slice());
        let sinphi = xi.sin();

        let sphere_point = self.s_gen.pop();
        let mut result = Vec::with_capacity(sphere_point.len() + 1);
        for &s in &sphere_point {
            result.push(s * sinphi);
        }
        result.push(xi.cos());
        result
    }

    fn reseed(&mut self, seed: u64) {
        self.vdc.reseed(seed);
        self.s_gen.reseed(seed);
    }

    #[inline]
    fn dim(&self) -> usize {
        self.n + 2
    }

    fn pop_batch_into(&mut self, n: usize, out: &mut [f64]) {
        let d = self.dim();
        assert!(
            out.len() >= n * d,
            "SphereN::pop_batch_into: output buffer too small"
        );

        let child_dim = d - 1;
        let mut child = vec![0.0; n * child_dim];
        self.s_gen.pop_batch_into(n, &mut child);

        let tables = SPHERE_TABLES.get();
        for i in 0..n {
            let vd = self.vdc.pop();
            let xi = if self.n == 2 {
                simple_interp(tables.4 * vd, tables.3, tables.0)
            } else {
                simple_interp(self.tp_start + self.range * vd, &self.tp, tables.0)
            };
            let (sinxi, cosxi) = xi.sin_cos();

            let row = &mut out[i * d..(i + 1) * d];
            let child_row = &child[i * child_dim..(i + 1) * child_dim];
            for j in 0..child_dim {
                row[j] = child_row[j] * sinxi;
            }
            row[child_dim] = cosxi;
        }
    }
}

impl SphereN {
    /// Returns the current index (number of points generated so far)
    #[inline]
    pub fn get_index(&self) -> u64 {
        self.vdc.get_index()
    }

    /// Advances the sequence by `n` points without computing them
    ///
    /// # Arguments
    ///
    /// * `n` - The number of points to advance
    #[inline]
    pub fn advance(&self, n: u64) {
        self.vdc.advance(n);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn test_linspace() {
        let result = linspace(0.0, 1.0, 5);
        let expected = [0.0, 0.25, 0.5, 0.75, 1.0];
        assert_eq!(result.len(), 5);
        for i in 0..5 {
            assert_relative_eq!(result[i], expected[i], epsilon = 1e-10);
        }

        let result = linspace(0.0, 1.0, 1);
        assert_eq!(result, vec![0.0]);

        let result = linspace(-1.0, 1.0, 3);
        let expected = [-1.0, 0.0, 1.0];
        for i in 0..3 {
            assert_relative_eq!(result[i], expected[i], epsilon = 1e-10);
        }
    }

    #[test]
    fn test_simple_interp() {
        let xp = vec![0.0, 1.0, 2.0, 3.0];
        let yp = vec![0.0, 2.0, 4.0, 6.0]; // Linear function y = 2x

        let result = simple_interp(0.5, &xp, &yp);
        assert_relative_eq!(result, 1.0, epsilon = 1e-10);

        let result = simple_interp(1.5, &xp, &yp);
        assert_relative_eq!(result, 3.0, epsilon = 1e-10);

        let result = simple_interp(-0.5, &xp, &yp);
        assert_relative_eq!(result, 0.0, epsilon = 1e-10);

        let result = simple_interp(3.5, &xp, &yp);
        assert_relative_eq!(result, 6.0, epsilon = 1e-10);

        let result = simple_interp(2.0, &xp, &yp);
        assert_relative_eq!(result, 4.0, epsilon = 1e-10);
    }

    #[test]
    fn test_get_tp() {
        let tp0 = tp_cache_get(0);
        assert_eq!(tp0.len(), 300);
        assert_relative_eq!(tp0[0], 0.0, epsilon = 1e-10);
        assert_relative_eq!(tp0[tp0.len() - 1], PI, epsilon = 1e-10);

        let tp1 = tp_cache_get(1);
        assert_eq!(tp1.len(), 300);
        assert_relative_eq!(tp1[0], -0.0f64.cos(), epsilon = 1e-10);
        assert_relative_eq!(tp1[tp1.len() - 1], -PI.cos(), epsilon = 1e-10);

        let tp2 = tp_cache_get(2);
        assert_eq!(tp2.len(), 300);
    }

    #[test]
    fn test_sphere3_basic() {
        let mut sgen = Sphere3::new(&[2, 3, 5]);
        sgen.reseed(0);

        let point = sgen.pop();
        assert_eq!(point.len(), 4);

        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);

        for &coord in &point {
            assert!((-1.0..=1.0).contains(&coord));
        }
    }

    #[test]
    fn test_sphere3_consistency() {
        let bases = vec![vec![2, 3, 5], vec![2, 5, 3], vec![3, 2, 7]];

        for base in bases {
            let mut sgen = Sphere3::new(&base);
            sgen.reseed(0);

            let points: Vec<_> = (0..5).map(|_| sgen.pop()).collect();

            for point in points.iter() {
                let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
                assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);

                for &coord in point {
                    assert!((-1.0..=1.0).contains(&coord));
                }
            }
        }
    }

    #[test]
    fn test_sphere3_reseed() {
        let mut sgen = Sphere3::new(&[2, 3, 5]);

        sgen.reseed(0);
        let seq1: Vec<_> = (0..3).map(|_| sgen.pop()).collect();

        sgen.reseed(0);
        let seq2: Vec<_> = (0..3).map(|_| sgen.pop()).collect();

        for i in 0..3 {
            for j in 0..4 {
                assert_relative_eq!(seq1[i][j], seq2[i][j], epsilon = 1e-10);
            }
        }

        sgen.reseed(1);
        let seq3: Vec<_> = (0..3).map(|_| sgen.pop()).collect();

        let mut different = false;
        for i in 0..3 {
            for j in 0..4 {
                if (seq1[i][j] - seq3[i][j]).abs() > 1e-10 {
                    different = true;
                    break;
                }
            }
            if different {
                break;
            }
        }
        assert!(
            different,
            "Sequences with different seeds should be different"
        );
    }

    #[test]
    fn test_spheren_basic() {
        let mut sgen = SphereN::new(&[2, 3, 5, 7]);
        sgen.reseed(0);

        let point = sgen.pop();
        assert_eq!(point.len(), 5);

        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
    }

    #[test]
    fn test_spheren_higher_dimensions() {
        let mut sgen = SphereN::new(&[2, 3, 5, 7, 11]);
        sgen.reseed(0);

        let point = sgen.pop();
        assert_eq!(point.len(), 6);

        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
    }

    #[test]
    fn test_spheren_reseed() {
        let mut sgen = SphereN::new(&[2, 3, 5, 7]);

        sgen.reseed(0);
        let seq1: Vec<_> = (0..3).map(|_| sgen.pop()).collect();

        sgen.reseed(0);
        let seq2: Vec<_> = (0..3).map(|_| sgen.pop()).collect();

        for i in 0..3 {
            for j in 0..5 {
                assert_relative_eq!(seq1[i][j], seq2[i][j], epsilon = 1e-10);
            }
        }
    }

    #[test]
    fn test_comparison_with_python() {
        // Expected values from Python doctest examples
        let expected_sphere3 = [
            0.2913440162992141,
            0.8966646826186098,
            -0.33333333333333337,
            6.123233995736766e-17,
        ];

        let expected_spheren = [
            0.4809684718990214,
            0.6031153874276115,
            -0.5785601510223212,
            0.2649326520763179,
            6.123233995736766e-17,
        ];

        let mut sgen3 = Sphere3::new(&[2, 3, 5]);
        sgen3.reseed(0);
        let result3 = sgen3.pop();

        for i in 0..4 {
            assert_relative_eq!(result3[i], expected_sphere3[i], epsilon = 1e-10);
        }

        let mut sgen_n = SphereN::new(&[2, 3, 5, 7]);
        sgen_n.reseed(0);
        let result_n = sgen_n.pop();

        for i in 0..5 {
            assert_relative_eq!(result_n[i], expected_spheren[i], epsilon = 1e-10);
        }
    }

    #[test]
    #[should_panic(expected = "Sphere3 requires at least 3 bases")]
    fn test_sphere3_insufficient_bases() {
        Sphere3::new(&[2, 3]);
    }

    #[test]
    #[should_panic(expected = "SphereN requires at least 3 bases")]
    fn test_spheren_insufficient_bases() {
        SphereN::new(&[2, 3]);
    }

    #[test]
    fn test_sphere_tables_thread_safety() {
        use std::sync::{Arc, Barrier};
        use std::thread;

        let num_threads = 8;
        let barrier = Arc::new(Barrier::new(num_threads));
        let mut handles = vec![];

        for _ in 0..num_threads {
            let barrier_clone = Arc::clone(&barrier);
            let handle = thread::spawn(move || {
                // Wait for all threads to be ready
                barrier_clone.wait();

                // All threads access SPHERE_TABLES simultaneously
                let tables = SPHERE_TABLES.get();
                assert_eq!(tables.0.len(), 300); // x table
                assert_eq!(tables.1.len(), 300); // neg_cosine table
                assert_eq!(tables.2.len(), 300); // sine table
                assert_eq!(tables.3.len(), 300); // f2 table
                assert_eq!(tables.4, std::f64::consts::PI / 2.0); // half_pi
            });
            handles.push(handle);
        }

        for handle in handles {
            handle.join().unwrap();
        }
    }

    #[test]
    fn test_get_tp_cache_thread_safety() {
        use std::sync::{Arc, Barrier};
        use std::thread;

        let num_threads = 8;
        let barrier = Arc::new(Barrier::new(num_threads));
        let mut handles = vec![];

        for thread_id in 0..num_threads {
            let barrier_clone = Arc::clone(&barrier);
            let handle = thread::spawn(move || {
                barrier_clone.wait();

                // Each thread requests different tp values
                let n = thread_id % 5; // Request tp values 0-4
                let tp = tp_cache_get(n);

                // Verify the returned tp values
                assert_eq!(tp.len(), 300);

                // For n=0, tp is x which ranges from 0 to PI
                // For n=1, tp is neg_cosine which ranges from -1 to 1
                // For n>1, tp can have different ranges
                if n == 0 {
                    assert!(tp[0] >= 0.0 && tp[0] <= std::f64::consts::PI);
                    assert!(tp[tp.len() - 1] >= 0.0 && tp[tp.len() - 1] <= std::f64::consts::PI);
                } else if n == 1 {
                    assert!(tp[0] >= -1.0 && tp[0] <= 1.0);
                    assert!(tp[tp.len() - 1] >= -1.0 && tp[tp.len() - 1] <= 1.0);
                }
                // For n>1, we just check that the values are finite
                for &val in &*tp {
                    assert!(val.is_finite());
                }
            });
            handles.push(handle);
        }

        for handle in handles {
            handle.join().unwrap();
        }
    }

    #[test]
    fn test_sphere3_concurrent_access() {
        use std::sync::{Arc, Mutex};
        use std::thread;

        let sgen = Arc::new(Mutex::new(Sphere3::new(&[2, 3, 5])));
        sgen.lock().unwrap().reseed(0);

        let mut handles = vec![];
        let results = Arc::new(Mutex::new(Vec::new()));

        for _ in 0..4 {
            let sgen_clone = Arc::clone(&sgen);
            let results_clone = Arc::clone(&results);

            let handle = thread::spawn(move || {
                let mut local_points = Vec::new();
                for _ in 0..5 {
                    let mut generator = sgen_clone.lock().unwrap();
                    let point = generator.pop();
                    local_points.push(point);
                }
                let mut results = results_clone.lock().unwrap();
                results.push(local_points);
            });

            handles.push(handle);
        }

        for handle in handles {
            handle.join().unwrap();
        }

        let results = results.lock().unwrap();
        assert_eq!(results.len(), 4);

        for thread_results in results.iter() {
            assert_eq!(thread_results.len(), 5);
            for point in thread_results {
                assert_eq!(point.len(), 4);
                let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
                assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
            }
        }
    }

    #[test]
    fn test_spheren_concurrent_access() {
        use std::sync::{Arc, Mutex};
        use std::thread;

        let sgen = Arc::new(Mutex::new(SphereN::new(&[2, 3, 5, 7, 11])));
        sgen.lock().unwrap().reseed(0);

        let mut handles = vec![];
        let results = Arc::new(Mutex::new(Vec::new()));

        for _ in 0..4 {
            let sgen_clone = Arc::clone(&sgen);
            let results_clone = Arc::clone(&results);

            let handle = thread::spawn(move || {
                let mut local_points = Vec::new();
                for _ in 0..3 {
                    let mut generator = sgen_clone.lock().unwrap();
                    let point = generator.pop();
                    local_points.push(point);
                }
                let mut results = results_clone.lock().unwrap();
                results.push(local_points);
            });

            handles.push(handle);
        }

        for handle in handles {
            handle.join().unwrap();
        }

        let results = results.lock().unwrap();
        assert_eq!(results.len(), 4);

        for thread_results in results.iter() {
            assert_eq!(thread_results.len(), 3);
            for point in thread_results {
                assert_eq!(point.len(), 6);
                let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
                assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
            }
        }
    }

    #[test]
    fn test_multiple_sphere_instances_concurrent() {
        use std::sync::{Arc, Barrier};
        use std::thread;

        let num_threads = 6;
        let barrier = Arc::new(Barrier::new(num_threads));
        let mut handles = vec![];

        for thread_id in 0..num_threads {
            let barrier_clone = Arc::clone(&barrier);
            let handle = thread::spawn(move || {
                barrier_clone.wait();

                // Each thread creates its own sphere generator
                let bases = match thread_id % 3 {
                    0 => &[2, 3, 5][..],
                    1 => &[3, 5, 7][..],
                    _ => &[5, 7, 11][..],
                };

                let mut sgen: Box<dyn SphereGen> = if thread_id < 3 {
                    Box::new(Sphere3::new(bases))
                } else {
                    Box::new(SphereN::new(&[bases[0], bases[1], bases[2], 13]))
                };

                sgen.reseed(thread_id as u64);

                // Generate points
                for _ in 0..5 {
                    let point = sgen.pop();
                    let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
                    assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
                }
            });

            handles.push(handle);
        }

        for handle in handles {
            handle.join().unwrap();
        }
    }

    #[test]
    fn test_sphere_trait_send_sync() {
        // This test verifies that SphereGen trait objects are Send + Sync
        fn is_send_sync<T: Send + Sync>() {}

        is_send_sync::<Sphere3>();
        is_send_sync::<SphereN>();

        // Verify trait objects are Send
        let mut sgen3: Box<dyn SphereGen> = Box::new(Sphere3::new(&[2, 3, 5]));
        let mut sgen_n: Box<dyn SphereGen> = Box::new(SphereN::new(&[2, 3, 5, 7]));

        // These operations should compile if Send is implemented
        sgen3.reseed(0);
        sgen_n.reseed(0);

        let _point3 = sgen3.pop();
        let _point_n = sgen_n.pop();
    }

    // Additional comprehensive tests for edge cases and higher dimensions

    #[test]
    fn test_linspace_edge_cases() {
        // Test with start = stop
        let result = linspace(1.0, 1.0, 5);
        assert_eq!(result, vec![1.0, 1.0, 1.0, 1.0, 1.0]);

        // Test with negative range
        let result = linspace(-1.0, -0.5, 3);
        let expected = [-1.0, -0.75, -0.5];
        for i in 0..3 {
            assert_relative_eq!(result[i], expected[i], epsilon = 1e-10);
        }

        // Test with large number of points
        let result = linspace(0.0, 1.0, 1000);
        assert_eq!(result.len(), 1000);
        assert_relative_eq!(result[0], 0.0, epsilon = 1e-10);
        assert_relative_eq!(result[999], 1.0, epsilon = 1e-10);
        assert_relative_eq!(result[500], 0.5005005005005005, epsilon = 1e-10);
    }

    #[test]
    fn test_simple_interp_edge_cases() {
        // Test with single point
        let xp = vec![0.5];
        let yp = vec![1.0];
        let result = simple_interp(0.5, &xp, &yp);
        assert_relative_eq!(result, 1.0, epsilon = 1e-10);

        // Test with constant function
        let xp = vec![0.0, 1.0, 2.0];
        let yp = vec![5.0, 5.0, 5.0];
        let result = simple_interp(1.5, &xp, &yp);
        assert_relative_eq!(result, 5.0, epsilon = 1e-10);

        // Test with non-uniform x points
        let xp = vec![0.0, 0.1, 0.5, 2.0];
        let yp = vec![0.0, 1.0, 2.0, 3.0];
        let result = simple_interp(0.3, &xp, &yp);
        // Should interpolate between points (0.1, 1.0) and (0.5, 2.0)
        let expected = 1.0 + (0.3 - 0.1) / (0.5 - 0.1) * (2.0 - 1.0);
        assert_relative_eq!(result, expected, epsilon = 1e-10);
    }

    #[test]
    fn test_sphere_n_higher_dimensions() {
        // Test with 10 dimensions (11 bases)
        let bases: Vec<u64> = (2..=12).collect();
        let mut sgen = SphereN::new(&bases);
        sgen.reseed(0);

        let point = sgen.pop();
        assert_eq!(point.len(), 12); // n+1 dimensions where n = 11

        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);

        // Test with 20 dimensions (21 bases)
        let bases: Vec<u64> = (2..=22).collect();
        let mut sgen = SphereN::new(&bases);
        sgen.reseed(0);

        let point = sgen.pop();
        assert_eq!(point.len(), 22); // n+1 dimensions where n = 21

        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
    }

    #[test]
    fn test_sphere_n_recursive_structure() {
        // Test that SphereN with 4 bases wraps a Sphere3
        let mut sgen4 = SphereN::new(&[2, 3, 5, 7]);
        sgen4.reseed(0);

        let point4 = sgen4.pop();
        assert_eq!(point4.len(), 5);

        // Test that SphereN with 5 bases wraps a SphereN with 4 bases
        let mut sgen5 = SphereN::new(&[2, 3, 5, 7, 11]);
        sgen5.reseed(0);

        let point5 = sgen5.pop();
        assert_eq!(point5.len(), 6);

        // Both should be on unit sphere
        let radius_sq4 = point4.iter().map(|&x| x * x).sum::<f64>();
        let radius_sq5 = point5.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq4, 1.0, epsilon = 1e-10);
        assert_relative_eq!(radius_sq5, 1.0, epsilon = 1e-10);
    }

    #[test]
    fn test_sphere_tables_properties() {
        let tables = SPHERE_TABLES.get();
        let (x, neg_cosine, sine, f2, half_pi) = tables;

        // Check table lengths
        assert_eq!(x.len(), 300);
        assert_eq!(neg_cosine.len(), 300);
        assert_eq!(sine.len(), 300);
        assert_eq!(f2.len(), 300);

        // Check half_pi value
        assert_relative_eq!(half_pi, PI / 2.0, epsilon = 1e-10);

        // Check x table ranges from 0 to PI
        assert_relative_eq!(x[0], 0.0, epsilon = 1e-10);
        assert_relative_eq!(x[299], PI, epsilon = 1e-10);

        // Check neg_cosine is -cos(x)
        for i in 0..300 {
            assert_relative_eq!(neg_cosine[i], -x[i].cos(), epsilon = 1e-10);
        }

        // Check sine is sin(x)
        for i in 0..300 {
            assert_relative_eq!(sine[i], x[i].sin(), epsilon = 1e-10);
        }

        // Check f2 formula: (x + neg_cosine * sine) / 2.0
        for i in 0..300 {
            let expected = (x[i] + neg_cosine[i] * sine[i]) / 2.0;
            assert_relative_eq!(f2[i], expected, epsilon = 1e-10);
        }
    }

    #[test]
    fn test_get_tp_higher_dimensions() {
        // Test tp values for higher dimensions
        let tp5 = tp_cache_get(5);
        assert_eq!(tp5.len(), 300);

        let tp10 = tp_cache_get(10);
        assert_eq!(tp10.len(), 300);

        let tp20 = tp_cache_get(20);
        assert_eq!(tp20.len(), 300);

        // All values should be finite
        for &val in &*tp5 {
            assert!(val.is_finite());
        }
        for &val in &*tp10 {
            assert!(val.is_finite());
        }
        for &val in &*tp20 {
            assert!(val.is_finite());
        }
    }

    #[test]
    fn test_sphere_sequence_distribution() {
        // Test that points are well-distributed (basic check)
        let mut sgen = SphereN::new(&[2, 3, 5, 7, 11, 13]);
        sgen.reseed(0);

        let mut points = Vec::new();
        for _ in 0..100 {
            points.push(sgen.pop());
        }

        // All points should be on unit sphere
        for point in &points {
            let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
            assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
        }

        // Points should be different (basic diversity check)
        for i in 1..points.len() {
            let mut same = true;
            for (j, &coord) in points[i].iter().enumerate() {
                if (coord - points[0][j]).abs() > 1e-10 {
                    same = false;
                    break;
                }
            }
            if i < 10 {
                assert!(!same, "First few points should be different");
            }
        }
    }

    #[test]
    fn test_sphere_spheregen_impl() {
        let mut sgen: Box<dyn SphereGen> = Box::new(Sphere::new([2, 3]));
        sgen.reseed(0);

        let point = sgen.pop();
        assert_eq!(point.len(), 3);

        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);

        // Test reseed
        sgen.reseed(0);
        let point1 = sgen.pop();

        sgen.reseed(0);
        let point2 = sgen.pop();

        for i in 0..3 {
            assert_relative_eq!(point1[i], point2[i], epsilon = 1e-10);
        }
    }

    #[test]
    fn test_sphere_n_different_bases() {
        // Test with different prime bases
        let bases = vec![vec![3, 5, 7, 11], vec![5, 7, 11, 13], vec![7, 11, 13, 17]];

        for base in bases {
            let mut sgen = SphereN::new(&base);
            sgen.reseed(0);

            let point = sgen.pop();
            assert_eq!(point.len(), base.len() + 1); // n+1 dimensions where n = base.len()

            let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
            assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
        }
    }

    #[test]
    fn test_sphere3_different_bases() {
        // Test with different prime bases
        let bases = vec![vec![3, 5, 7], vec![5, 7, 11], vec![7, 11, 13]];

        for base in bases {
            let mut sgen = Sphere3::new(&base);
            sgen.reseed(0);

            let point = sgen.pop();
            assert_eq!(point.len(), 4);

            let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
            assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
        }
    }

    #[test]
    fn test_sphere_n_large_seed() {
        // Test with large seed values
        let mut sgen = SphereN::new(&[2, 3, 5, 7]);

        for seed in [0, 100, 1000, 10000, 100000] {
            sgen.reseed(seed);
            let point = sgen.pop();

            let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
            assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);

            for coord in point {
                assert!(coord.is_finite());
                assert!((-1.0..=1.0).contains(&coord));
            }
        }
    }

    #[test]
    fn test_sphere_coordinate_bounds() {
        // Test that all coordinates are within expected bounds
        let mut sgen = SphereN::new(&[2, 3, 5, 7, 11, 13, 17]);
        sgen.reseed(0);

        for _ in 0..100 {
            let point = sgen.pop();

            for &coord in &point {
                assert!((-1.0..=1.0).contains(&coord));
                assert!(coord.is_finite());
            }
        }
    }

    #[test]
    fn test_sphere3_get_index() {
        let mut sgen = Sphere3::new(&[2, 3, 5]);
        assert_eq!(sgen.get_index(), 0);
        sgen.pop();
        assert_eq!(sgen.get_index(), 1);
    }

    #[test]
    fn test_spheren_get_index() {
        let mut sgen = SphereN::new(&[2, 3, 5, 7]);
        assert_eq!(sgen.get_index(), 0);
        sgen.pop();
        assert_eq!(sgen.get_index(), 1);
    }

    #[test]
    fn test_sphere3_skip() {
        let mut sgen = Sphere3::new(&[2, 3, 5]);
        sgen.reseed(0);
        sgen.advance(5);
        let point = sgen.pop();
        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
    }

    #[test]
    fn test_spheren_skip() {
        let mut sgen = SphereN::new(&[2, 3, 5, 7]);
        sgen.reseed(0);
        sgen.advance(5);
        let point = sgen.pop();
        let radius_sq = point.iter().map(|&x| x * x).sum::<f64>();
        assert_relative_eq!(radius_sq, 1.0, epsilon = 1e-10);
    }

    #[test]
    fn test_struct_sizes() {
        use std::mem::size_of;
        // Sphere3 embeds a Sphere, which gained an AtomicU64 sequence counter
        // (+8) plus a Circle with its own counter (+8): 120 -> 136.
        // SphereN does not embed a Sphere, so its size is unchanged.
        assert_eq!(size_of::<Sphere3>(), 136);
        assert_eq!(size_of::<SphereN>(), 96);
    }

    #[test]
    fn test_arc_sharing() {
        let _s1 = Sphere3::new(&[2, 3, 5]);
        let _s2 = Sphere3::new(&[3, 5, 7]);
        assert_eq!(X.len(), TABLE_SIZE);

        let tp4 = tp_cache_get(3);
        let _n1 = SphereN::new(&[2, 3, 5, 7]);
        let _n2 = SphereN::new(&[3, 5, 7, 11]);
        assert_eq!(tp4.len(), TABLE_SIZE);
    }

    #[test]
    fn test_public_tables_and_get_tp() {
        assert_eq!(X.len(), TABLE_SIZE);
        assert_eq!(NEG_COSINE.len(), TABLE_SIZE);
        assert_eq!(SINE.len(), TABLE_SIZE);
        assert_eq!(F2.len(), TABLE_SIZE);
        assert_eq!(HALF_PI, PI / 2.0);

        assert_eq!(get_tp(0).as_slice(), X.as_slice());
        assert_eq!(get_tp(1).as_slice(), NEG_COSINE.as_slice());
        assert_eq!(get_tp(2).len(), TABLE_SIZE);

        for i in 0..TABLE_SIZE {
            let expected = (X[i] + NEG_COSINE[i] * SINE[i]) / 2.0;
            assert_relative_eq!(F2[i], expected, epsilon = 1e-12);
        }
    }

    #[test]
    fn test_sphere3_dim_and_pop_batch() {
        assert_eq!(Sphere3::dim(), 4);

        let mut reference = Sphere3::new(&[2, 3, 5]);
        reference.reseed(0);
        assert_eq!(reference.dim(), 4);
        let expected: Vec<Vec<f64>> = (0..20).map(|_| reference.pop()).collect();

        let mut batched = Sphere3::new(&[2, 3, 5]);
        batched.reseed(0);
        let out = batched.pop_batch(20);
        assert_eq!(out.len(), 20 * 4);
        for i in 0..20 {
            for j in 0..4 {
                assert_relative_eq!(out[i * 4 + j], expected[i][j], epsilon = 1e-12);
            }
        }
    }

    #[test]
    fn test_sphere3_pop_array_matches_pop() {
        let mut array_gen = Sphere3::new(&[3, 5, 7]);
        let mut vec_gen = Sphere3::new(&[3, 5, 7]);
        array_gen.reseed(0);
        vec_gen.reseed(0);

        for _ in 0..10 {
            let array_point = array_gen.pop_array();
            let vec_point = vec_gen.pop();
            assert_eq!(array_point.len(), 4);
            assert_eq!(vec_point.len(), 4);
            for j in 0..4 {
                assert_relative_eq!(array_point[j], vec_point[j], epsilon = 1e-12);
            }
        }
    }

    #[test]
    fn test_spheren_dim_and_pop_batch() {
        let mut reference = SphereN::new(&[2, 3, 5, 7]);
        reference.reseed(0);
        assert_eq!(reference.dim(), 5);
        let expected: Vec<Vec<f64>> = (0..20).map(|_| reference.pop()).collect();

        let mut batched = SphereN::new(&[2, 3, 5, 7]);
        batched.reseed(0);
        let out = batched.pop_batch(20);
        assert_eq!(out.len(), 20 * 5);
        for i in 0..20 {
            for j in 0..5 {
                assert_relative_eq!(out[i * 5 + j], expected[i][j], epsilon = 1e-12);
            }
        }
    }

    #[test]
    fn test_sphere_wrapper_pop_batch() {
        let mut reference = SphereWrapper::new(&[2, 3]);
        reference.reseed(0);
        assert_eq!(reference.dim(), 3);
        let expected: Vec<Vec<f64>> = (0..20).map(|_| reference.pop()).collect();

        let mut batched = SphereWrapper::new(&[2, 3]);
        batched.reseed(0);
        let d = batched.dim();
        assert_eq!(d, 3);
        let mut out = vec![0.0; 20 * d];
        batched.pop_batch_into(20, &mut out);
        for i in 0..20 {
            for j in 0..d {
                assert_relative_eq!(out[i * d + j], expected[i][j], epsilon = 1e-12);
            }
        }
    }

    #[test]
    fn test_pop_batch_advances_state_consistently() {
        let base = [2, 3, 5, 7];
        let mut mixed = SphereN::new(&base);
        mixed.reseed(0);

        let mut sequence = vec![mixed.pop(), mixed.pop()];
        let d = mixed.dim();
        let chunk = mixed.pop_batch(3);
        for i in 0..3 {
            sequence.push(chunk[i * d..(i + 1) * d].to_vec());
        }

        let mut reference = SphereN::new(&base);
        reference.reseed(0);
        for expected in &sequence {
            let point = reference.pop();
            for j in 0..d {
                assert_relative_eq!(expected[j], point[j], epsilon = 1e-12);
            }
        }
    }

    #[test]
    #[should_panic(expected = "output buffer too small")]
    fn test_sphere3_pop_batch_rejects_undersized_buffer() {
        let mut sgen = Sphere3::new(&[2, 3, 5]);
        let mut tiny = [0.0; 3];
        sgen.pop_batch_into(1, &mut tiny);
    }

    #[test]
    #[should_panic(expected = "output buffer too small")]
    fn test_spheren_pop_batch_rejects_undersized_buffer() {
        let mut sgen = SphereN::new(&[2, 3, 5, 7]);
        let mut tiny = [0.0; 4];
        sgen.pop_batch_into(1, &mut tiny);
    }
}
