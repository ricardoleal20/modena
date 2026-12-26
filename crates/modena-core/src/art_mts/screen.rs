//! Two filters with different semantics. Neither can accept an endpoint.
use super::certificate::{energies, grad, hessian, qe, weighted};
use super::interval::{c, sin_cos, I};
use super::{Pair, Quartic, State};

type Matrix = [[I; 2]; 2];

/// Cache the linear harmonic defect A^n - R, not the state it acts on.
/// Both depend only on (omega,h,n). Products are interval enclosures.
pub(super) struct Defect([Matrix; 2]);
impl Defect {
    pub fn new(m: Quartic, pair: Pair) -> Self {
        let dt = c(pair.h()) / c(pair.inner as f64);
        Self(m.omega.map(|w| {
            let k = c(w).sq();
            let a = c(1.) - c(0.5) * k * dt.sq();
            let mut v = [[a, dt], [-k * dt * (c(1.) - k * dt.sq() * c(0.25)), a]];
            // Counts are validated powers of two.
            for _ in 0..pair.inner.trailing_zeros() {
                v = std::array::from_fn(|i| {
                    std::array::from_fn(|j| v[i][0] * v[0][j] + v[i][1] * v[1][j])
                });
            }
            let (s, co) = sin_cos(c(w) * c(pair.h()));
            [
                [v[0][0] - co, v[0][1] - s / c(w)],
                [v[1][0] + c(w) * s, v[1][1] - co],
            ]
        }))
    }
}

/// Lower bound on (12) divided by h^3, valid simultaneously for every
/// stable pair at x. Replace Q* by QE, V by |p| and exp by one, drop
/// nonnegative terms in cq and cp. All remaining coefficients are nonnegative.
/// Unlike the certificate's upper-point calculations, keep both endpoints.
pub(super) struct Floor {
    residual: I,
    gradient: [I; 2],
}
impl Floor {
    pub fn new(m: Quartic, x: State) -> Self {
        let (q, p) = (x.q.map(c), x.p.map(c));
        let g = grad(m, q);
        let (en, _) = energies(m, q, p);
        let rect = std::array::from_fn(|i| qe(m, i, en));
        let b = hessian(m, rect);
        let a: [I; 2] = std::array::from_fn(|i| c(m.omega[i]).sq() * rect[i] + g[i].abs());
        let cq = std::array::from_fn(|i| c(0.5) * (b[i][0] * p[0].abs() + b[i][1] * p[1].abs()));
        let cp = std::array::from_fn(|i| {
            c(0.25) * (b[i][0] * a[0] + b[i][1] * a[1] + c(m.omega[i]).sq() * g[i].abs())
        });
        Self {
            residual: weighted(m, cq, cp) / c(3.),
            gradient: g,
        }
    }

    /// Reject only on strict separation. The second test uses sigma >= 1.
    /// Invalid or overlapping bounds always fall back to the full certificate.
    pub fn rejects(
        &self,
        m: Quartic,
        x: State,
        pair: Pair,
        allow: I,
        cache: &mut Option<Defect>,
    ) -> bool {
        let h = c(pair.h());
        let base = self.residual * h * h * h;
        if base.lo > allow.hi {
            return true;
        }
        let defect = cache.get_or_insert_with(|| Defect::new(m, pair));
        let pm: [I; 2] = std::array::from_fn(|i| c(x.p[i]) - h * c(0.5) * self.gradient[i]);
        let delta = |j: usize| {
            std::array::from_fn(|i| {
                let row = defect.0[i][j];
                row[0] * c(x.q[i]) + row[1] * pm[i]
            })
        };
        (base + weighted(m, delta(0), delta(1))).lo > allow.hi
    }
}

fn matrix_norm(b: [[f64; 2]; 2]) -> f64 {
    ((b[0][0] + b[0][1]).max(b[1][0] + b[1][1]) * (b[0][0] + b[1][0]).max(b[0][1] + b[1][1])).sqrt()
}

/// Ordinary binary64 estimate of (11)-(13), used only to reorder proposals.
/// Unit prefactor and κ=Ω² as in the paper. No interval or time guarantee
/// is inferred from this value, even if it is finite.
pub(super) fn estimate(m: Quartic, x: State, pair: Pair) -> f64 {
    let h = pair.h();
    let dt = h / pair.inner as f64;
    let en = m.energy(x);
    let (q, p) = (x.q, x.p);
    let k = m.omega.map(|w| w * w);
    let g: [f64; 2] =
        std::array::from_fn(|i| m.lambda[i] * q[i].powi(3) + m.gamma * q[i] * q[1 - i].powi(2));
    let pm: [f64; 2] = std::array::from_fn(|i| p[i] - 0.5 * h * g[i]);
    let rect: [f64; 2] = std::array::from_fn(|i| {
        let qe = (4. * en / (k[i] + (k[i] * k[i] + 4. * m.lambda[i] * en).sqrt())).sqrt();
        let fast = (q[i] * q[i] + pm[i] * pm[i] / (k[i] * (1. - 0.25 * k[i] * dt * dt))).sqrt();
        qe.max(fast)
            .max(q[i].abs() + h * p[i].abs() + 0.5 * h * h * g[i].abs())
    });
    let v: [f64; 2] = std::array::from_fn(|i| p[i].abs() + h * (k[i] * q[i].abs() + g[i].abs()));
    let a: [f64; 2] = std::array::from_fn(|i| k[i] * rect[i] + g[i].abs());
    let b: [[f64; 2]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                3. * m.lambda[i] * rect[i] * rect[i] + m.gamma * rect[1 - i] * rect[1 - i]
            } else {
                2. * m.gamma * rect[i] * rect[j]
            }
        })
    });
    let ls = matrix_norm(std::array::from_fn(|i| {
        std::array::from_fn(|j| b[i][j] / m.omega[j])
    }));
    let mut res = 0.;
    let mut diff = 0.;
    for i in 0..2 {
        let j = 1 - i;
        let ji = 6. * m.lambda[i] * rect[i] * v[i] * v[i]
            + 2. * m.gamma * rect[i] * v[j] * v[j]
            + 4. * m.gamma * rect[j] * v[i] * v[j];
        let cq = 0.5 * (b[i][0] * v[0] + b[i][1] * v[1]) + k[i] * h * g[i].abs() / 12.;
        let cp = 0.25 * (ji + b[i][0] * a[0] + b[i][1] * a[1] + k[i] * g[i].abs());
        res += k[i] * cq * cq + cp * cp;
        let w = m.omega[i];
        let (s, co) = (w * h).sin_cos();
        let (mut u, mut t) = (q[i], pm[i]);
        for _ in 0..pair.inner {
            t -= 0.5 * dt * k[i] * u;
            u += dt * t;
            t -= 0.5 * dt * k[i] * u;
        }
        diff += k[i] * (u - (co * q[i] + s * pm[i] / w)).powi(2)
            + (t - (-w * s * q[i] + co * pm[i])).powi(2);
    }
    let u = h * ls * 0.5;
    h.powi(3) / 3. * u.exp() * res.sqrt() + ((1. + u * u * 0.25).sqrt() + u * 0.5) * diff.sqrt()
}
