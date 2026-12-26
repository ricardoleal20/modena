//! Model-specific implementation of ART-MTS paper §3, equations (5)-(7),
//! (11)-(14). Uses spectral ν₂ globally, ν for the local residual,
//! direct interval replay and the endpoint-anchored energy bound.
use super::interval::{c, sin_cos, I};
use super::{Quartic, State};

type A = [I; 2];

fn sum(a: A) -> I {
    a[0] + a[1]
}
fn upper(x: I) -> I {
    c(x.hi)
}
pub(super) fn grad(m: Quartic, q: A) -> A {
    std::array::from_fn(|i| c(m.lambda[i]) * q[i].sq() * q[i] + c(m.gamma) * q[i] * q[1 - i].sq())
}
pub(super) fn hessian(m: Quartic, q: A) -> [A; 2] {
    let b = c(2.) * c(m.gamma) * q[0] * q[1];
    [
        [
            c(3.) * c(m.lambda[0]) * q[0].sq() + c(m.gamma) * q[1].sq(),
            b,
        ],
        [
            b,
            c(3.) * c(m.lambda[1]) * q[1].sq() + c(m.gamma) * q[0].sq(),
        ],
    ]
}
fn norm(a: [A; 2]) -> I {
    let row = (a[0][0].abs() + a[0][1].abs()).max(a[1][0].abs() + a[1][1].abs());
    let col = (a[0][0].abs() + a[1][0].abs()).max(a[0][1].abs() + a[1][1].abs());
    (row * col).sqrt()
}
fn rate(m: Quartic, q: A) -> I {
    let mut a = hessian(m, q);
    for (row, w) in a.iter_mut().zip(m.omega) {
        for entry in row {
            *entry = *entry / c(w);
        }
    }
    c(0.5) * norm(a)
}
pub(super) fn weighted(m: Quartic, q: A, p: A) -> I {
    (sum(std::array::from_fn(|i| {
        (c(m.omega[i]) * q[i]).sq() + p[i].sq()
    })))
    .sqrt()
}
pub(super) fn energies(m: Quartic, q: A, p: A) -> (I, A) {
    let e = std::array::from_fn(|i| {
        c(0.5) * (p[i].sq() + (c(m.omega[i]) * q[i]).sq())
            + c(0.25) * c(m.lambda[i]) * q[i].sq().sq()
    });
    (sum(e) + c(0.5) * c(m.gamma) * q[0].sq() * q[1].sq(), e)
}
pub(super) fn qe(m: Quartic, i: usize, u: I) -> I {
    // cancellation-free formula, also valid when lambda = 0
    let k = c(m.omega[i]).sq();
    (c(4.) * u / (k + (k.sq() + c(4.) * c(m.lambda[i]) * u).sqrt())).sqrt()
}
pub(super) fn propagation(m: Quartic, x: State, t: f64, be: f64) -> I {
    let (h, e) = energies(m, x.q.map(c), x.p.map(c));
    let cap = upper(h + c(be));
    let q = std::array::from_fn(|i| {
        let alpha = c(2.) * c(m.gamma) * cap / (c(m.omega[i]) * c(m.omega[1 - i]).sq());
        // If the component exponential overflows, total energy is still
        // an independent finite cap. Never substitute an unchecked value.
        let component = (alpha * c(t)).exp_bound() * (e[i] + c(be));
        let ci = if component.valid() {
            cap.min(upper(component))
        } else {
            cap
        };
        upper(qe(m, i, ci))
    });
    // Closed form for half the largest singular value of W^-1 M.
    let mat = hessian(m, q);
    let [[a, b], [u, v]] = std::array::from_fn(|i| mat[i].map(|entry| entry / c(m.omega[i])));
    let mu =
        c(0.25) * (((a + v).sq() + (b - u).sq()).sqrt() + ((a - v).sq() + (b + u).sq()).sqrt());
    (mu * c(t)).exp_bound()
}

#[derive(Clone, Copy)]
pub(super) struct Local {
    pub d: I,
    ideal_q: A,
    ideal_p: A,
}
#[cfg(test)]
pub(super) fn local(m: Quartic, x: State, h: f64, n: u32) -> Local {
    cached_local(m, x, h, n, &mut None)
}
pub(super) type Rotation = [(I, I); 2];
pub(super) fn cached_local(
    m: Quartic,
    x: State,
    h: f64,
    n: u32,
    rotation: &mut Option<Rotation>,
) -> Local {
    let h = c(h);
    let delta = h / c(n as f64);
    let (q, p) = (x.q.map(c), x.p.map(c));
    let k = m.omega.map(|w| c(w).sq());
    let g = grad(m, q);
    let pm: A = std::array::from_fn(|i| p[i] - h * c(0.5) * g[i]);
    let (en, _) = energies(m, q, p);
    let chi: A = std::array::from_fn(|i| c(1.) - k[i] * delta.sq() * c(0.25));
    let rect: A = std::array::from_fn(|i| {
        let verlet = (q[i].sq() + pm[i].sq() / (k[i] * chi[i])).sqrt();
        upper(
            qe(m, i, en)
                .max(verlet)
                .max(q[i].abs() + h * p[i].abs() + h.sq() * g[i].abs() * c(0.5)),
        )
    });
    let v: A = std::array::from_fn(|i| p[i].abs() + h * (k[i] * q[i].abs() + g[i].abs()));
    let a: A = std::array::from_fn(|i| k[i] * rect[i] + g[i].abs());
    let b = hessian(m, rect);
    let cq: A = std::array::from_fn(|i| {
        c(0.5) * sum(std::array::from_fn(|j| b[i][j] * v[j])) + k[i] * h * g[i].abs() / c(12.)
    });
    let cp: A = std::array::from_fn(|i| {
        let j = 1 - i;
        let ji = c(6.) * c(m.lambda[i]) * rect[i] * v[i].sq()
            + c(2.) * c(m.gamma) * rect[i] * v[j].sq()
            + c(4.) * c(m.gamma) * rect[j] * v[i] * v[j];
        c(0.25) * (ji + sum(std::array::from_fn(|l| b[i][l] * a[l])) + k[i] * g[i].abs())
    });
    let ds = h * h * h / c(3.) * (h * rate(m, rect)).exp_bound() * weighted(m, cq, cp);
    // Exact fast Verlet replay. In the ideal map, delta=h/n exactly.
    let mut vq = q;
    let mut vp = pm;
    for _ in 0..n {
        for i in 0..2 {
            vp[i] = vp[i] - delta * c(0.5) * k[i] * vq[i];
            vq[i] = vq[i] + delta * vp[i];
            vp[i] = vp[i] - delta * c(0.5) * k[i] * vq[i];
        }
    }
    let rotation = rotation.get_or_insert_with(|| m.omega.map(|w| sin_cos(c(w) * h)));
    let mut rq = [c(0.); 2];
    let mut rp = rq;
    for i in 0..2 {
        let (s, co) = rotation[i];
        rq[i] = co * q[i] + s * pm[i] / c(m.omega[i]);
        rp[i] = -c(m.omega[i]) * s * q[i] + co * pm[i];
    }
    let df = weighted(
        m,
        std::array::from_fn(|i| vq[i] - rq[i]),
        std::array::from_fn(|i| vp[i] - rp[i]),
    );
    let mut bw = b;
    for row in &mut bw {
        for (entry, w) in row.iter_mut().zip(m.omega) {
            *entry = *entry / c(w);
        }
    }
    let u = h * c(0.5) * norm(bw);
    let sigma = (c(1.) + u.sq() * c(0.25)).sqrt() + u * c(0.5);
    let gg = grad(m, vq);
    Local {
        d: ds + sigma * df,
        ideal_q: vq,
        ideal_p: std::array::from_fn(|i| vp[i] - h * c(0.5) * gg[i]),
    }
}
impl Local {
    pub fn finish(self, m: Quartic, y: State) -> (I, I) {
        let q = y.q.map(c);
        let p = y.p.map(c);
        let r = weighted(
            m,
            std::array::from_fn(|i| q[i] - self.ideal_q[i]),
            std::array::from_fn(|i| p[i] - self.ideal_p[i]),
        );
        let d = upper(self.d + r);
        // Endpoint anchored energy bound in §3.3. Using only |y_q|+D/omega
        // instead of min with the local rectangle is conservative.
        let qa = std::array::from_fn(|i| upper(q[i].abs() + d / c(m.omega[i])));
        let g = grad(m, q);
        let gn = (sum(std::array::from_fn(|i| {
            (c(m.omega[i]) * q[i] + g[i] / c(m.omega[i])).sq() + p[i].sq()
        })))
        .sqrt();
        let mut b = hessian(m, qa);
        for (row, wi) in b.iter_mut().zip(m.omega) {
            for (entry, wj) in row.iter_mut().zip(m.omega) {
                *entry = *entry / (c(wi) * c(wj));
            }
        }
        let e = gn * d + c(0.5) * (c(1.) + norm(b)) * d.sq();
        (d, e)
    }
}
