//! Minimal outward-rounded binary64 enclosure for the polynomial certificate.
//! Any invalid/overflowing operation propagates INVALID; callers fail closed.
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub(super) struct I {
    pub lo: f64,
    pub hi: f64,
}
impl I {
    const INVALID: Self = Self {
        lo: f64::NAN,
        hi: f64::NAN,
    };
    pub fn point(x: f64) -> Self {
        Self::new(x, x)
    }
    pub fn new(lo: f64, hi: f64) -> Self {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Self { lo, hi }
        } else {
            Self::INVALID
        }
    }
    pub fn valid(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
    fn outward(lo: f64, hi: f64) -> Self {
        Self::new(lo.next_down(), hi.next_up())
    }
    pub fn abs(self) -> Self {
        if !self.valid() {
            return Self::INVALID;
        }
        Self::new(
            if self.lo <= 0. && self.hi >= 0. {
                0.
            } else {
                self.lo.abs().min(self.hi.abs())
            },
            self.lo.abs().max(self.hi.abs()),
        )
    }
    pub fn sq(self) -> Self {
        let a = self.abs();
        if !a.valid() {
            return Self::INVALID;
        }
        Self::new((a.lo * a.lo).next_down().max(0.), (a.hi * a.hi).next_up())
    }
    // Only used for expressions known mathematically nonnegative.
    pub fn sqrt(self) -> Self {
        if !self.valid() || self.hi < 0. {
            return Self::INVALID;
        }
        Self::new(
            self.lo.max(0.).sqrt().next_down().max(0.),
            self.hi.sqrt().next_up(),
        )
    }
    pub fn max(self, rhs: Self) -> Self {
        if !self.valid() || !rhs.valid() {
            return Self::INVALID;
        }
        Self::new(self.lo.max(rhs.lo), self.hi.max(rhs.hi))
    }
    pub fn min(self, rhs: Self) -> Self {
        if !self.valid() || !rhs.valid() {
            return Self::INVALID;
        }
        Self::new(self.lo.min(rhs.lo), self.hi.min(rhs.hi))
    }
    // For x >= 0, e^x <= (1 - x/65536)^(-65536).
    // Only an upper bound is needed; avoid an unverified libm exp.
    pub fn exp_bound(self) -> Self {
        if !self.valid() || self.hi < 0. || self.hi >= 32768. {
            return Self::INVALID;
        }
        let one = Self::point(1.);
        let mut b = one / (one - Self::point(self.hi) / Self::point(65536.));
        for _ in 0..16 {
            b = b.sq();
        }
        if !b.valid() {
            Self::INVALID
        } else {
            Self::new(1., b.hi)
        }
    }
}
impl Add for I {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            Self::INVALID
        } else {
            Self::outward(self.lo + b.lo, self.hi + b.hi)
        }
    }
}
impl Neg for I {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.hi, -self.lo)
    }
}
impl Sub for I {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Mul for I {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::INVALID;
        }
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if p.iter().any(|v| !v.is_finite()) {
            return Self::INVALID;
        }
        Self::outward(
            p.iter().copied().fold(f64::INFINITY, f64::min),
            p.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
impl Div for I {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        if !self.valid() || !b.valid() || (b.lo <= 0. && b.hi >= 0.) {
            return Self::INVALID;
        }
        self * Self::outward(1. / b.hi, 1. / b.lo)
    }
}
pub(super) fn c(x: f64) -> I {
    I::point(x)
}

// Taylor polynomials through degrees 39 (sin) and 40 (cos). The Lagrange
// remainders for degrees 40 and 41 (zero coefficients) are bounded by
// |x|^41/41! and |x|^42/42!, respectively, for all real x.
pub(super) fn sin_cos(x: I) -> (I, I) {
    let x2 = x.sq();
    let (mut st, mut ct) = (x, c(1.));
    let (mut s, mut co) = (st, ct);
    for k in 1..=19 {
        st = -st * x2 / c((2 * k * (2 * k + 1)) as f64);
        s = s + st;
    }
    for k in 1..=20 {
        ct = -ct * x2 / c(((2 * k - 1) * 2 * k) as f64);
        co = co + ct;
    }
    let sr = (st * x2 / c(40. * 41.)).abs();
    let cr = (ct * x2 / c(41. * 42.)).abs();
    (s + I::new(-sr.hi, sr.hi), co + I::new(-cr.hi, cr.hi))
}
