// Second-order forward-mode automatic differentiation over up to K local variables.
//
// The racing-line solvers (spline_line.rs, bicycle.rs) write every constraint row once, as a
// small function of at most K variables over `Jet`s. Value, Jacobian row and Hessian block
// then come from the same code and cannot disagree; the derivative tests compare the
// assembled matrices with finite differences of the values.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Most variables any one row touches.
pub(crate) const K: usize = 7;

#[derive(Clone, Copy)]
pub(crate) struct Jet {
    pub(crate) v: f64,
    pub(crate) g: [f64; K],
    pub(crate) h: [[f64; K]; K],
}

impl Jet {
    pub(crate) fn constant(v: f64) -> Jet {
        Jet { v, g: [0.0; K], h: [[0.0; K]; K] }
    }

    pub(crate) fn var(v: f64, idx: usize) -> Jet {
        let mut j = Jet::constant(v);
        j.g[idx] = 1.0;
        j
    }

    /// f(self) given f, f' and f'' evaluated at self.v.
    pub(crate) fn compose(self, f0: f64, f1: f64, f2: f64) -> Jet {
        let mut out = Jet::constant(f0);
        for p in 0..K {
            out.g[p] = f1 * self.g[p];
            for q in 0..K {
                out.h[p][q] = f1 * self.h[p][q] + f2 * self.g[p] * self.g[q];
            }
        }
        out
    }

    pub(crate) fn sqrt(self) -> Jet {
        let s = self.v.sqrt();
        self.compose(s, 0.5 / s, -0.25 / (s * self.v))
    }

    pub(crate) fn recip(self) -> Jet {
        let r = 1.0 / self.v;
        self.compose(r, -r * r, 2.0 * r * r * r)
    }

    pub(crate) fn atan(self) -> Jet {
        let d = 1.0 + self.v * self.v;
        self.compose(self.v.atan(), 1.0 / d, -2.0 * self.v / (d * d))
    }

    pub(crate) fn sin(self) -> Jet {
        let (s, c) = self.v.sin_cos();
        self.compose(s, c, -s)
    }

    pub(crate) fn cos(self) -> Jet {
        let (s, c) = self.v.sin_cos();
        self.compose(c, -s, -c)
    }
}

impl Add for Jet {
    type Output = Jet;
    fn add(self, o: Jet) -> Jet {
        let mut r = self;
        r.v += o.v;
        for p in 0..K {
            r.g[p] += o.g[p];
            for q in 0..K {
                r.h[p][q] += o.h[p][q];
            }
        }
        r
    }
}

impl Sub for Jet {
    type Output = Jet;
    fn sub(self, o: Jet) -> Jet {
        self + (-o)
    }
}

impl Neg for Jet {
    type Output = Jet;
    fn neg(self) -> Jet {
        self * -1.0
    }
}

impl Mul for Jet {
    type Output = Jet;
    fn mul(self, o: Jet) -> Jet {
        let mut r = Jet::constant(self.v * o.v);
        for p in 0..K {
            r.g[p] = self.g[p] * o.v + self.v * o.g[p];
            for q in 0..K {
                r.h[p][q] = self.h[p][q] * o.v
                    + o.h[p][q] * self.v
                    + self.g[p] * o.g[q]
                    + self.g[q] * o.g[p];
            }
        }
        r
    }
}

impl Mul<f64> for Jet {
    type Output = Jet;
    fn mul(self, c: f64) -> Jet {
        let mut r = self;
        r.v *= c;
        for p in 0..K {
            r.g[p] *= c;
            for q in 0..K {
                r.h[p][q] *= c;
            }
        }
        r
    }
}

impl Add<f64> for Jet {
    type Output = Jet;
    fn add(self, c: f64) -> Jet {
        let mut r = self;
        r.v += c;
        r
    }
}

impl Sub<f64> for Jet {
    type Output = Jet;
    fn sub(self, c: f64) -> Jet {
        self + (-c)
    }
}

impl Div for Jet {
    type Output = Jet;
    fn div(self, o: Jet) -> Jet {
        self * o.recip()
    }
}
