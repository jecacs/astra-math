//! Independent two-body reference shared by the propagation tests.
//!
//! The classical perifocal solution in double-double arithmetic, evaluated at
//! the exact binary64 inputs. It solves Kepler's equation for the eccentric or
//! hyperbolic anomaly in the basis of the eccentricity and angular momentum
//! vectors. It uses no universal variable, takes no step of the library's
//! algorithm and calls none of its code beyond the plain input and output
//! structs.
//!
//! Other test files include this one as a module, so its own tests run in
//! every binary that relies on the reference. They compare it with endpoints
//! computed at 500 and 900 bits by a separate program.
#![allow(dead_code)]

use astra_math::geometry::{Point3, Vector3, Velocity};
use astra_math::kepler::InertialState;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// An unevaluated sum of two binary64 values, with about 31 digits.
#[derive(Clone, Copy, Debug)]
pub struct Dd(pub f64, pub f64);

fn two_sum(a: f64, b: f64) -> Dd {
    let sum = a + b;
    let rounded_b = sum - a;
    Dd(sum, (a - (sum - rounded_b)) + (b - rounded_b))
}

fn quick_sum(a: f64, b: f64) -> Dd {
    let sum = a + b;
    Dd(sum, b - (sum - a))
}

impl Add for Dd {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let high = two_sum(self.0, other.0);
        let low = two_sum(self.1, other.1);
        let partial = quick_sum(high.0, high.1 + low.0);
        quick_sum(partial.0, partial.1 + low.1)
    }
}

impl Neg for Dd {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}

impl Sub for Dd {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + -other
    }
}

impl Mul for Dd {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let high = self.0 * other.0;
        let error = self.0.mul_add(other.0, -high);
        quick_sum(high, error + (self.0 * other.1 + self.1 * other.0))
    }
}

impl Div for Dd {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        let first = self.0 / other.0;
        let remainder = self - other * dd(first);
        let second = remainder.0 / other.0;
        let remainder = remainder - other * dd(second);
        quick_sum(first, second) + dd(remainder.0 / other.0)
    }
}

pub fn dd(value: f64) -> Dd {
    Dd(value, 0.0)
}

impl Dd {
    pub const PI: Self = Self(std::f64::consts::PI, 1.224_646_799_147_353_2e-16);
    const LN_2: Self = Self(std::f64::consts::LN_2, 2.319_046_813_846_299_6e-17);

    pub fn value(self) -> f64 {
        self.0 + self.1
    }

    pub fn abs(self) -> Self {
        if self.0 < 0.0 { -self } else { self }
    }

    pub fn sqrt(self) -> Self {
        if self.0 <= 0.0 {
            return dd(0.0);
        }
        let root = dd(self.0.sqrt());
        root + dd((self - root * root).0 / (2.0 * root.0))
    }

    pub fn sin_cos(self) -> (Self, Self) {
        let quarter = Self::PI * dd(0.5);
        let turns = (self.0 / quarter.0).round();
        let angle = self - quarter * dd(turns);
        let (mut sine, mut cosine) = (dd(0.0), dd(1.0));
        let mut term = dd(1.0);
        for n in 1..=30 {
            term = term * angle / dd(f64::from(n));
            match n % 4 {
                1 => sine = sine + term,
                2 => cosine = cosine - term,
                3 => sine = sine - term,
                _ => cosine = cosine + term,
            }
        }
        match turns.rem_euclid(4.0) as i32 {
            0 => (sine, cosine),
            1 => (cosine, -sine),
            2 => (-sine, -cosine),
            _ => (-cosine, sine),
        }
    }

    /// exp(x) - 1, relatively precise for small arguments.
    fn exp_m1(self) -> Self {
        let doublings = (self.0 / Self::LN_2.0).round();
        let reduced = (self - Self::LN_2 * dd(doublings)) * dd(1.0 / 512.0);
        let (mut change, mut term) = (reduced, reduced);
        for n in 2..=9 {
            term = term * reduced / dd(f64::from(n));
            change = change + term;
        }
        for _ in 0..9 {
            change = change + change + change * change;
        }
        if doublings == 0.0 {
            return change;
        }
        let scale = 2.0_f64.powi(doublings as i32);
        Self(change.0 * scale, change.1 * scale) + dd(scale) - dd(1.0)
    }

    fn sinh_cosh(self) -> (Self, Self) {
        let change = self.exp_m1();
        let decayed = change / (change + dd(1.0));
        (
            (change + decayed) * dd(0.5),
            dd(1.0) + (change - decayed) * dd(0.5),
        )
    }

    /// The inverse hyperbolic sine by Newton steps from a binary64 start.
    fn asinh(self) -> Self {
        let mut result = dd(self.0.asinh());
        for _ in 0..3 {
            let (sine, cosine) = result.sinh_cosh();
            result = result - (sine - self) / cosine;
        }
        result
    }

    fn atan2(y: Self, x: Self) -> Self {
        let mut result = dd(y.0.atan2(x.0));
        let radius = (x * x + y * y).sqrt();
        for _ in 0..3 {
            let (sine, cosine) = result.sin_cos();
            result = result + (y * cosine - x * sine) / radius;
        }
        result
    }
}

pub type Triple = [Dd; 3];

fn triple(vector: Vector3) -> Triple {
    [dd(vector.x), dd(vector.y), dd(vector.z)]
}

pub fn dot(a: Triple, b: Triple) -> Dd {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Triple, b: Triple) -> Triple {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn combine(a: Triple, s: Dd, b: Triple, t: Dd) -> Triple {
    [0, 1, 2].map(|i| a[i] * s + b[i] * t)
}

fn scaled(a: Triple, s: Dd) -> Triple {
    a.map(|component| component * s)
}

/// The osculating conic of an exact binary64 state.
#[derive(Clone, Copy, Debug)]
pub struct Conic {
    /// Magnitude of the semi-major axis.
    pub a: Dd,
    pub elliptic: bool,
    pub e: Dd,
    pub mean_motion: Dd,
    /// Eccentric or hyperbolic anomaly and mean anomaly at the start.
    pub anomaly: Dd,
    pub mean: Dd,
    mu: Dd,
    p: Triple,
    q: Triple,
    /// Semi-minor over semi-major axis, and |1 - e| formed from it so the
    /// terms that cancel near escape are never subtracted.
    minor: Dd,
    gap: Dd,
}

impl Conic {
    pub fn new(initial: InertialState, mu: f64) -> Self {
        Self::from_parts(
            triple(initial.position.0),
            triple(initial.velocity.0),
            dd(mu),
        )
    }

    fn from_parts(r: Triple, v: Triple, mu: Dd) -> Self {
        let radius = dot(r, r).sqrt();
        let h = cross(r, v);
        let momentum = dot(h, h).sqrt();
        let inverse_a = dd(2.0) / radius - dot(v, v) / mu;
        let elliptic = inverse_a.0 > 0.0;
        let a = dd(1.0) / inverse_a.abs();
        let vector = combine(cross(v, h), dd(1.0) / mu, r, -(dd(1.0) / radius));
        let e = dot(vector, vector).sqrt();
        let p = if e.0 > 0.0 {
            scaled(vector, dd(1.0) / e)
        } else {
            scaled(r, dd(1.0) / radius)
        };
        let q = scaled(cross(h, p), dd(1.0) / momentum);
        // From h² = μ a |1 - e²|, without subtracting e² from one.
        let minor = momentum / (mu * a).sqrt();
        let x = dot(r, p) / a;
        // The sine of the starting anomaly. A small semi-minor axis magnifies
        // the rounding of the projection, a small eccentricity that of r·v.
        let y = if e.0 > 0.5 {
            dot(r, v) / ((mu * a).sqrt() * e)
        } else {
            dot(r, q) / (a * minor)
        };
        let mut conic = Self {
            a,
            elliptic,
            e,
            mean_motion: (mu / (a * a * a)).sqrt(),
            anomaly: if elliptic {
                Dd::atan2(y, x + e)
            } else {
                y.asinh()
            },
            mean: dd(0.0),
            mu,
            p,
            q,
            minor,
            gap: minor * minor / (e + dd(1.0)),
        };
        conic.mean = conic.kepler(conic.anomaly).0;
        conic
    }

    /// Sine and versine of the anomaly, circular or hyperbolic. The versine
    /// is 1 - cos E or cosh H - 1.
    fn sine_versine(&self, x: Dd) -> (Dd, Dd) {
        let (sine, cosine) = if self.elliptic {
            (x * dd(0.5)).sin_cos()
        } else {
            (x * dd(0.5)).sinh_cosh()
        };
        (dd(2.0) * sine * cosine, dd(2.0) * sine * sine)
    }

    /// Kepler's equation and its derivative (the radius over a). Written as
    /// M = |1 - e| sin E + (E - sin E), or with sinh H and sinh H - H.
    fn kepler(&self, x: Dd) -> (Dd, Dd) {
        let (sine, versine) = self.sine_versine(x);
        let cubic = if x.0.abs() < 1.0 {
            let square = if self.elliptic { -(x * x) } else { x * x };
            let mut term = x * x * x / dd(6.0);
            let mut sum = term;
            for n in 2..=14 {
                let n = 2.0 * f64::from(n);
                term = term * square / dd(n * (n + 1.0));
                sum = sum + term;
            }
            sum
        } else if self.elliptic {
            x - sine
        } else {
            sine - x
        };
        (self.gap * sine + cubic, self.gap + self.e * versine)
    }

    pub fn period(&self) -> Dd {
        assert!(self.elliptic);
        dd(2.0) * Dd::PI / self.mean_motion
    }

    /// Signed time to a half turn counted from the periapsis nearest to the
    /// start. Even counts are periapses and odd counts are apoapses.
    pub fn time_to_half_turn(&self, half_turns: i32) -> Dd {
        assert!(self.elliptic);
        (Dd::PI * dd(f64::from(half_turns)) - self.mean) / self.mean_motion
    }

    /// Kepler's equation at the elapsed time. Newton steps in double-double
    /// arithmetic start from a safeguarded binary64 solution. Returns the
    /// anomaly and the size of the last correction relative to it.
    fn solve(&self, seconds: Dd) -> (Dd, f64) {
        let mut mean = self.mean + self.mean_motion * seconds;
        if self.elliptic {
            let turn = dd(2.0) * Dd::PI;
            mean = mean - turn * dd((mean.0 / turn.0).round());
        }
        let e = self.e.0;
        let single = |x: f64| {
            if self.elliptic {
                x - e * x.sin() - mean.0
            } else {
                e * x.sinh() - x - mean.0
            }
        };
        let (mut lower, mut upper) = if self.elliptic {
            (mean.0 - e - 1e-9, mean.0 + e + 1e-9)
        } else {
            // e sinh H - H exceeds both (e - 1) sinh H and e H³/6 for H > 0.
            let size = mean.0.abs();
            let limit = (size / (e - 1.0)).asinh().min((6.0 * size / e).cbrt());
            let limit = limit * 1.001 + 1e-300;
            if mean.0 < 0.0 {
                (-limit, 0.0)
            } else {
                (0.0, limit)
            }
        };
        for _ in 0..60 {
            let middle = 0.5 * (lower + upper);
            if single(middle) < 0.0 {
                lower = middle;
            } else {
                upper = middle;
            }
        }
        let mut x = dd(0.5 * (lower + upper));
        let mut change = f64::INFINITY;
        for _ in 0..40 {
            let (value, slope) = self.kepler(x);
            let step = (value - mean) / slope;
            x = x - step;
            let previous = change;
            change = step.0.abs() / x.0.abs().max(1e-300);
            // Stop at the rounding floor of the remaining subtraction.
            if change <= 1e-29 || (change < 1e-20 && change >= 0.25 * previous) {
                break;
            }
        }
        (x, change)
    }

    fn state(&self, x: Dd) -> (Triple, Triple) {
        let (sine, versine) = self.sine_versine(x);
        let cosine = if self.elliptic {
            dd(1.0) - versine
        } else {
            dd(1.0) + versine
        };
        let radius = self.gap + self.e * versine;
        let speed = (self.mu / self.a).sqrt() / radius;
        (
            combine(
                self.p,
                self.a * (self.gap - versine),
                self.q,
                self.a * self.minor * sine,
            ),
            combine(self.p, -(speed * sine), self.q, speed * self.minor * cosine),
        )
    }
}

/// A converged reference endpoint.
#[derive(Clone, Copy, Debug)]
pub struct Reference {
    pub position: Triple,
    pub velocity: Triple,
    pub conic: Conic,
}

fn length(vector: Triple) -> f64 {
    dot(vector, vector).sqrt().value()
}

/// The endpoint of the exact represented inputs. Panics if the classical
/// solution has not converged far below binary64 precision.
pub fn reference(initial: InertialState, mu: f64, seconds: f64) -> Reference {
    endpoint(Conic::new(initial, mu), dd(seconds))
}

fn endpoint(conic: Conic, seconds: Dd) -> Reference {
    let (anomaly, change) = conic.solve(seconds);
    assert!(
        change <= 1e-20,
        "reference not converged: relative step {change:e} for {conic:?}"
    );
    let (position, velocity) = conic.state(anomaly);
    Reference {
        position,
        velocity,
        conic,
    }
}

impl Reference {
    /// Euclidean position and velocity errors of a computed state, separately.
    pub fn errors(&self, actual: InertialState) -> (f64, f64) {
        let (p, v) = (actual.position.0, actual.velocity.0);
        assert!(
            p.is_finite() && v.is_finite(),
            "non-finite result {actual:?}"
        );
        let difference = |a: Triple, b: Triple| length([0, 1, 2].map(|i| a[i] - b[i]));
        (
            difference(triple(p), self.position),
            difference(triple(v), self.velocity),
        )
    }

    pub fn radius(&self) -> f64 {
        length(self.position)
    }

    pub fn speed(&self) -> f64 {
        length(self.velocity)
    }

    /// The physical r · v before any rounding of the endpoint.
    pub fn radial_product(&self) -> f64 {
        dot(self.position, self.velocity).value()
    }

    pub fn rounded(&self) -> InertialState {
        let round = |t: Triple| Vector3::new(t[0].value(), t[1].value(), t[2].value());
        InertialState {
            position: Point3(round(self.position)),
            velocity: Velocity(round(self.velocity)),
        }
    }
}

/// r · v of the represented components of a returned state, free of the
/// rounding of a binary64 dot product.
pub fn returned_radial_product(actual: InertialState) -> f64 {
    dot(triple(actual.position.0), triple(actual.velocity.0)).value()
}

/// Absolute change of the exact endpoint when each input moves by one part in
/// 2^53 of its own vector length. Any binary64 result carries an error of this
/// order because the inputs themselves are rounded values.
pub fn conditioning(initial: InertialState, mu: f64, seconds: f64) -> (f64, f64) {
    const STEP: f64 = 1.0 / (1_u64 << 40) as f64;
    let (r, v) = (triple(initial.position.0), triple(initial.velocity.0));
    let base = endpoint(Conic::from_parts(r, v, dd(mu)), dd(seconds));
    let (size_r, size_v) = (length(r), length(v));
    let (mut position, mut velocity) = (0.0, 0.0);
    for input in 0..8 {
        let (mut r, mut v, mut mu, mut seconds) = (r, v, dd(mu), dd(seconds));
        match input {
            0..3 => r[input] = r[input] + dd(size_r * STEP),
            3..6 => v[input - 3] = v[input - 3] + dd(size_v * STEP),
            6 => mu = mu * dd(1.0 + STEP),
            _ => seconds = seconds * dd(1.0 + STEP),
        }
        let moved = endpoint(Conic::from_parts(r, v, mu), seconds);
        let change = |a: Triple, b: Triple| length([0, 1, 2].map(|i| a[i] - b[i]));
        position += change(moved.position, base.position);
        velocity += change(moved.velocity, base.velocity);
    }
    let scale = 0.5 * f64::EPSILON / STEP;
    (position * scale, velocity * scale)
}

/// A small deterministic generator (SplitMix64), identical on every platform.
pub struct Random(pub u64);

impl Random {
    pub fn bits(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform on [low, high).
    pub fn uniform(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * ((self.bits() >> 11) as f64 / (1_u64 << 53) as f64)
    }

    /// Log-uniform on [low, high).
    pub fn log_uniform(&mut self, low: f64, high: f64) -> f64 {
        self.uniform(low.ln(), high.ln()).exp()
    }

    pub fn sign(&mut self) -> f64 {
        if self.bits() >> 63 == 0 { 1.0 } else { -1.0 }
    }

    /// Two orthonormal vectors of a uniformly random basis, rounded to
    /// binary64, from a random unit quaternion.
    pub fn basis(&mut self) -> (Vector3, Vector3) {
        loop {
            let q = [0; 4].map(|_| self.uniform(-1.0, 1.0));
            let norm: f64 = q.iter().map(|x| x * x).sum();
            if !(0.01..=1.0).contains(&norm) {
                continue;
            }
            let s = 2.0 / norm;
            let [w, x, y, z] = q;
            return (
                Vector3::new(
                    1.0 - s * (y * y + z * z),
                    s * (x * y + w * z),
                    s * (x * z - w * y),
                ),
                Vector3::new(
                    s * (x * y - w * z),
                    1.0 - s * (x * x + z * z),
                    s * (y * z + w * x),
                ),
            );
        }
    }
}

pub fn state(position: Vector3, velocity: Vector3) -> InertialState {
    InertialState {
        position: Point3(position),
        velocity: Velocity(velocity),
    }
}

struct Known {
    mu: f64,
    initial: InertialState,
    seconds: f64,
    turns: Option<f64>,
    /// The nearest binary64 value of each state component and the remainder.
    endpoint: [(u64, u64); 6],
}

fn known_endpoints() -> [Known; 8] {
    let start = |r: [f64; 3], v: [f64; 3]| {
        state(
            Vector3::new(r[0], r[1], r[2]),
            Vector3::new(v[0], v[1], v[2]),
        )
    };
    [
        // Low Earth ellipse at its first apoapsis.
        Known {
            mu: 3.986_004_355_07e14,
            initial: start([6_771_000.0, 0.0, 0.0], [100.0, 7_700.0, 0.0]),
            seconds: 1_871.457_003_037_172,
            turns: Some(0.333_810_569),
            endpoint: [
                (0xc149_5915_6e57_b0a3, 0x3de6_1970_5ef9_4f42),
                (0x4157_2af1_d738_755b, 0x3db1_8868_36b2_8072),
                (0x8000_0000_0000_0000, 0x0000_0000_0000_0000),
                (0xc0b9_cf42_04b5_eb09, 0x3d5d_0ca7_1a32_d708),
                (0xc0ac_3d0a_ce92_72ed, 0xbd26_385b_7fbb_e206),
                (0x0000_0000_0000_0000, 0x0000_0000_0000_0000),
            ],
        },
        // Inclined lunar ellipse with e = 0.798 after thousands of turns.
        Known {
            mu: 4.902_800_118e12,
            initial: start([1.5e6, -9e5, 4e5], [900.0, 1_700.0, 1_100.0]),
            seconds: 5e8,
            turns: Some(6_700.951_01),
            endpoint: [
                (0xc14a_96f8_98da_dc09, 0xbdd6_c332_a1e0_c90e),
                (0xc13d_d738_467f_c32e, 0x3dc3_9e1f_0601_2070),
                (0xc142_f1af_1f99_e02a, 0x3dc0_e79f_acd1_bf44),
                (0x4091_5ecc_49f4_f9c8, 0xbd04_f3cb_a921_7e27),
                (0xc075_4466_167e_78cf, 0xbd0e_e9ec_12c0_7dcc),
                (0x407a_5e65_cef8_00af, 0xbd11_0bc6_c970_b412),
            ],
        },
        // Eccentricity 1e-14, backwards over several turns.
        Known {
            mu: 1.0,
            initial: start([1.0, 0.0, 0.0], [1e-14, 1.0, 0.0]),
            seconds: -20.0,
            turns: Some(-3.183_098_86),
            endpoint: [
                (0x3fda_1e04_3964_a73a, 0xbc76_b72e_736e_280c),
                (0xbfed_36d8_f55d_3cc0, 0xbc85_6b4a_2904_4f86),
                (0x0000_0000_0000_0000, 0x0000_0000_0000_0000),
                (0x3fed_36d8_f55d_3d65, 0x3c8e_a602_0b60_e9b0),
                (0x3fda_1e04_3964_a77d, 0xbc6e_dc7a_80c3_136e),
                (0x8000_0000_0000_0000, 0x0000_0000_0000_0000),
            ],
        },
        // 1 - e = 1.3e-7.
        Known {
            mu: 1.0,
            initial: start([1.0, 0.0, 0.0], [0.5, 1.322_875_6, 0.0]),
            seconds: 1e10,
            turns: Some(0.089_631_793_2),
            endpoint: [
                (0xc153_50a3_aab5_0e15, 0xbded_fed7_c77c_8044),
                (0x4151_0d41_9caf_6a94, 0xbdda_4e6d_d01a_01b4),
                (0x8000_0000_0000_0000, 0x0000_0000_0000_0000),
                (0xbf32_fc28_a94b_ed86, 0xbbcf_3b6f_3bf9_09ca),
                (0x3f30_be4a_9884_a790, 0xbbd7_626a_d908_5cd0),
                (0x8000_0000_0000_0000, 0x0000_0000_0000_0000),
            ],
        },
        // e - 1 = 1.4e-6.
        Known {
            mu: 1.0,
            initial: start([0.0, 1.0, 0.0], [-1.414_213_7, 0.0, 1e-3]),
            seconds: 1e8,
            turns: None,
            endpoint: [
                (0xc095_699c_2ce0_4330, 0x3d3f_bb0b_05a6_d52a),
                (0xc116_c2a3_1d5e_0065, 0x3d9f_77a0_3cb5_5f84),
                (0x3fef_0237_f1c0_623f, 0xbc89_5de4_51ce_9e8e),
                (0xbed8_25a7_54f5_910d, 0xbb79_27a6_e0b9_712e),
                (0xbf65_4991_986e_9922, 0xbc03_883d_562a_159a),
                (0x3e31_7bfe_b2a2_f7c9, 0xbad7_bc3f_04c0_cdea),
            ],
        },
        // Slow lunar flyby with e = 1.060.
        Known {
            mu: 4.902_800_118e12,
            initial: start([2e7, 0.0, 0.0], [-755.0, 235.0, 0.0]),
            seconds: 39_915.0,
            turns: None,
            endpoint: [
                (0x4133_6b3b_8883_bff6, 0xbdbe_36c8_f007_5b3e),
                (0xc172_d158_b148_5c6c, 0xbe00_58c1_5655_e368),
                (0x0000_0000_0000_0000, 0x0000_0000_0000_0000),
                (0x4071_dfc6_e85a_c2f7, 0xbd15_161d_735f_92d1),
                (0xc087_2812_6b08_4326, 0x3cfc_3817_ad81_3470),
                (0x0000_0000_0000_0000, 0x0000_0000_0000_0000),
            ],
        },
        // Nearly radial plunge that ends close to its periapsis.
        Known {
            mu: 1.0,
            initial: start([1.0, 0.0, 0.0], [-2.15, 3e-3, 0.0]),
            seconds: 0.36,
            turns: None,
            endpoint: [
                (0x3f99_9269_c9f4_a6f3, 0xbbbb_12d0_c6f0_0a4f),
                (0xbf4b_9bed_2226_0112, 0xbbeb_405e_0d3d_01d5),
                (0x0000_0000_0000_0000, 0x0000_0000_0000_0000),
                (0x4022_2e22_0e56_567f, 0x3cc2_f5f7_acfd_5f4a),
                (0xbfc7_e152_8981_33fd, 0x3c63_659c_7dd5_e15c),
                (0x0000_0000_0000_0000, 0x0000_0000_0000_0000),
            ],
        },
        // Nearly radial start at 4e-10 of the circular speed, in oblique axes.
        // The semi-minor axis is about 2e-26 of the starting radius.
        Known {
            mu: 1.0,
            initial: start([0.6, -0.4, -0.7], [2.4e-10, -1.6e-10, -2.8e-10]),
            seconds: 3e-10,
            turns: Some(1.340_433_73e-10),
            endpoint: [
                (0x3fe3_3333_3333_3333, 0x3bea_cca7_45b7_5e4f),
                (0xbfd9_9999_9999_999a, 0xbbe1_ddc4_d924_e98a),
                (0xbfe6_6666_6666_6666, 0xbbef_4418_7c00_98b3),
                (0x3dd1_39c5_d098_fda2, 0xba53_9f29_40bc_dab9),
                (0xbdc6_f7b2_6b76_a780, 0x3a6d_878e_41a2_7af3),
                (0xbdd4_18bc_1e07_d294, 0xb9d8_d060_8732_dd99),
            ],
        },
    ]
}

#[test]
fn reference_matches_multiple_precision_endpoints() {
    for (index, known) in known_endpoints().into_iter().enumerate() {
        let computed = reference(known.initial, known.mu, known.seconds);
        let parts = known
            .endpoint
            .map(|(head, tail)| Dd(f64::from_bits(head), f64::from_bits(tail)));
        let difference = |a: Triple, b: &[Dd]| length([0, 1, 2].map(|i| a[i] - b[i]));
        let position = difference(computed.position, &parts[..3]) / computed.radius();
        let velocity = difference(computed.velocity, &parts[3..]) / computed.speed();
        // The arithmetic resolves about 1e-32 of the local circular speed.
        // A much smaller speed cannot be known to the same relative accuracy.
        let circular = (known.mu / computed.radius()).sqrt();
        let limit = (1e-32 * circular / computed.speed()).max(1e-24);
        assert!(
            position < 1e-24 && velocity < limit,
            "endpoint {index}: relative differences {position:e}, {velocity:e}"
        );
        // One representable step in one component must be visible.
        let mut moved = computed.rounded();
        moved.position.0.x = moved.position.0.x.next_up();
        let exact = computed.errors(computed.rounded()).0;
        assert!(computed.errors(moved).0 > exact, "endpoint {index}");
        if let Some(turns) = known.turns {
            let measured = known.seconds / computed.conic.period().value();
            assert!((measured / turns - 1.0).abs() < 1e-8, "endpoint {index}");
        }
    }
}

#[test]
fn reference_locates_apsides_and_scales_input_rounding() {
    let initial = state(
        Vector3::new(6_771_000.0, 0.0, 0.0),
        Vector3::new(100.0, 7_700.0, 0.0),
    );
    let mu = 3.986_004_355_07e14;
    let conic = Conic::new(initial, mu);
    let (a, e) = (conic.a.value(), conic.e.value());
    for half_turn in -3..=4 {
        let seconds = conic.time_to_half_turn(half_turn).value();
        let apsis = reference(initial, mu, seconds);
        let side = if half_turn % 2 == 0 { -1.0 } else { 1.0 };
        assert!((apsis.radius() / (a * (1.0 + side * e)) - 1.0).abs() < 1e-15);
        // Within half a time step of the apsis the radial speed is below the
        // acceleration times that step.
        let step = seconds.abs() * f64::EPSILON;
        assert!((apsis.radial_product() / apsis.radius()).abs() < 9.0 * step);
        // One part in 2^53 of each input, over less than two turns.
        let (position, velocity) = conditioning(initial, mu, seconds);
        assert!((1e-10..1e-7).contains(&position), "{position:e} m");
        assert!((1e-13..1e-10).contains(&velocity), "{velocity:e} m/s");
    }
}
