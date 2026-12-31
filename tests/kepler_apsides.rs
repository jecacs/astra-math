//! Arrivals at and near the apsides of bound orbits.
//!
//! The radial speed is zero at an apsis, so its sign cannot be certified
//! there, while position and velocity are determined to rounding. A bound arc
//! must compute around it in every inertial basis and for either sign of
//! time, subject to the protected signed cases. These include distant
//! apoapses from starts with α = 2 - |r₀||v₀|²/μ <= 2⁻⁸ and short arcs whose
//! change in radius can round away.

#[path = "kepler_oracle.rs"]
mod oracle;

use astra_math::geometry::Vector3;
use astra_math::kepler::{InertialState, propagate};
use oracle::{Conic, Random, reference, returned_radial_product, state};
use std::f64::consts::{PI, TAU};
use std::fmt::Display;

const EARTH: f64 = 3.986_004_355_07e14;
const MOON: f64 = 4.902_800_118e12;
const SUN: f64 = 1.327_124_400_412_794_2e20;
const AU: f64 = 149_597_870_700.0;

/// Euclidean position error in metres and velocity error in metres per second.
type Budget = (f64, f64);
const CLOSE: Budget = (1e-3, 1e-6);
const LONG: Budget = (1e-2, 1e-5);
const SOLAR: Budget = (1.0, 1e-5);
/// Relative budget of each vector for generic resolved arcs.
const RESOLVED: f64 = 1e-8;

fn planar(x: f64, y: f64) -> Vector3 {
    Vector3::new(x, y, 0.0)
}

fn mirrored(initial: InertialState) -> InertialState {
    state(initial.position.0, -initial.velocity.0)
}

/// The same planar state expressed in another orthonormal basis.
fn tilted(initial: InertialState, (a, b): (Vector3, Vector3)) -> InertialState {
    let turn = |v: Vector3| a * v.x + b * v.y;
    state(turn(initial.position.0), turn(initial.velocity.0))
}

fn computed(initial: InertialState, mu: f64, seconds: f64, label: impl Display) -> InertialState {
    let actual = propagate(initial, mu, seconds).unwrap_or_else(|error| {
        panic!(
            "{label}: {error:?} at {seconds:?} s ({:016x}) from {initial:?}",
            seconds.to_bits()
        )
    });
    assert!(actual.position.0.is_finite() && actual.velocity.0.is_finite());
    actual
}

/// Angular momentum, with its direction, and energy. Rounding of a state
/// built from the largest radius and speed on the arc bounds both changes.
fn assert_conserved(initial: InertialState, actual: InertialState, mu: f64, label: impl Display) {
    let (r0, r1) = (initial.position.0.norm(), actual.position.0.norm());
    let (v0, v1) = (initial.velocity.0.norm(), actual.velocity.0.norm());
    let momentum = |s: InertialState| s.position.0.cross(s.velocity.0);
    let change = (momentum(actual) - momentum(initial)).norm();
    let limit = 32.0 * f64::EPSILON * r0.max(r1) * v0.max(v1);
    assert!(
        change <= limit,
        "{label}: angular momentum changed by {change:e}, limit {limit:e} m²/s"
    );
    let change = 0.5 * (v1 * v1 - v0 * v0) - (mu / r1 - mu / r0);
    let slope = mu / r0.min(r1) * (r0.max(r1) / r0.min(r1));
    let limit = 32.0 * f64::EPSILON * (v0.max(v1).powi(2) + slope);
    assert!(
        change.abs() <= limit,
        "{label}: energy changed by {change:e}, limit {limit:e} J/kg"
    );
}

fn assert_endpoint(
    initial: InertialState,
    mu: f64,
    seconds: f64,
    budget: Budget,
    label: impl Display,
) {
    let actual = computed(initial, mu, seconds, &label);
    let (position, velocity) = reference(initial, mu, seconds).errors(actual);
    assert!(
        position <= budget.0,
        "{label}: position error {position:e} m exceeds {:e}",
        budget.0
    );
    assert!(
        velocity <= budget.1,
        "{label}: velocity error {velocity:e} m/s exceeds {:e}",
        budget.1
    );
    assert_conserved(initial, actual, mu, label);
}

fn assert_resolved(initial: InertialState, mu: f64, seconds: f64, label: impl Display) {
    let expected = reference(initial, mu, seconds);
    let budget = (RESOLVED * expected.radius(), RESOLVED * expected.speed());
    assert_endpoint(initial, mu, seconds, budget, label);
}

fn ulps(seconds: f64, steps: i64) -> f64 {
    let magnitude = seconds.abs().to_bits() as i64 + steps;
    f64::from_bits(magnitude as u64).copysign(seconds)
}

/// The instant itself, its representable neighbours and fixed offsets.
fn neighbourhood(seconds: f64) -> [f64; 11] {
    [
        seconds,
        ulps(seconds, -1),
        ulps(seconds, 1),
        ulps(seconds, -40),
        ulps(seconds, 40),
        ulps(seconds, -2000),
        ulps(seconds, 2000),
        seconds - 1e-9,
        seconds + 1e-9,
        seconds - 1e-6,
        seconds + 1e-6,
    ]
}

struct Apsis {
    seconds: f64,
    position: Vector3,
    velocity: Vector3,
}

fn apsis(seconds: f64, [x, y, vx, vy]: [f64; 4]) -> Apsis {
    Apsis {
        seconds,
        position: planar(x, y),
        velocity: planar(vx, vy),
    }
}

/// Three low Earth ellipses that start away from their apsides, with the
/// apoapsis and periapsis before and after the start. The seconds are the
/// binary64 values nearest each event. The endpoints at those exact values
/// were computed at 500 bits and separately with 110 decimal digits. Both
/// programs agree to 30 digits before rounding.
fn named_ellipses() -> [(&'static str, InertialState, [Apsis; 4]); 3] {
    [
        (
            "e = 0.0149",
            state(planar(6_771_000.0, 0.0), planar(100.0, 7_700.0)),
            [
                apsis(
                    -3_734.887_347_413_182,
                    [
                        -3_322_410.862_051_086_5,
                        6_073_287.362_820_948_5,
                        -6_607.257_884_378_319,
                        -3_614.521_107_269_792_5,
                    ],
                ),
                apsis(
                    -931.715_172_188_005,
                    [
                        3_224_797.082_215_433_5,
                        -5_894_851.714_694_314,
                        6_807.257_884_378_319,
                        3_723.931_733_297_139_5,
                    ],
                ),
                apsis(
                    1_871.457_003_037_172,
                    [
                        -3_322_410.862_051_086,
                        6_073_287.362_820_948_5,
                        -6_607.257_884_378_32,
                        -3_614.521_107_269_791_6,
                    ],
                ),
                apsis(
                    4_674.629_178_262_349,
                    [
                        3_224_797.082_215_436,
                        -5_894_851.714_694_313,
                        6_807.257_884_378_318_5,
                        3_723.931_733_297_142,
                    ],
                ),
            ],
        ),
        (
            "e = 0.125",
            state(planar(7e6, 0.0), planar(100.0, 8_000.0)),
            [
                apsis(
                    -3_653.780_712_906_715,
                    [
                        -8_931_443.954_284_13,
                        1_012_480.305_389_705_3,
                        -701.755_435_982_726,
                        -6_190.430_878_239_65,
                    ],
                ),
                apsis(
                    -98.676_600_324_225_63,
                    [
                        6_950_542.348_839_256,
                        -787_922.678_124_324_2,
                        901.755_435_982_726_8,
                        7_954.701_038_703_935,
                    ],
                ),
                apsis(
                    3_456.427_512_258_264,
                    [
                        -8_931_443.954_284_13,
                        1_012_480.305_389_706_2,
                        -701.755_435_982_726_7,
                        -6_190.430_878_239_65,
                    ],
                ),
                apsis(
                    7_011.531_624_840_753_5,
                    [
                        6_950_542.348_839_256,
                        -787_922.678_124_324_7,
                        901.755_435_982_727_1,
                        7_954.701_038_703_935,
                    ],
                ),
            ],
        ),
        (
            "e = 0.029",
            state(planar(7e6, 0.0), planar(200.0, 7_500.0)),
            [
                apsis(
                    -4_643.409_014_752_177,
                    [
                        2_986_480.386_044_993_5,
                        6_464_995.567_556_252,
                        -6_692.511_276_389_941_5,
                        3_091.580_411_999_964_3,
                    ],
                ),
                apsis(
                    -1_778.564_994_922_072_6,
                    [
                        -2_818_050.318_348_855,
                        -6_100_385.893_176_042,
                        7_092.511_276_389_941,
                        -3_276.358_907_504_729,
                    ],
                ),
                apsis(
                    1_086.279_024_908_032_4,
                    [
                        2_986_480.386_044_996_3,
                        6_464_995.567_556_251,
                        -6_692.511_276_389_94,
                        3_091.580_411_999_968,
                    ],
                ),
                // More than half a period ahead, so a turn is removed first.
                apsis(
                    3_951.123_044_738_137_7,
                    [
                        -2_818_050.318_348_855_2,
                        -6_100_385.893_176_042,
                        7_092.511_276_389_941,
                        -3_276.358_907_504_729,
                    ],
                ),
            ],
        ),
    ]
}

#[test]
fn named_ellipses_match_decimal_endpoints_at_both_apsides() {
    for (name, initial, apsides) in named_ellipses() {
        for apsis in apsides {
            for sign in [1.0, -1.0] {
                let start = if sign > 0.0 {
                    initial
                } else {
                    mirrored(initial)
                };
                let actual = computed(start, EARTH, sign * apsis.seconds, name);
                let position = (actual.position.0 - apsis.position).norm();
                let velocity = (actual.velocity.0 - apsis.velocity * sign).norm();
                assert!(
                    position <= CLOSE.0 && velocity <= CLOSE.1,
                    "{name} at {} s, sign {sign}: errors {position:e} m, {velocity:e} m/s",
                    apsis.seconds
                );
                assert_conserved(start, actual, EARTH, name);
            }
        }
    }
}

#[test]
fn named_ellipses_compute_around_both_apsides_in_tilted_bases() {
    let mut random = Random(1);
    let bases = [
        (planar(1.0, 0.0), planar(0.0, 1.0)),
        random.basis(),
        random.basis(),
        random.basis(),
    ];
    for (name, initial, apsides) in named_ellipses() {
        for (index, basis) in bases.into_iter().enumerate() {
            let initial = tilted(initial, basis);
            for apsis in &apsides {
                for seconds in neighbourhood(apsis.seconds) {
                    let label = format_args!("{name}, basis {index}");
                    assert_endpoint(initial, EARTH, seconds, CLOSE, label);
                    assert_endpoint(mirrored(initial), EARTH, -seconds, CLOSE, label);
                }
            }
        }
    }
}

#[test]
fn every_representable_time_around_an_apsis_computes() {
    for (name, initial, apsides) in named_ellipses() {
        for apsis in &apsides[2..] {
            // The endpoint moves linearly over 2,000 steps of the clock. The
            // neglected quadratic terms are below 1e-17 m.
            let radius = apsis.position.norm();
            let acceleration = apsis.position * (-EARTH / (radius * radius * radius));
            for steps in -2000..=2000 {
                let seconds = ulps(apsis.seconds, steps);
                let elapsed = seconds - apsis.seconds;
                let actual = computed(initial, EARTH, seconds, name);
                let position = apsis.position + apsis.velocity * elapsed;
                let velocity = apsis.velocity + acceleration * elapsed;
                assert!((actual.position.0 - position).norm() <= CLOSE.0);
                assert!((actual.velocity.0 - velocity).norm() <= CLOSE.1);
            }
        }
    }
}

struct Transfer {
    name: &'static str,
    mu: f64,
    start: f64,
    end: f64,
    budget: Budget,
}

impl Transfer {
    fn semi_major(&self) -> f64 {
        0.5 * (self.start + self.end)
    }

    fn speed_at(&self, radius: f64) -> f64 {
        (self.mu * (2.0 / radius - 1.0 / self.semi_major())).sqrt()
    }

    fn half_period(&self) -> f64 {
        let a = self.semi_major();
        PI * (a * a * a / self.mu).sqrt()
    }

    fn departure(&self, (a, b): (Vector3, Vector3)) -> InertialState {
        state(a * self.start, b * self.speed_at(self.start))
    }

    /// The opposite apsis in closed form, after either sign of half a period.
    fn assert_arrival(&self, basis: (Vector3, Vector3), label: impl Display) {
        let initial = self.departure(basis);
        for sign in [1.0, -1.0] {
            let actual = computed(initial, self.mu, sign * self.half_period(), &label);
            let position = basis.0 * -self.end;
            let velocity = basis.1 * -self.speed_at(self.end);
            let position = (actual.position.0 - position).norm();
            let velocity = (actual.velocity.0 - velocity).norm();
            assert!(
                position <= self.budget.0 && velocity <= self.budget.1,
                "{} {label}, sign {sign}: errors {position:e} m, {velocity:e} m/s",
                self.name
            );
            assert_conserved(initial, actual, self.mu, &label);
        }
    }
}

const LUNAR_TRANSFER: Transfer = Transfer {
    name: "lunar transfer",
    mu: MOON,
    start: 1_837_400.0,
    end: 1_937_400.0,
    budget: CLOSE,
};
const EARTH_TRANSFER: Transfer = Transfer {
    name: "Earth-only transfer",
    mu: EARTH,
    start: 6_771_000.0,
    end: 384_400_000.0,
    budget: LONG,
};
const SOLAR_TRANSFER: Transfer = Transfer {
    name: "solar transfer",
    mu: SUN,
    start: AU,
    end: 1.524 * AU,
    budget: SOLAR,
};

#[test]
fn lunar_transfer_arrives_in_every_planar_orientation() {
    let turned = |c: f64, s: f64| (planar(c, s), planar(-s, c));
    for degree in 0..360 {
        let (s, c) = f64::from(degree).to_radians().sin_cos();
        LUNAR_TRANSFER.assert_arrival(turned(c, s), format_args!("at {degree} degrees"));
    }
    for (c, s) in [(20.0 / 29.0, 21.0 / 29.0), (21.0 / 29.0, 20.0 / 29.0)] {
        LUNAR_TRANSFER.assert_arrival(turned(c, s), format_args!("along ({c}, {s})"));
    }
}

#[test]
fn named_transfers_arrive_in_tilted_bases() {
    assert!((SOLAR_TRANSFER.half_period() - 22_370_268.978).abs() < 1e-3);
    assert!((EARTH_TRANSFER.half_period() - 430_413.585).abs() < 1e-3);
    let mut random = Random(1);
    for index in 0..64 {
        let basis = random.basis();
        for transfer in [&LUNAR_TRANSFER, &EARTH_TRANSFER, &SOLAR_TRANSFER] {
            transfer.assert_arrival(basis, format_args!("basis {index}"));
            let initial = transfer.departure(basis);
            for seconds in neighbourhood(transfer.half_period()) {
                let label = format_args!("{} basis {index}", transfer.name);
                assert_endpoint(initial, transfer.mu, seconds, transfer.budget, label);
            }
        }
    }
    // The rounded components of an oblique basis rarely lose the sign of the
    // tiny radial product on this eccentric orbit. In these bases they do.
    for (a, b) in [
        (
            Vector3::new(
                0.503_629_218_511_969_7,
                -0.751_418_366_083_306_4,
                -0.426_295_729_950_133_4,
            ),
            Vector3::new(
                -0.332_298_660_841_028_66,
                -0.623_971_281_548_058_5,
                0.707_274_656_556_088_1,
            ),
        ),
        (
            Vector3::new(
                -0.145_241_948_187_832_65,
                0.883_428_339_649_694_5,
                0.445_487_536_515_206_2,
            ),
            Vector3::new(
                -0.407_504_934_664_269_35,
                0.356_883_390_165_905_87,
                -0.840_579_546_532_01,
            ),
        ),
    ] {
        EARTH_TRANSFER.assert_arrival((a, b), "chosen basis");
    }
}

/// The four starting directions of the circular chains, with the rounding
/// that a caller gets from scaling small integers.
fn chain_bases() -> [(Vector3, Vector3); 4] {
    let third = 1.0 / 3.0;
    [
        (
            Vector3::new(2.0, 1.0, 2.0) * third,
            Vector3::new(-1.0, -2.0, 2.0) * third,
        ),
        (planar(3.0, 4.0) * 0.2, planar(-4.0, 3.0) * 0.2),
        (Vector3::new(0.6, 0.0, 0.8), planar(0.0, 1.0)),
        (planar(1.0, 0.0), planar(0.0, 1.0)),
    ]
}

/// Feeds every result into the next step. Each step may add a few roundings,
/// so the drift of each invariant is held to 4ε per step.
fn assert_chain(mu: f64, radius: f64, step: f64, count: u32, basis: (Vector3, Vector3)) {
    let speed = (mu / radius).sqrt();
    let (a, b) = basis;
    let initial = state(a * radius, b * speed);
    let normal = initial.position.0.cross(initial.velocity.0);
    let energy = |s: InertialState| 0.5 * s.velocity.0.dot(s.velocity.0) - mu / s.position.0.norm();
    let mut current = initial;
    for index in 1..=count {
        current = computed(current, mu, step, format_args!("step {index} of {step} s"));
        let limit = 4.0 * f64::EPSILON * f64::from(index + 2);
        let drift = current.position.0.norm() / initial.position.0.norm() - 1.0;
        assert!(drift.abs() <= limit, "step {index}: radius drift {drift:e}");
        let drift = energy(current) / energy(initial) - 1.0;
        assert!(drift.abs() <= limit, "step {index}: energy drift {drift:e}");
        let momentum = current.position.0.cross(current.velocity.0);
        let drift = (momentum - normal).norm() / normal.norm();
        assert!(drift <= limit, "step {index}: momentum drift {drift:e}");
    }
    let (sine, cosine) = (speed / radius * step * f64::from(count)).sin_cos();
    let position = (a * cosine + b * sine) * radius;
    let velocity = (b * cosine - a * sine) * speed;
    assert!((current.position.0 - position).norm() <= CLOSE.0);
    assert!((current.velocity.0 - velocity).norm() <= CLOSE.1);
}

#[test]
fn circular_motion_continues_when_each_step_feeds_the_next() {
    for basis in chain_bases() {
        assert_chain(EARTH, 6_771_000.0, 1.0 / 60.0, 2_400, basis);
    }
    // One-second steps around the Moon in the least favourable direction.
    assert_chain(MOON, 1_937_400.0, 1.0, 9_000, chain_bases()[1]);
}

#[test]
fn nearly_circular_orbits_compute_at_arbitrary_times() {
    let radius = 6_771_000.0;
    let speed = (EARTH / radius).sqrt();
    let mut random = Random(7);
    // Eccentricities from 0 and 1.4e-14 up to 1.3e-9.
    for radial in [0.0, 1.1e-10, -1.1e-10, 1e-9, 1e-8, -1e-7, 7e-7, 1e-5] {
        for index in 0..60 {
            let initial = state(planar(radius, 0.0), planar(radial, speed));
            let initial = if index % 2 == 0 {
                initial
            } else {
                tilted(initial, random.basis())
            };
            let seconds = random.sign() * random.uniform(60.0, 2_700.0);
            let label = format_args!("radial speed {radial} m/s");
            assert_endpoint(initial, EARTH, seconds, CLOSE, label);
        }
    }
}

/// An ellipse with the given periapsis distance and eccentricity in a random
/// basis, at the given eccentric anomaly.
fn ellipse_at(
    mu: f64,
    periapsis: f64,
    e: f64,
    anomaly: f64,
    (p, q): (Vector3, Vector3),
) -> InertialState {
    let a = periapsis / (1.0 - e);
    let minor = ((1.0 - e) * (1.0 + e)).sqrt();
    let (sine, cosine) = anomaly.sin_cos();
    let speed = (mu / a).sqrt() / (1.0 - e * cosine);
    state(
        p * (a * (cosine - e)) + q * (a * minor * sine),
        p * (-speed * sine) + q * (speed * minor * cosine),
    )
}

#[test]
fn random_ellipses_compute_at_and_around_both_apsides() {
    let mut random = Random(3);
    for index in 0..120 {
        let (mu, body) = [(EARTH, 6.5e6), (MOON, 1.75e6), (SUN, 7e9)][index % 3];
        let periapsis = random.log_uniform(body, 10.0 * body);
        let e = random.uniform(0.001, 0.97);
        let anomaly = random.uniform(-3.0, 3.0);
        let initial = ellipse_at(mu, periapsis, e, anomaly, random.basis());
        let conic = Conic::new(initial, mu);
        for half_turn in -2..=3 {
            let seconds = conic.time_to_half_turn(half_turn).value();
            for seconds in [
                seconds,
                ulps(seconds, random.uniform(-2000.0, 2000.0) as i64),
                seconds + random.sign() * 1e-9,
                seconds + random.sign() * 1e-6,
            ] {
                let label = format_args!("ellipse {index}, e = {e}, half turn {half_turn}");
                assert_resolved(initial, mu, seconds, label);
            }
        }
    }
}

#[test]
fn circles_meet_their_budgets_in_tilted_bases() {
    let mut random = Random(5);
    for (mu, radius, turns) in [
        (
            EARTH,
            6_771_000.0,
            [(0.25, CLOSE), (10.0, LONG), (10.25, LONG)],
        ),
        (
            MOON,
            1_937_400.0,
            [(0.25, CLOSE), (10.0, LONG), (10.25, LONG)],
        ),
        (SUN, AU, [(0.25, SOLAR), (10.0, SOLAR), (10.25, SOLAR)]),
    ] {
        let speed = (mu / radius).sqrt();
        let period = TAU * radius / speed;
        for (a, b) in chain_bases()
            .into_iter()
            .chain((0..8).map(|_| random.basis()))
        {
            let initial = state(a * radius, b * speed);
            for seconds in [1.0 / 60.0, 1000.0 / 60.0] {
                assert_endpoint(initial, mu, seconds, CLOSE, "short start");
                assert_endpoint(initial, mu, -seconds, CLOSE, "short reversed start");
            }
            for (count, budget) in turns {
                for sign in [1.0, -1.0] {
                    let label = format_args!("{} turns", sign * count);
                    assert_endpoint(initial, mu, sign * count * period, budget, label);
                }
            }
        }
    }
}

/// Largest α of a start whose distant apoapsis needs a certified radial sign.
const NEAR_ESCAPE: f64 = 1.0 / 256.0;

struct Start {
    name: &'static str,
    mu: f64,
    initial: InertialState,
    /// The first and second apoapsis.
    apsides: [Apsis; 2],
}

/// Ballistic starts at 4% to 23% of the local circular speed. 1 - e² is 0.0018,
/// 0.0070, 0.0146, 0.0050 and 0.0020. The endpoints at the binary64 times were
/// computed at 500 bits and separately with 110 decimal digits.
fn slow_and_steep_starts() -> [Start; 5] {
    let moon = |x, y| state(planar(1_737_400.0, 0.0), planar(x, y));
    [
        Start {
            name: "lunar hop at (50, 50) m/s",
            mu: MOON,
            initial: moon(50.0, 50.0),
            apsides: [
                apsis(
                    30.829_540_199_341_34,
                    [
                        1_738_169.941_309_967,
                        1_541.248_954_280_285,
                        -0.044_315_719_463_971_9,
                        49.977_812_660_236_445,
                    ],
                ),
                apsis(
                    2_331.423_044_541_737_5,
                    [
                        1_738_169.941_309_967,
                        1_541.248_954_280_291_9,
                        -0.044_315_719_464_191_65,
                        49.977_812_660_236_445,
                    ],
                ),
            ],
        },
        Start {
            name: "steep lunar arc at (300, 100) m/s",
            mu: MOON,
            initial: moon(300.0, 100.0),
            apsides: [
                apsis(
                    189.386_279_064_327_28,
                    [
                        1_765_555.053_729_548_1,
                        18_836.485_966_174_94,
                        -1.049_754_497_979_099_8,
                        98.394_114_614_078_62,
                    ],
                ),
                apsis(
                    2_549.367_373_348_582_5,
                    [
                        1_765_555.053_729_548_1,
                        18_836.485_966_174_95,
                        -1.049_754_497_979_316,
                        98.394_114_614_078_62,
                    ],
                ),
            ],
        },
        Start {
            name: "steep lunar arc at (300, 145) m/s",
            mu: MOON,
            initial: moon(300.0, 145.0),
            apsides: [
                apsis(
                    190.139_784_093_951_36,
                    [
                        1_765_554.734_554_275_9,
                        27_420.409_972_637_99,
                        -2.215_514_773_797_147,
                        142.653_322_917_335_71,
                    ],
                ),
                apsis(
                    2_557.178_344_303_026,
                    [
                        1_765_554.734_554_275_9,
                        27_420.409_972_637_99,
                        -2.215_514_773_797_178_5,
                        142.653_322_917_335_71,
                    ],
                ),
            ],
        },
        Start {
            name: "steep arc from the Earth at (1500, 400) m/s",
            mu: EARTH,
            initial: state(planar(6_371_000.0, 0.0), planar(1_500.0, 400.0)),
            apsides: [
                apsis(
                    156.894_495_081_814_97,
                    [
                        6_487_658.824_073_017,
                        62_376.521_793_137_71,
                        -3.776_353_139_210_032,
                        392.771_030_864_158_55,
                    ],
                ),
                apsis(
                    1_999.136_086_104_580_7,
                    [
                        6_487_658.824_073_017,
                        62_376.521_793_137_734,
                        -3.776_353_139_210_449_2,
                        392.771_030_864_158_55,
                    ],
                ),
            ],
        },
        Start {
            name: "slow drop from 50000 km at (5, 10) m/s",
            mu: MOON,
            initial: state(planar(5e7, 0.0), planar(5.0, 10.0)),
            apsides: [
                apsis(
                    2_552.600_298_863_752_4,
                    [
                        50_006_374.715_042_97,
                        25_524.916_038_970_016,
                        -0.005_103_680_414_439_844,
                        9.998_722_614_430_505,
                    ],
                ),
                apsis(
                    357_597.389_244_130_1,
                    [
                        50_006_374.715_042_97,
                        25_524.916_038_970_25,
                        -0.005_103_680_414_485_872,
                        9.998_722_614_430_505,
                    ],
                ),
            ],
        },
    ]
}

#[test]
fn slow_and_steep_starts_match_decimal_endpoints() {
    for start in slow_and_steep_starts() {
        for apsis in start.apsides {
            for sign in [1.0, -1.0] {
                let initial = if sign > 0.0 {
                    start.initial
                } else {
                    mirrored(start.initial)
                };
                let actual = computed(initial, start.mu, sign * apsis.seconds, start.name);
                let position = (actual.position.0 - apsis.position).norm();
                let velocity = (actual.velocity.0 - apsis.velocity * sign).norm();
                assert!(
                    position <= CLOSE.0 && velocity <= CLOSE.1,
                    "{} at {} s, sign {sign}: errors {position:e} m, {velocity:e} m/s",
                    start.name,
                    apsis.seconds
                );
                assert_conserved(initial, actual, start.mu, start.name);
            }
        }
    }
}

#[test]
fn no_window_around_a_slow_apoapsis_is_refused() {
    // Offsets of one representable step to 15 ns from the last start above.
    let [.., drop] = slow_and_steep_starts();
    let apoapsis = drop.apsides[0].seconds;
    for exponent in 0..=15 {
        for steps in [1_i64 << exponent, -(1_i64 << exponent)] {
            let seconds = ulps(apoapsis, steps);
            let label = format_args!("{steps} steps from the apoapsis");
            assert_endpoint(drop.initial, drop.mu, seconds, CLOSE, label);
            assert_endpoint(mirrored(drop.initial), drop.mu, -seconds, CLOSE, label);
        }
    }
}

#[test]
fn a_minute_arc_from_an_outer_start_keeps_an_accurate_signed_state() {
    // An oblique start at apoapsis, α = 1.9995, moved by 1.2e-15 s. The
    // physical r·v is -3e-35 m²/s, far below ε|r||v| = 3e-16 m²/s.
    // The tiny sign must not prevent an accurate orbital state.
    let bits = |b: [u64; 3]| {
        let [x, y, z] = b.map(f64::from_bits);
        Vector3::new(x, y, z)
    };
    let initial = state(
        bits([
            0x4098_0206_532d_6b6b,
            0x40ab_d686_d1f7_632f,
            0xc093_0ad3_bd3a_85ea,
        ]),
        bits([
            0xbf32_4957_7c23_066f,
            0x3f0b_1074_bc2f_ca42,
            0xbf2a_53cd_6230_de00,
        ]),
    );
    let conic = Conic::new(initial, 1.0);
    assert!(initial.position.0.norm() > conic.a.value());
    let seconds = f64::from_bits(0x3cd5_aaf2_a31d_9283);
    for (start, seconds) in [(initial, seconds), (mirrored(initial), -seconds)] {
        let actual = computed(start, 1.0, seconds, "minute arc");
        assert!(returned_radial_product(actual) * seconds.signum() < 0.0);
        let expected = reference(start, 1.0, seconds);
        let (position, velocity) = expected.errors(actual);
        assert!(position <= 4.0 * f64::EPSILON * expected.radius());
        assert!(velocity <= 4.0 * f64::EPSILON * expected.speed());
    }
}

#[test]
fn slow_and_steep_starts_compute_around_their_apoapsis_in_tilted_bases() {
    let mut random = Random(37);
    for start in slow_and_steep_starts() {
        for index in 0..4 {
            let initial = if index == 0 {
                start.initial
            } else {
                tilted(start.initial, random.basis())
            };
            for apsis in &start.apsides {
                for seconds in neighbourhood(apsis.seconds) {
                    let label = format_args!("{}, basis {index}", start.name);
                    assert_endpoint(initial, start.mu, seconds, CLOSE, label);
                    assert_endpoint(mirrored(initial), start.mu, -seconds, CLOSE, label);
                }
            }
        }
    }
}

#[test]
fn arcs_of_any_direction_below_escape_compute_at_their_first_apoapsis() {
    // Speeds from 1% to 140% of the local circular speed, from the surface to
    // 5e8 m, in random directions. α stays above 0.04.
    let mut random = Random(41);
    let mut checked = 0;
    for index in 0..360 {
        let (mu, surface) = [(EARTH, 6.371e6), (MOON, 1.737_4e6)][index % 2];
        let radius = random.log_uniform(surface, 5e8);
        let (low, high) = [(0.01, 0.0625), (0.0625, 0.3), (0.3, 1.4)][index % 3];
        let speed = random.uniform(low, high) * (mu / radius).sqrt();
        let vertical = random.uniform(-1.0, 1.0);
        let (a, b) = random.basis();
        let direction = a * vertical + b * (1.0 - vertical * vertical).sqrt();
        let initial = state(a * radius, direction * speed);
        let seconds = Conic::new(initial, mu).time_to_half_turn(1).value();
        if seconds > 7.0 * 86_400.0 {
            continue;
        }
        checked += 1;
        for seconds in neighbourhood(seconds) {
            let label = format_args!("arc {index}");
            assert_endpoint(initial, mu, seconds, CLOSE, label);
            assert_endpoint(mirrored(initial), mu, -seconds, CLOSE, label);
        }
    }
    assert!(checked > 200);
}

#[test]
fn eccentricity_alone_is_no_reason_to_refuse() {
    // Starts away from periapsis, so α is above the near-escape range even
    // where 1 - e² falls to 2e-5.
    let mut random = Random(11);
    for e in [0.97, 0.98, 0.99, 0.995, 0.996, 0.998, 0.9995, 0.99999] {
        for index in 0..24 {
            let anomaly = random.sign() * random.uniform(0.1, 3.1);
            assert!(1.0 - e * anomaly.cos() > NEAR_ESCAPE);
            let initial = ellipse_at(EARTH, 7e6, e, anomaly, random.basis());
            let conic = Conic::new(initial, EARTH);
            // The time scale at the periapsis of the last two is too short to
            // resolve after a fall from far outside.
            let half_turns: &[i32] = if e < 0.999 { &[-1, 0, 1, 2] } else { &[-1, 1] };
            for &half_turn in half_turns {
                let seconds = conic.time_to_half_turn(half_turn).value();
                for seconds in [seconds, ulps(seconds, 1), ulps(seconds, -1)] {
                    let label = format_args!("e = {e}, case {index}, half turn {half_turn}");
                    assert_resolved(initial, EARTH, seconds, label);
                }
            }
        }
    }
}

/// A start with the given α whose radial speed takes the given share of the
/// squared speed. Zero is tangential.
fn start_near_escape(
    radius: f64,
    alpha: f64,
    radial_share: f64,
    direction: f64,
    (a, b): (Vector3, Vector3),
) -> InertialState {
    let squared = (2.0 - alpha) * EARTH / radius;
    let radial = (squared * radial_share).sqrt() * direction;
    let transverse = (squared * (1.0 - radial_share)).sqrt();
    state(a * radius, a * radial + b * transverse)
}

#[test]
fn a_distant_apoapsis_near_escape_returns_the_physical_direction_or_refuses() {
    use astra_math::Error;

    let mut random = Random(13);
    let mut refused = [0, 0];
    for index in 0..360 {
        // Tangential starts below α = 2⁻¹⁰ use the general estimate, those
        // above it the compensated half-turn formula.
        let tangential = index % 3 == 0;
        let alpha = if index % 2 == 0 {
            random.log_uniform(1e-6, 1.0 / 1024.0)
        } else {
            random.uniform(1.0 / 1024.0, NEAR_ESCAPE)
        };
        let share = if tangential {
            0.0
        } else {
            random.uniform(0.01, 0.99)
        };
        let initial = start_near_escape(7e6, alpha, share, random.sign(), random.basis());
        let apoapsis = Conic::new(initial, EARTH).time_to_half_turn(1).value();
        let label = format_args!("α = {alpha:e}, radial share {share}");
        for (seconds, resolved) in [
            (apoapsis, false),
            (ulps(apoapsis, 1), false),
            (ulps(apoapsis, -1), false),
            (apoapsis * (1.0 - 1e-6), true),
            (apoapsis * (1.0 + 1e-6), true),
        ] {
            match propagate(initial, EARTH, seconds) {
                Ok(actual) => {
                    let expected = reference(initial, EARTH, seconds);
                    let (position, velocity) = expected.errors(actual);
                    assert!(position <= RESOLVED * expected.radius(), "{label}");
                    assert!(velocity <= RESOLVED * expected.speed(), "{label}");
                    let (returned, physical) =
                        (returned_radial_product(actual), expected.radial_product());
                    assert!(
                        returned * physical > 0.0,
                        "{label} at {seconds:?} s: r·v {returned:e}, physical {physical:e}"
                    );
                }
                Err(Error::OutOfRange) if !resolved => refused[usize::from(tangential)] += 1,
                Err(error) => panic!("{label} at {seconds:?} s: {error:?}"),
            }
        }
    }
    // The sign is lost to rounding in many of these cases. A certificate that
    // never refuses is not checking it.
    assert!(refused[0] > 100 && refused[1] > 50, "{refused:?}");
}

#[test]
fn a_tangential_departure_near_escape_never_returns_the_wrong_direction() {
    use astra_math::Error;

    // Just before apoapsis at α = 3.4e-4 and 2.0e-6. The state still moves
    // outward, with r·v = 2.667e-15 and 1.155e-13 m²/s from a 500-bit solution.
    // Without an estimate for tangential starts it is returned moving inward.
    for (speed, seconds, radial_product) in [
        (0x3ff6_a01f_53f4_b342, 0x411e_37c3_8f41_ee99_u64, 2.667e-15),
        (0x3ff6_a09d_aced_43d4, 0x41d1_1f30_2e63_b602, 1.155e-13),
    ] {
        let speed = f64::from_bits(speed);
        assert!(2.0 - speed * speed < 1.0 / 1024.0);
        let seconds = f64::from_bits(seconds);
        for sign in [1.0, -1.0] {
            let initial = state(planar(1.0, 0.0), planar(0.0, speed * sign));
            let physical = reference(initial, 1.0, seconds * sign).radial_product();
            assert!((physical * sign / radial_product - 1.0).abs() < 1e-3);
            match propagate(initial, 1.0, seconds * sign) {
                Ok(actual) => assert!(returned_radial_product(actual) * physical > 0.0),
                Err(error) => assert_eq!(error, Error::OutOfRange),
            }
        }
    }
}

#[test]
fn a_periapsis_near_escape_needs_no_radial_sign() {
    let mut random = Random(17);
    for index in 0..80 {
        let alpha = random.log_uniform(1e-7, NEAR_ESCAPE);
        let share = random.uniform(0.05, 0.8);
        let initial = start_near_escape(7e6, alpha, share, -1.0, random.basis());
        let seconds = Conic::new(initial, EARTH).time_to_half_turn(0).value();
        assert!(seconds > 0.0);
        for seconds in [seconds, ulps(seconds, 1), ulps(seconds, -1)] {
            assert_resolved(initial, EARTH, seconds, format_args!("case {index}"));
        }
    }
}

#[test]
fn exact_energies_straddling_the_signed_limit_use_the_physical_side() {
    use astra_math::Error;

    let initial = state(
        planar(1.0, 0.0),
        Vector3::new(0.607_178_120_764_328_4, 0.061_395_660_079_110_35, 0.2),
    );
    let mu = 0.206_620_905_161_118_33_f64;
    // Integer ratios of these represented inputs give α − 2⁻⁸ of
    // −3.34834e-17, +2.34654e-16 and exactly zero, respectively.
    let cases = [
        (initial, mu, 0x40db_a4ec_3a42_77ed, true),
        (initial, mu.next_up(), 0x40db_a4ec_3a42_74cf, false),
        (
            state(planar(1.0, 0.0), Vector3::new(2.375, 0.3125, 0.5)),
            3.0,
            0x40bd_0506_f8bd_3200,
            true,
        ),
    ];
    for (initial, mu, bits, protected) in cases {
        let seconds = f64::from_bits(bits);
        for (dt, tight) in [
            (seconds - 1e-6, false),
            (seconds.next_down(), true),
            (seconds, true),
            (seconds.next_up(), true),
            (seconds + 1e-6, false),
        ] {
            for (shift, sign) in [(0, 1.0), (12, -1.0)] {
                let rotate = |v: Vector3| Vector3::new(v.z, v.x, v.y);
                let scale = 2.0_f64.powi(shift);
                let start = state(
                    rotate(initial.position.0) * scale,
                    rotate(initial.velocity.0) * sign,
                );
                let (mu, dt) = (mu * scale, dt * scale * sign);
                let expected = reference(start, mu, dt);
                match propagate(start, mu, dt) {
                    Ok(actual) => {
                        let (position, velocity) = expected.errors(actual);
                        assert!(position <= RESOLVED * expected.radius());
                        assert!(velocity <= RESOLVED * expected.speed());
                        assert_conserved(
                            start,
                            actual,
                            mu,
                            format_args!("{bits:x} at scale {scale}"),
                        );
                        if protected || !tight {
                            let physical = expected.radial_product();
                            let returned = returned_radial_product(actual);
                            assert!(
                                physical * returned > 0.0,
                                "{bits:x}: {physical:e} vs {returned:e}"
                            );
                        }
                    }
                    Err(Error::OutOfRange) if protected && tight => (),
                    Err(error) => panic!("{bits:x} at {dt:?} s: {error:?}"),
                }
            }
        }
    }
}

#[test]
fn compensated_apsis_products_resolve_small_signed_differences_in_the_returned_state() {
    let origin = planar(1.0, 0.0);
    // Decimal eccentric-anomaly references at the represented times. The
    // cases exercise a tiny outbound arc, a tilted odd half-turn, a short
    // ordinary arc and both sides of a high-e first apoapsis.
    for (initial, mu, time, physical_dot) in [
        (
            state(origin, planar(2.0_f64.powi(-24), 0.5)),
            1.0,
            0x3e75_5555_5555_555b,
            1.006_096_715_416_351e-22,
        ),
        (
            state(Vector3::new(5.0, -3.0, 7.0), planar(0.375, 0.625)),
            3.0,
            0x4069_ed60_c543_7f5a,
            -1.114_348_234_825_033e-15,
        ),
        (
            state(
                Vector3::new(2.0, -3.0, 5.0),
                Vector3::new(
                    f64::from_bits(0x3fe6_00ea_9eef_d70c),
                    f64::from_bits(0x3fdb_6ef4_b528_519e),
                    f64::from_bits(0x3fa1_94ea_f489_db7b),
                ),
            ),
            6.125,
            0x3fe8_bc21_6e16_3ad5,
            -3.714_761_672_732_796e-17,
        ),
        (
            state(origin, planar(1.0, 1.0 / 256.0)),
            1.0,
            0x4004_9120_83ce_25d3,
            1.586_075_231_346_471e-16,
        ),
        (
            state(origin, planar(1.0, 1.0 / 256.0)),
            1.0,
            0x4004_9120_83ce_25d4,
            -6.343_284_664_503_501e-17,
        ),
    ] {
        let seconds = f64::from_bits(time);
        for (initial, seconds, sign) in
            [(initial, seconds, 1.0), (mirrored(initial), -seconds, -1.0)]
        {
            let expected = reference(initial, mu, seconds);
            let physical = physical_dot * sign;
            assert!((expected.radial_product() / physical - 1.0).abs() < 1e-5);
            let label = format!("{time:x} from {initial:?}");
            let actual = computed(initial, mu, seconds, &label);
            let (position, velocity) = expected.errors(actual);
            assert!(position <= RESOLVED * expected.radius());
            assert!(velocity <= RESOLVED * expected.speed());
            let returned = returned_radial_product(actual);
            assert!(
                returned * physical > 0.0,
                "{label}: {returned:e} vs {physical:e}"
            );
            assert_conserved(initial, actual, mu, label);
        }
    }
}

#[test]
fn a_nearly_circular_outer_apoapsis_keeps_a_resolved_state() {
    // The true relative radius growth is 1.25853e-15, while the initial
    // eccentricity is only 7.7e-14. An error bound based on the full starting
    // speed obscures that growth and needlessly demands a sign near apoapsis.
    let initial = state(
        Vector3::new(
            3.894_925_312_710_585_4e7,
            -5.210_481_433_908_727e7,
            7.572_810_420_681_618e6,
        ),
        Vector3::new(
            1.443_018_681_490_501_4e3,
            8.129_478_415_972_208e2,
            -1.828_383_753_132_785_2e3,
        ),
    );
    let seconds = f64::from_bits(0x40b2_c2bb_c3b4_c463);
    for seconds in neighbourhood(seconds) {
        assert_resolved(initial, EARTH, seconds, "nearly circular apoapsis");
        assert_resolved(
            mirrored(initial),
            EARTH,
            -seconds,
            "reversed nearly circular apoapsis",
        );
    }
}

#[test]
fn a_true_energy_just_above_the_signed_limit_keeps_its_apsis_window() {
    // These oblique represented components give α − 2⁻⁸ ≈ +2.324066e-18.
    // Rounding α itself puts the exact energy inside a broad threshold bound.
    let initial = state(
        Vector3::new(1_321_447.0, 1_454_357.0, -1_758_198.0),
        Vector3::new(1_228.875, 21.625, 1_614.875),
    );
    let mu = 5_440_323_791_577.779;
    let apoapsis = 23_622_172.728_643_25;
    for steps in [-32, -1, 0, 1, 32] {
        let seconds = ulps(apoapsis, steps);
        assert_resolved(initial, mu, seconds, "represented energy above sign limit");
        assert_resolved(mirrored(initial), mu, -seconds, "reversed above sign limit");
    }
}

#[test]
fn a_compensated_outward_start_keeps_the_sign_when_growth_rounds_away() {
    use astra_math::Error;

    let cases = [
        (
            Vector3::new(1.0, 2.0, 2.0),
            [
                0x3fff_ae14_7ae1_47ae,
                0x3fef_ae14_7ae1_47af,
                0xbfff_ae14_7ae1_47ae,
            ],
            27.0,
            0x3cd6_5579_ecd8_b140,
            1.0,
            1.0,
        ),
        (
            Vector3::new(
                f64::from_bits(0x2d30_0000_0000_0000),
                f64::from_bits(0x2d40_0000_0000_0000),
                f64::from_bits(0x2d40_0000_0000_0000),
            ),
            [
                0x4e0f_ae14_7ae1_47ae,
                0x4dff_ae14_7ae1_47af,
                0xce0f_ae14_7ae1_47ae,
            ],
            f64::from_bits(0x499b_0000_0000_0000),
            0x1c06_5579_ecd8_b140,
            2.0_f64.powi(-300),
            2.0_f64.powi(225),
        ),
    ];
    for (position, bits, mu, time, length_scale, speed_scale) in cases {
        // Binary scaling lets the independent conic keep its intermediates
        // in range while both public calls still use their original units.
        let time_scale = length_scale / speed_scale;
        let unit_mu = mu / (length_scale * speed_scale * speed_scale);
        let unit_state = |s: InertialState| {
            state(
                s.position.0 * length_scale.recip(),
                s.velocity.0 * speed_scale.recip(),
            )
        };
        let check_state = |start, dt, actual| {
            let expected = reference(unit_state(start), unit_mu, dt / time_scale);
            let (position, velocity) = expected.errors(unit_state(actual));
            assert!(position <= RESOLVED * expected.radius());
            assert!(velocity <= RESOLVED * expected.speed());
            assert_conserved(start, actual, mu, "compensated outward start");
        };
        let [x, y, z] = bits.map(f64::from_bits);
        let initial = state(position, Vector3::new(x, y, z));
        let seconds = f64::from_bits(time);
        assert!(returned_radial_product(initial) > 0.0);
        // Independent exact-input linear terms, with a bound on the cubic
        // and higher orders, give positive, positive and negative signs
        // across these three representable times at both scales.
        for (dt, direction, tight) in [
            (seconds / 8.0, 1.0, false),
            (seconds.next_down(), 1.0, true),
            (seconds, 1.0, true),
            (seconds.next_up(), -1.0, true),
            (seconds * 32.0, -1.0, false),
        ] {
            for (start, dt, sign) in [(initial, dt, 1.0), (mirrored(initial), -dt, -1.0)] {
                match propagate(start, mu, dt) {
                    Ok(actual) => {
                        check_state(start, dt, actual);
                        let returned = returned_radial_product(actual);
                        assert!(
                            returned * direction * sign > 0.0,
                            "{time:x} at {dt:?} s: r·v {returned:e}, required sign {}",
                            direction * sign
                        );
                    }
                    Err(Error::OutOfRange) if tight => (),
                    Err(error) => panic!("{time:x} at {dt:?} s: {error:?}"),
                }
            }
        }
        for (y, outward) in [(y.next_down(), 0.0), (y.next_down().next_down(), -1.0)] {
            let start = state(position, Vector3::new(x, y, z));
            let initial_dot = returned_radial_product(start);
            if outward == 0.0 {
                assert_eq!(initial_dot, 0.0);
            } else {
                assert!(initial_dot < 0.0);
            }
            for (start, dt) in [(start, seconds), (mirrored(start), -seconds)] {
                check_state(
                    start,
                    dt,
                    computed(start, mu, dt, "tangential or inward short start"),
                );
            }
        }
    }
}

#[test]
fn a_compensated_outward_start_keeps_an_ordinary_nearly_circular_arrival() {
    // These reconstructed ordinary turns have α−1 from 3.42e-14 to 1.89e-12.
    // The true radius changes are below one part in 1e17. Refining C directly
    // resolves even the smallest phase gap, about 1.80e-20 radians.
    for (mu, position, velocity, time) in [
        (
            MOON,
            Vector3::new(
                -1.683_038_626_913_943_8e6,
                2.093_607_030_615_723_2e6,
                2.038_192_219_969_777_2e6,
            ),
            Vector3::new(
                -6.066_519_159_146_251e2,
                -9.352_219_951_118_651e2,
                4.597_057_762_250_19e2,
            ),
            0x3ff1_cb88_180c_2df2,
        ),
        (
            EARTH,
            Vector3::new(
                1.347_205_335_752_371_8e8,
                -8.684_357_207_447_883e7,
                -1.241_704_430_004_423e7,
            ),
            Vector3::new(
                4.652_136_695_626_087e2,
                8.946_081_049_584_967e2,
                -1.209_396_478_625_266_1e3,
            ),
            0x4059_4785_dcbe_a271,
        ),
        (
            MOON,
            Vector3::new(
                9.239_841_481_501_197e6,
                -9.218_025_178_533_543e6,
                -6.302_277_986_754_895e4,
            ),
            Vector3::new(
                3.305_521_686_669_337e2,
                3.286_135_279_328_026e2,
                3.979_809_429_275_45e2,
            ),
            0x4064_e600_f6c4_91e7,
        ),
        (
            SUN,
            Vector3::new(
                5.327_177_165_516_321e9,
                2.089_298_199_264_273_5e10,
                1.197_885_818_358_335_7e10,
            ),
            Vector3::new(
                7.104_452_675_403_976e4,
                -1.964_480_312_053_343e4,
                2.669_013_748_831_177_5e4,
            ),
            0x401a_bbd8_b974_5b6f,
        ),
    ] {
        let initial = state(position, velocity);
        let seconds = f64::from_bits(time);
        for dt in [seconds.next_down(), seconds, seconds.next_up()] {
            assert_resolved(initial, mu, dt, "compensated nearly circular arrival");
            assert_resolved(
                mirrored(initial),
                mu,
                -dt,
                "reversed compensated nearly circular arrival",
            );
        }
    }
}

#[test]
fn a_compensated_output_component_keeps_the_ordinary_apsis_resolved() {
    // The continuous near-apoapsis dot is negative at this represented time.
    // Rounding the dependent component's numerator before division can fail
    // to reproduce that sign even after one directed binary64 step.
    let initial = state(
        Vector3::new(
            5.827_969_578_560_243e8,
            -4.503_721_747_011_550_7e8,
            -4.481_233_596_290_023_3e8,
        ),
        Vector3::new(
            2.527_666_404_304_346e2,
            6.019_605_935_502_329e1,
            2.682_319_418_244_487e2,
        ),
    );
    let seconds = f64::from_bits(0x3df9_3460_5fae_daf6);
    for (start, dt, sign) in [(initial, seconds, -1.0), (mirrored(initial), -seconds, 1.0)] {
        let actual = computed(start, EARTH, dt, "paired dependent velocity component");
        let expected = reference(start, EARTH, dt);
        let (position, velocity) = expected.errors(actual);
        assert!(position <= RESOLVED * expected.radius());
        assert!(velocity <= RESOLVED * expected.speed());
        assert_conserved(start, actual, EARTH, "paired dependent velocity component");
        assert!(returned_radial_product(actual) * sign > 0.0);
    }
}

#[test]
fn a_small_nonzero_apsis_angle_keeps_its_physical_direction() {
    let oblique = state(Vector3::new(5.0, 3.0, 0.75), planar(0.45, -0.75));
    // The rounded products cancel, but the represented oblique dot is 2⁻⁵⁴.
    assert_eq!(oblique.position.0.dot(oblique.velocity.0), 0.0);
    assert_eq!(returned_radial_product(oblique), 2.0_f64.powi(-54));
    // Independent decimal eccentric-anomaly references at the represented
    // times, for a small nonzero planar departure and for an oblique return.
    for (initial, mu, seconds, physical_dot) in [
        (
            state(planar(1.0, 0.0), planar(2.0_f64.powi(-43), 1.2)),
            1.0,
            f64::from_bits(0x401d_fc94_84e0_0e9b),
            -2.442_051_605_299_112_5e-17,
        ),
        (
            oblique,
            11.0,
            f64::from_bits(0x402a_e8cc_6ec1_d668),
            2.981_815_180_869_478_6e-17,
        ),
    ] {
        for (start, dt, sign) in [(initial, seconds, 1.0), (mirrored(initial), -seconds, -1.0)] {
            let expected = reference(start, mu, dt);
            let physical_dot = physical_dot * sign;
            assert!((expected.radial_product() / physical_dot - 1.0).abs() < 1e-5);
            let actual = computed(start, mu, dt, "small nonzero apsis angle");
            let (position, velocity) = expected.errors(actual);
            assert!(position <= RESOLVED * expected.radius());
            assert!(velocity <= RESOLVED * expected.speed());
            let returned = returned_radial_product(actual);
            assert!(
                returned * physical_dot > 0.0,
                "at {dt:?} s: returned r·v {returned:e}, physical {physical_dot:e}"
            );
        }
    }
}
