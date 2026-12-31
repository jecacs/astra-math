//! Hyperbolic flybys whose time equation cancels.
//!
//! On a slow arc through periapsis the terms of the time equation are up to
//! about 23 times larger than the duration they add up to. Rounding of those
//! terms, and not a lack of iterations, then limits the residual. Such an arc
//! must compute, and an error must name the limit that was really reached.

#[path = "kepler_oracle.rs"]
mod oracle;

use astra_math::Error;
use astra_math::geometry::Vector3;
use astra_math::kepler::{InertialState, propagate};
use oracle::{Random, conditioning, reference, state};
use std::f64::consts::PI;
use std::fmt::Display;

const EARTH: f64 = 3.986_004_355_07e14;
const MOON: f64 = 4.902_800_118e12;

/// Errors allowed in units of the change caused by rounding each input once.
const CONDITIONED: f64 = 32.0;

fn planar(x: f64, y: f64) -> Vector3 {
    Vector3::new(x, y, 0.0)
}

fn mirrored(initial: InertialState) -> InertialState {
    state(initial.position.0, -initial.velocity.0)
}

fn computed(initial: InertialState, mu: f64, seconds: f64, label: impl Display) -> InertialState {
    propagate(initial, mu, seconds).unwrap_or_else(|error| {
        panic!(
            "{label}: {error:?} at {seconds:?} s ({:016x}) from {initial:?}",
            seconds.to_bits()
        )
    })
}

/// Position and velocity separately, against both the relative budget and the
/// sensitivity of the exact endpoint to its represented inputs.
fn assert_accurate(
    initial: InertialState,
    mu: f64,
    seconds: f64,
    actual: InertialState,
    label: impl Display,
) {
    let expected = reference(initial, mu, seconds);
    let (position, velocity) = expected.errors(actual);
    let (position_scale, velocity_scale) = conditioning(initial, mu, seconds);
    let limit = CONDITIONED * position_scale;
    assert!(
        position <= limit.min(1e-8 * expected.radius()),
        "{label}: position error {position:e} m, conditioning {position_scale:e} m"
    );
    let limit = CONDITIONED * velocity_scale;
    assert!(
        velocity <= limit.min(1e-8 * expected.speed()),
        "{label}: velocity error {velocity:e} m/s, conditioning {velocity_scale:e} m/s"
    );
    let momentum = |s: InertialState| s.position.0.cross(s.velocity.0);
    let (before, after) = (momentum(initial), momentum(actual));
    assert!(before.dot(after) > 0.0, "{label}: orbital plane reversed");
}

struct Flyby {
    mu: f64,
    radius: f64,
    velocity: [f64; 2],
    /// Seconds, final position and final velocity.
    endpoints: [(f64, [f64; 2], [f64; 2]); 3],
}

/// Endpoints at the exact binary64 inputs from a 500-bit hyperbolic Kepler
/// solution, confirmed to 30 digits by a separate decimal program and by
/// direct Taylor integration of the equations of motion.
const SLOW_FLYBYS: [Flyby; 4] = [
    // e = 1.060, periapsis 2,187 km.
    Flyby {
        mu: MOON,
        radius: 2e7,
        velocity: [-755.0, 235.0],
        endpoints: [
            (
                39_914.0,
                [1_272_349.546_795_361_4, -19_731_110.064_915_776],
                [285.986_868_514_458_5, -741.021_507_929_234],
            ),
            (
                39_915.0,
                [1_272_635.533_260_343_1, -19_731_851.080_166_265],
                [285.986_061_434_304_64, -741.008_993_210_362_6],
            ),
            (
                39_916.0,
                [1_272_921.518_918_200_4, -19_732_592.082_902_52],
                [285.985_254_265_583_7, -740.996_479_460_517_8],
            ),
        ],
    },
    // e = 1.035, periapsis 1,845 km.
    Flyby {
        mu: MOON,
        radius: 2.6e7,
        velocity: [-665.0, 165.0],
        endpoints: [
            (
                59_320.0,
                [10_172_748.537_556_1, -25_041_862.712_671_388],
                [393.814_122_642_444_83, -547.722_100_173_117_5],
            ),
            (
                59_321.0,
                [10_173_142.350_415_91, -25_042_410.431_662_91],
                [393.811_596_989_347_66, -547.715_882_922_651_8],
            ),
            (
                59_322.0,
                [10_173_536.160_750_108, -25_042_958.144_437_34],
                [393.809_071_422_271_9, -547.709_665_988_629_9],
            ),
        ],
    },
    // e = 1.027, periapsis 7,035 km.
    Flyby {
        mu: EARTH,
        radius: 1.3e8,
        velocity: [-2_710.0, 580.0],
        endpoints: [
            (
                70_879.0,
                [66_708_903.924_325_17, -114_025_333.416_157_34],
                [1_852.963_363_210_009_2, -2_036.980_932_142_038],
            ),
            (
                70_880.0,
                [66_710_756.881_921_716, -114_027_370.387_232_57],
                [1_852.951_829_953_658, -2_036.961_218_478_558_5],
            ),
            (
                70_881.0,
                [66_712_609.827_985_205, -114_029_407.338_594_57],
                [1_852.940_297_082_489_2, -2_036.941_505_668_863_6],
            ),
        ],
    },
    // e = 1.028, periapsis 6,813 km.
    Flyby {
        mu: EARTH,
        radius: 1.4e8,
        velocity: [-2_650.0, 530.0],
        endpoints: [
            (
                76_259.0,
                [73_654_907.423_678_04, -116_043_110.546_424_36],
                [1_885.500_186_744_610_1, -1_963.199_896_158_227_4],
            ),
            (
                76_260.0,
                [73_656_792.918_211_24, -116_045_073.737_413_4],
                [1_885.488_879_721_948_7, -1_963.182_082_051_451_3],
            ),
            (
                76_261.0,
                [73_658_678.401_437_6, -116_047_036.910_588_7],
                [1_885.477_573_068_261_6, -1_963.164_268_680_627_4],
            ),
        ],
    },
];

#[test]
fn slow_flybys_match_decimal_endpoints() {
    for flyby in SLOW_FLYBYS {
        let initial = state(
            planar(flyby.radius, 0.0),
            planar(flyby.velocity[0], flyby.velocity[1]),
        );
        for (seconds, [x, y], [vx, vy]) in flyby.endpoints {
            for sign in [1.0, -1.0] {
                let start = if sign > 0.0 {
                    initial
                } else {
                    mirrored(initial)
                };
                let label = format_args!("flyby from {:e} m", flyby.radius);
                let actual = computed(start, flyby.mu, sign * seconds, label);
                let position = (actual.position.0 - planar(x, y)).norm();
                let velocity = (actual.velocity.0 - planar(vx, vy) * sign).norm();
                assert!(
                    position <= 1e-3 && velocity <= 1e-6,
                    "{label} after {seconds} s: errors {position:e} m, {velocity:e} m/s"
                );
                assert_accurate(start, flyby.mu, sign * seconds, actual, label);
            }
        }
    }
}

fn unit_start([x, y]: [u64; 2]) -> InertialState {
    state(
        planar(1.0, 0.0),
        planar(f64::from_bits(x), f64::from_bits(y)),
    )
}

#[test]
fn rounding_limited_roots_compute_over_the_whole_series_range() {
    // Unit radius and μ. In each case the two adjacent anomalies around the
    // root both leave a residual above 8ε of the duration. The scaled anomaly
    // rises from 0.78 to 1.90, the eccentricity runs from 1.0001 to 1.023.
    for (velocity, seconds) in [
        (
            [0xbff6_cf48_9b8c_569e, 0x3fcb_b80e_3be2_7dc9],
            0x3fef_32e9_c1a5_aa6e_u64,
        ),
        (
            [0xbff7_2790_44ed_2381, 0x3fba_1470_0601_8806],
            0x3fee_b8c1_9e99_5b1a,
        ),
        (
            [0xbff7_9659_eb4f_74b8, 0x3fb7_2f00_93b4_da7d],
            0x3fee_3605_d32a_b863,
        ),
        (
            [0xbff7_fe13_deb6_444b, 0x3f9d_2b6c_51c1_2c3e],
            0x3fed_e20c_0ba5_ea92,
        ),
        (
            [0xbff8_0889_0376_f489, 0x3fca_f9c1_45ed_7fbd],
            0x3fed_2c2b_1769_30ee,
        ),
        (
            [0xbff8_91fc_ab5d_8ded, 0x3fd4_7322_c8f8_ec33],
            0x3fee_9589_dc64_ba48,
        ),
        (
            [0xbff9_255a_e346_d4cf, 0x3fc2_dcd7_ea7d_0192],
            0x3fed_457c_a9fa_6ad2,
        ),
    ] {
        let initial = unit_start(velocity);
        let seconds = f64::from_bits(seconds);
        for (start, seconds) in [(initial, seconds), (mirrored(initial), -seconds)] {
            let actual = computed(start, 1.0, seconds, "rounding-limited flyby");
            assert_accurate(start, 1.0, seconds, actual, "rounding-limited flyby");
        }
    }
}

#[test]
fn a_closed_bracket_returns_its_closer_end() {
    // The two anomalies around these roots both meet the rounding bound. The
    // one with the smaller residual is within half of one input rounding of
    // the exact endpoint. The other is about two input roundings away.
    for (velocity, seconds) in [
        (
            [0xbff9_7445_d9ad_aa2c, 0x3fa8_e0ae_333c_49a5],
            0x3feb_77d0_70a0_1e89_u64,
        ),
        (
            [0xbff9_6c3b_91d0_1def, 0x3fa0_9b44_232f_8213],
            0x3feb_e6d9_0fa8_eb4d,
        ),
    ] {
        let initial = unit_start(velocity);
        let seconds = f64::from_bits(seconds);
        let actual = computed(initial, 1.0, seconds, "closed bracket");
        let position = reference(initial, 1.0, seconds).errors(actual).0;
        let sensitivity = conditioning(initial, 1.0, seconds).0;
        assert!(position <= sensitivity, "{position:e} m, {sensitivity:e} m");
    }
}

#[test]
fn rounding_limited_plunges_respect_the_local_time_scale() {
    // Endpoints close to the periapsis of a nearly radial plunge. The time
    // error of the root is the same as above, but the motion there is faster.
    // Radii of 3.2e-2, 1.4e-3 and 6.4e-5 are resolved.
    for (velocity, seconds) in [
        (
            [0xbffe_0243_f48b_56bc, 0x3f90_1182_8f1f_3337],
            0x3fd9_5e9a_1d3f_8e34_u64,
        ),
        (
            [0xc001_3222_2e2f_88e8, 0x3faa_e7d0_6c93_1a72],
            0x3fd6_f63a_afb5_4502,
        ),
        (
            [0xc001_48a8_2f16_f5ca, 0x3f87_1d78_ba04_ec59],
            0x3fd6_d82f_e562_c151,
        ),
    ] {
        let initial = unit_start(velocity);
        let seconds = f64::from_bits(seconds);
        let actual = computed(initial, 1.0, seconds, "plunge");
        assert_accurate(initial, 1.0, seconds, actual, "plunge");
    }
    // At a radius of 4.5e-6 the clock uncertainty exceeds 1e-7 of the local
    // time scale. No budget is exhausted, so this is a range limit.
    for (velocity, seconds) in [
        (
            [0xc000_abac_589b_b932, 0x3f68_a4c8_cd19_cd7d],
            0x3fd7_6ef7_f846_7206_u64,
        ),
        (
            [0xc001_669a_3e1f_ed02, 0x3f68_9c62_272a_a429],
            0x3fd6_bbc7_eeaf_9e4d,
        ),
    ] {
        let initial = unit_start(velocity);
        let seconds = f64::from_bits(seconds);
        assert_eq!(propagate(initial, 1.0, seconds), Err(Error::OutOfRange));
    }
}

/// An inbound hyperbolic state and its time to periapsis.
fn inbound(
    mu: f64,
    periapsis: f64,
    e: f64,
    start: f64,
    (p, q): (Vector3, Vector3),
) -> (InertialState, f64) {
    let a = periapsis / (e - 1.0);
    let anomaly = ((start / a + 1.0) / e).acosh();
    let (sine, cosine) = (anomaly.sinh(), anomaly.cosh());
    let minor = ((e - 1.0) * (e + 1.0)).sqrt();
    let speed = (mu / a).sqrt() / (e * cosine - 1.0);
    (
        state(
            p * (a * (e - cosine)) - q * (a * minor * sine),
            p * (speed * sine) + q * (speed * minor * cosine),
        ),
        (e * sine - anomaly) * (a * a * a / mu).sqrt(),
    )
}

#[test]
fn near_symmetric_flybys_compute_in_random_bases() {
    let mut random = Random(23);
    for index in 0..1_500 {
        let (mu, body) = [(EARTH, 6.5e6), (MOON, 1.75e6)][index % 2];
        let periapsis = random.log_uniform(body, 10.0 * body);
        let e = 1.0 + random.log_uniform(1e-4, 0.1);
        let start = periapsis * random.log_uniform(2.0, 200.0);
        let (initial, fall) = inbound(mu, periapsis, e, start, random.basis());
        let seconds = fall * random.uniform(1.9, 2.1);
        let label = format_args!("flyby {index}, e = {e}");
        let actual = computed(initial, mu, seconds, label);
        assert_accurate(initial, mu, seconds, actual, label);
    }
}

/// Everyday arcs in whole metres, seconds and metres per second. The smallest
/// residual that their anomaly can represent lies between 2ε and 8ε of the
/// duration, so a tolerance of 2ε without regard to rounding rejects them.
const EVERYDAY: [(f64, f64, [f64; 2], f64); 14] = [
    (EARTH, 1_180_311_000.0, [-856.0, 110.0], 1_783_960.0),
    (EARTH, 1_242_699_000.0, [-863.0, 84.0], 1_402_823.0),
    (EARTH, 239_860_000.0, [-1_942.0, 493.0], 150_987.0),
    (EARTH, 975_825_000.0, [-975.0, 102.0], 1_299_885.0),
    (MOON, 257_996_000.0, [-220.0, 20.0], 1_422_320.0),
    (MOON, 306_589_000.0, [-210.0, 14.0], 1_239_207.0),
    (EARTH, 94_109_000.0, [-3_141.0, 788.0], 50_369.0),
    (MOON, 15_327_000.0, [-836.0, 304.0], 34_436.0),
    (MOON, 148_395_000.0, [-274.0, 45.0], 750_853.0),
    (EARTH, 812_867_000.0, [-1_012.0, 140.0], 1_315_655.0),
    // Returns of transfer ellipses from an inclined departure.
    (EARTH, 6_840_000.0, [2_425.0, 10_617.0], 112_702.0),
    (MOON, 1_785_000.0, [-560.0, 2_295.0], 103_270.0),
    (MOON, 2_516_000.0, [-456.0, 1_932.0], 189_513.0),
    (MOON, 2_302_000.0, [-490.0, 2_013.0], 139_266.0),
];

/// The witnesses above, then a fixed sample of flybys and transfer returns.
fn everyday_arcs() -> Vec<(InertialState, f64, f64)> {
    let mut arcs: Vec<_> = EVERYDAY
        .into_iter()
        .map(|(mu, radius, [vx, vy], seconds)| {
            (state(planar(radius, 0.0), planar(vx, vy)), mu, seconds)
        })
        .collect();
    let mut random = Random(61);
    for index in 0..1_200 {
        let (mu, body) = [(EARTH, 6.6e6), (MOON, 1.75e6)][index % 2];
        let periapsis = body * random.uniform(1.0, 4.0);
        let e = 1.0 + random.log_uniform(1e-3, 1.0);
        let start = periapsis * random.log_uniform(1.5, 100.0);
        let (initial, fall) = inbound(mu, periapsis, e, start, random.basis());
        arcs.push((initial, mu, fall * random.uniform(1.0, 2.5)));

        let apoapsis = periapsis * random.log_uniform(1.0, 60.0);
        let a = 0.5 * (periapsis + apoapsis);
        let speed = (mu * (2.0 / periapsis - 1.0 / a)).sqrt();
        let (p, q) = random.basis();
        let slope = random.uniform(-0.3, 0.3);
        let departure = state(p * periapsis, (q + p * slope) * speed);
        if slope.abs() < 0.2 {
            let half = PI * (a * a * a / mu).sqrt();
            arcs.push((departure, mu, half * random.uniform(0.3, 2.0)));
        }
    }
    arcs
}

#[test]
fn everyday_flybys_and_transfer_returns_are_never_refused() {
    let arcs = everyday_arcs();
    assert!(arcs.len() > 1_500);
    for (index, (initial, mu, seconds)) in arcs.into_iter().enumerate() {
        let actual = computed(initial, mu, seconds, format_args!("arc {index}"));
        assert!(actual.position.0.is_finite() && actual.velocity.0.is_finite());
    }
}

#[test]
fn everyday_flybys_and_transfer_returns_match_the_reference() {
    // Wrong answers are a separate question from refusals.
    let mut compared = 0;
    for (index, (initial, mu, seconds)) in everyday_arcs().into_iter().enumerate() {
        if let Ok(actual) = propagate(initial, mu, seconds) {
            assert_accurate(initial, mu, seconds, actual, format_args!("arc {index}"));
            compared += 1;
        }
    }
    assert!(compared > 1_500);
}
