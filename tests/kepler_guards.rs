//! The accuracy limits that a bound endpoint must meet, and where they apply.
//!
//! At the outer turning point of a nearly radial ellipse the speed almost
//! vanishes. A tiny error of phase then changes the velocity by a large
//! fraction while position, energy and angular momentum still look right.
//! After very many periods the same happens on an ordinary ellipse.
//! Unit gravitational parameter and starting radius are used throughout.

#[path = "kepler_oracle.rs"]
mod oracle;

use astra_math::Error;
use astra_math::geometry::Vector3;
use astra_math::kepler::{InertialState, propagate};
use oracle::{Conic, Random, conditioning, reference, returned_radial_product, state};

struct Endpoint {
    label: &'static str,
    /// Bits of the initial radial and transverse velocity and of the seconds.
    velocity: [u64; 2],
    seconds: u64,
    position: [f64; 2],
    final_velocity: [f64; 2],
}

/// References at the exact inputs from a 500-bit solution, confirmed to 30
/// digits by a separate program with 110 decimal digits. The labels state
/// what goes wrong if the limit on the velocity estimate is missing or loose.
const SENSITIVE: [Endpoint; 10] = [
    Endpoint {
        label: "0.499995 turns, velocity wrong by 11% without a limit",
        velocity: [0x3ff6_9e40_9ea7_15ca, 0x3d48_48ba_527e_a573],
        seconds: 0x40e7_3b00_083e_86ca,
        position: [1_224.216_531_492_939_3, 2.986_124_294_010_206_7e-10],
        final_velocity: [-1.899_109_625_253_518_7e-14, 1.409_463_560_412_239_9e-16],
    },
    Endpoint {
        label: "296.5 turns, velocity wrong by 0.26% without a limit",
        velocity: [0xbff2_8e64_290c_4db9, 0x3d46_b6e4_cb9c_a46f],
        seconds: 0x40ab_768b_4890_daac,
        position: [3.053_674_516_263_161, -5.715_894_418_143_074e-13],
        final_velocity: [9.364_730_301_877_972e-14, 5.285_295_528_785_948e-14],
    },
    Endpoint {
        label: "0.499997 turns, velocity wrong by 3.9e-7 at a limit of 1e-6",
        velocity: [0x3ff6_9eeb_a8bc_8d2b, 0x3e75_cc51_0bf8_542c],
        seconds: 0x40f3_1a90_e4c8_52e0,
        position: [1_705.759_226_346_511, 0.000_195_832_327_909_737],
        final_velocity: [-1.549_198_308_650_261_3e-8, 4.760_417_464_773_493_4e-11],
    },
    Endpoint {
        label: "1.499989 turns, velocity wrong by 4.1e-8 at a limit of 1e-7",
        velocity: [0x3ff6_9ede_99de_b1a0, 0x3f11_5377_1f2f_f2c8],
        seconds: 0x410b_6964_be36_33f8,
        position: [1_656.031_630_823_783_9, 0.154_743_218_848_459_15],
        final_velocity: [4.442_574_230_451_693_6e-7, 3.995_233_441_782_808_5e-8],
    },
    Endpoint {
        label: "0.500002 turns, velocity wrong by 3.0e-8 at a limit of 1e-6",
        velocity: [0xbff6_9f5d_4d27_983a, 0x3e05_51fc_f4c2_4b0d],
        seconds: 0x40fe_182c_41ee_6b3e,
        position: [2_309.367_200_170_792, -2.026_080_580_479_114_3e-6],
        final_velocity: [1.476_634_743_161_227_4e-9, 2.686_876_373_276_555_6e-13],
    },
    Endpoint {
        label: "ordinary e = 0.9939 after 24112.5 turns, velocity wrong by 3.0e-8 without a check",
        velocity: [0x3fe8_f602_7a39_6b4a, 0x3ff2_d097_6aac_6767],
        seconds: 0x41a6_0f94_8681_6705,
        position: [-87.944_067_348_420_02, 210.168_800_136_351_42],
        final_velocity: [-0.004_452_334_970_047_21, -0.002_731_096_718_552_339_7],
    },
    Endpoint {
        label: "1 - e² just above 2⁻⁷ after 58423.5 turns, velocity wrong by 3.8e-8 without a check",
        velocity: [0xbff4_2c49_cfd3_2eea, 0x3fe3_fe1c_7b8a_6f9e],
        seconds: 0x419e_e8a2_a598_2a33,
        position: [61.054_918_566_947_17, -78.856_858_731_700_37],
        final_velocity: [0.004_777_683_498_780_807, 0.004_062_184_243_648_638],
    },
    Endpoint {
        label: "short arc to an apoapsis, velocity wrong by 1.9e-4 without a check",
        velocity: [0x3e3c_0058_1118_225f, 0x3b92_af5a_16f6_9cb6],
        seconds: 0x3e3c_0058_1118_2253,
        position: [1.0, 6.448_989_967_343_042e-30],
        final_velocity: [1.011_090_940_913_780_2e-23, 9.891_739_913_407_971e-22],
    },
    Endpoint {
        label: "short arc to an apoapsis, velocity wrong by 4.9e-6 without a check",
        velocity: [0x3e45_a50e_7bc0_61d4, 0x3c21_78d4_8526_bc2a],
        seconds: 0x3e45_a50e_7bc0_61d4,
        position: [1.0, 4.773_264_246_558_721e-27],
        final_velocity: [6.826_168_456_667_148e-25, 4.735_793_137_776_256e-19],
    },
    UNRESOLVED,
];

/// Rounding any one input here moves the exact final velocity by about 5e-5
/// of its size, so no estimate can place it within 1e-8.
const UNRESOLVED: Endpoint = Endpoint {
    label: "1.5 turns, velocity undetermined by the inputs",
    velocity: [0x3ff6_a075_9c13_0163, 0x3e52_9e39_140e_8ffe],
    seconds: 0x415f_26d0_a930_da72,
    position: [18_177.308_670_465_627, 0.000_445_725_165_183_993_93],
    final_velocity: [-5.474_671_314_680_443e-9, 9.537_703_431_361_967e-13],
};

fn planar([x, y]: [f64; 2]) -> Vector3 {
    Vector3::new(x, y, 0.0)
}

fn cyclic(v: Vector3) -> Vector3 {
    Vector3::new(v.z, v.x, v.y)
}

/// The same trajectory after exact changes of scale, axes and time direction.
/// Length, time and μ scale together, which keeps every velocity.
fn variants(p: Vector3, v: Vector3) -> [(InertialState, f64, f64); 4] {
    let small = 2.0_f64.powi(-20);
    [
        (state(p, v), 1.0, 1.0),
        (state(p, -v), 1.0, -1.0),
        (state(cyclic(p) * 1024.0, cyclic(v)), 1024.0, 1.0),
        (state(cyclic(p) * small, -cyclic(v)), small, -1.0),
    ]
}

impl Endpoint {
    fn initial_velocity(&self) -> Vector3 {
        planar(self.velocity.map(f64::from_bits))
    }

    /// Calls `check` with the outcome and the reference of each variant.
    fn each(&self, check: impl Fn(Result<InertialState, Error>, InertialState)) {
        let start = variants(planar([1.0, 0.0]), self.initial_velocity());
        let end = variants(planar(self.position), planar(self.final_velocity));
        for ((initial, scale, sign), (expected, _, _)) in start.into_iter().zip(end) {
            let seconds = f64::from_bits(self.seconds) * scale * sign;
            check(propagate(initial, scale, seconds), expected);
        }
    }
}

fn assert_within(actual: InertialState, expected: InertialState, label: &str) {
    for (value, target, quantity) in [
        (actual.position.0, expected.position.0, "position"),
        (actual.velocity.0, expected.velocity.0, "velocity"),
    ] {
        assert!(value.is_finite(), "{label}: {quantity} is not finite");
        let error = (value - target).norm() / target.norm();
        assert!(
            error <= 1e-8,
            "{label}: relative {quantity} error {error:e}"
        );
    }
}

#[test]
fn a_nearly_vanishing_velocity_is_refused_or_right() {
    for endpoint in SENSITIVE {
        endpoint.each(|outcome, expected| match outcome {
            Ok(actual) => assert_within(actual, expected, endpoint.label),
            Err(error) => assert_eq!(error, Error::OutOfRange, "{}", endpoint.label),
        });
    }
}

#[test]
fn an_undetermined_velocity_is_refused() {
    let initial = state(planar([1.0, 0.0]), UNRESOLVED.initial_velocity());
    let seconds = f64::from_bits(UNRESOLVED.seconds);
    let speed = reference(initial, 1.0, seconds).speed();
    assert!(conditioning(initial, 1.0, seconds).1 > 1e-5 * speed);
    UNRESOLVED.each(|outcome, _| assert_eq!(outcome, Err(Error::OutOfRange)));
}

#[test]
fn the_same_orbits_compute_where_their_velocity_is_resolved() {
    for endpoint in SENSITIVE {
        let initial = state(planar([1.0, 0.0]), endpoint.initial_velocity());
        let first = f64::from_bits(endpoint.seconds);
        // Halfway to the first turning point and on both sides of it, at one
        // percent of the elapsed time, the speed is far from vanishing.
        let half_turn = Conic::new(initial, 1.0).time_to_half_turn(1).value();
        for seconds in [0.5 * half_turn, 0.99 * half_turn, 1.01 * half_turn] {
            assert!(seconds < first * 1.02);
            let expected = reference(initial, 1.0, seconds).rounded();
            for (start, sign) in [
                (initial, 1.0),
                (state(initial.position.0, -initial.velocity.0), -1.0),
            ] {
                let actual = propagate(start, 1.0, seconds * sign)
                    .unwrap_or_else(|error| panic!("{} at {seconds} s: {error:?}", endpoint.label));
                let target = state(expected.position.0, expected.velocity.0 * sign);
                assert_within(actual, target, endpoint.label);
            }
        }
    }
    // The half duration of the first case, against its decimal endpoint.
    let initial = state(planar([1.0, 0.0]), SENSITIVE[0].initial_velocity());
    let actual = propagate(initial, 1.0, f64::from_bits(0x40d7_3b00_083e_86ca)).unwrap();
    let expected = state(
        planar([1_024.435_964_883_634_8, 2.467_265_753_001_639e-10]),
        planar([0.017_849_254_823_988_55, 4.467_272_265_306_975e-15]),
    );
    assert_within(actual, expected, "half duration");
}

#[test]
fn a_slow_drift_computes_around_its_nearby_apoapsis() {
    // 0.1 mm/s up and sideways from the lunar surface. An error estimate in
    // units of the circular speed is far too coarse for such a motion.
    let mu = 4.902_800_118e12;
    let drift = state(planar([1_737_400.0, 0.0]), planar([1e-4, 1e-4]));
    let actual = propagate(drift, mu, 6.156_805_677_061_497e-5).unwrap();
    let expected = state(
        planar([1_737_400.000_000_003, 6.156_805_677_061_494e-9]),
        planar([-3.525_449_486_129_994e-19, 9.999_999_999_999_983e-5]),
    );
    assert_within(actual, expected, "lunar drift");
    let mut random = Random(59);
    for index in 0..400 {
        let radial = random.log_uniform(1e-7, 1e-2);
        let transverse = (radial * random.log_uniform(1e-2, 1e2)).min(0.06);
        let (a, b) = random.basis();
        let initial = state(a, a * radial + b * transverse);
        let conic = Conic::new(initial, 1.0);
        assert!(conic.a.value() * (1.0 + conic.e.value()) < 1.01);
        let turn = conic.time_to_half_turn(1).value();
        for factor in [0.5, 0.9, 1.0 - 1e-9, 1.0, 1.0 + 1e-9, 1.1, 1.9] {
            let seconds = turn * factor;
            let label = format!("drift {index} at {factor} of the time to apoapsis");
            let actual = propagate(initial, 1.0, seconds)
                .unwrap_or_else(|error| panic!("{label}: {error:?} from {initial:?}"));
            let expected = reference(initial, 1.0, seconds).rounded();
            assert_within(actual, expected, &label);
        }
    }
}

#[test]
fn a_tangential_departure_after_many_turns_is_limited_only_by_the_clock() {
    // e = 0.999 after 2,924.5 turns. No velocity estimate applies to a
    // tangential start here. The local time limit alone accepts a time error
    // of 1e-7 √(r³/μ), in which the velocity changes by 1e-7 √(μ/r). That is
    // 1e-7/√(2 - r/a) of its size. The answer is wrong by 3.3e-8, more than
    // the estimate would allow but less than one rounding of the inputs.
    let speed = f64::from_bits(0x3ff6_9f2b_f359_3898);
    let seconds = f64::from_bits(0x41c1_5710_0b78_e8a2);
    let expected = state(
        planar([-2_000.749_836_713_194_3, 3.592_483_415_010_460_4e-5]),
        planar([-1.269_975_929_754_915_5e-8, -0.000_706_665_195_203_364_5]),
    );
    for (sign, seconds) in [(1.0, seconds), (-1.0, -seconds)] {
        let initial = state(planar([1.0, 0.0]), planar([0.0, speed * sign]));
        let actual = propagate(initial, 1.0, seconds).unwrap();
        let exact = reference(initial, 1.0, seconds);
        assert!((exact.rounded().velocity.0 - expected.velocity.0 * sign).norm() < 1e-18);
        let (position, velocity) = exact.errors(actual);
        let beyond = 2.0 - exact.radius() / exact.conic.a.value();
        assert!(velocity <= 1e-7 / beyond.sqrt() * exact.speed());
        assert!(position <= 1e-7 * beyond.sqrt() * exact.radius());
        assert!(velocity <= conditioning(initial, 1.0, seconds).1);
        // Any radial motion beyond rounding brings the estimate back.
        let moving = state(planar([1.0, 0.0]), planar([1e-12 * sign, speed * sign]));
        assert_eq!(propagate(moving, 1.0, seconds), Err(Error::OutOfRange));
    }
}

/// Largest α of a start whose distant apoapsis needs a certified radial sign.
/// The apoapsis is then at least 511 starting radii away.
const NEAR_ESCAPE: f64 = 1.0 / 256.0;
/// Largest 1 - e² for which an arc without a removed period needs an estimate
/// of its final velocity.
const ELONGATED: f64 = 1.0 / 128.0;

/// A start with the given α = r₀/a and 1 - e² = α h², where h is the
/// transverse speed. The remaining speed is radial, inward or outward.
fn shaped(alpha: f64, shape: f64, direction: f64) -> InertialState {
    let transverse = (shape / alpha).sqrt();
    let radial = (2.0 - alpha - transverse * transverse).sqrt() * direction;
    state(planar([1.0, 0.0]), planar([radial, transverse]))
}

/// Arrivals at the binary64 time of an apoapsis from starts of one energy in
/// many directions. The first element counts whole turns before the event.
fn arrivals(alpha: f64) -> impl Iterator<Item = (i32, InertialState, f64)> {
    // The transverse share of the squared speed, from steep to nearly level.
    let shares = [1e-3, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 0.9999];
    shares.into_iter().flat_map(move |share| {
        [1.0, -1.0].into_iter().flat_map(move |direction| {
            let initial = shaped(alpha, alpha * (2.0 - alpha) * share, direction);
            let conic = Conic::new(initial, 1.0);
            let period = conic.period().value();
            [0, 1, 7, 40].into_iter().filter_map(move |turns| {
                let seconds = conic.time_to_half_turn(2 * turns + 1).value();
                // Without a removed period the arc is at most half a period.
                (turns > 0 || seconds <= 0.499_999 * period).then_some((turns, initial, seconds))
            })
        })
    })
}

#[test]
fn the_radial_certificate_starts_at_its_documented_energy() {
    let mut counted = [[0; 2]; 2];
    for (side, alpha) in [NEAR_ESCAPE * (1.0 + 1e-6), NEAR_ESCAPE * (1.0 - 1e-6)]
        .into_iter()
        .enumerate()
    {
        for (turns, initial, seconds) in arrivals(alpha) {
            let conic = Conic::new(initial, 1.0);
            assert!((1.0 / conic.a.value() / alpha - 1.0).abs() < 1e-9);
            assert!(conic.a.value() * (1.0 + conic.e.value()) > 510.99);
            counted[side][usize::from(turns > 0)] += 1;
            for sign in [1.0, -1.0] {
                let start = state(initial.position.0, initial.velocity.0 * sign);
                let label = format!("α = {alpha:e} from {start:?} after {turns} turns");
                let outcome = propagate(start, 1.0, seconds * sign);
                if side == 1 {
                    // r·v is zero to rounding here, so no sign can be certified.
                    assert_eq!(outcome, Err(Error::OutOfRange), "{label}");
                    continue;
                }
                let actual = outcome.unwrap_or_else(|error| panic!("{label}: {error:?}"));
                let expected = reference(start, 1.0, seconds * sign).rounded();
                assert_within(actual, expected, &label);
            }
            // A resolved distance from the apsis computes on both sides of the
            // limit, with the physical direction.
            for factor in [1.0 - 1e-6, 1.0 + 1e-6] {
                let near = seconds * factor;
                let expected = reference(initial, 1.0, near);
                let actual = propagate(initial, 1.0, near).unwrap();
                assert_within(actual, expected.rounded(), "resolved neighbour");
                assert!(returned_radial_product(actual) * expected.radial_product() > 0.0);
            }
        }
    }
    // The same starts on both sides, with and without removed periods.
    assert_eq!(counted[0], counted[1]);
    assert!(counted[0][0] >= 6 && counted[0][1] >= 50, "{counted:?}");
}

#[test]
fn ordinary_arcs_without_a_removed_period_stay_far_inside_the_velocity_limit() {
    // Arcs with 1 - e² > 2⁻⁷ skip the velocity estimate. Their energy and
    // phase allowances bound it by 6e-10, so the limit of 1e-8 cannot be
    // reached. Starts near periapsis, where α is smallest, are the worst case.
    let mut random = Random(29);
    let mut worst = 0.0_f64;
    for _ in 0..4_000 {
        let shape = ELONGATED * (1.0 + random.log_uniform(1e-9, 3.0));
        let smallest = shape / (1.0 + (1.0 - shape).sqrt());
        let alpha = (smallest * (1.0 + random.log_uniform(1e-6, 1e2))).min(1.9);
        let initial = shaped(alpha, shape, random.sign());
        if !initial.velocity.0.is_finite() {
            continue;
        }
        let conic = Conic::new(initial, 1.0);
        let period = conic.period().value();
        let apoapsis = conic.time_to_half_turn(1).value();
        let spread = random.sign() * random.log_uniform(1e-12, 0.2);
        for seconds in [apoapsis, apoapsis + spread * period] {
            if !(0.0..0.4999 * period).contains(&seconds) {
                continue;
            }
            let actual = propagate(initial, 1.0, seconds)
                .unwrap_or_else(|error| panic!("{initial:?} at {seconds:?}: {error:?}"));
            let expected = reference(initial, 1.0, seconds);
            worst = worst.max(expected.errors(actual).1 / expected.speed());
        }
    }
    assert!(
        worst > 0.0 && worst < 6e-10,
        "relative velocity error {worst:e}"
    );
}

#[test]
fn a_half_turn_that_ends_on_the_apsis_has_no_certified_direction() {
    // The tiny radial component puts the apoapsis of these nearly parabolic
    // orbits onto the represented duration. The physical r·v, from a 600-bit
    // solution, is of order 1e-34 there. Paired binary64 arithmetic leaves
    // about 1e-28 of either sign.
    for (velocity, seconds, physical) in [
        (
            [0x3cda_4fc6_3550_49e1, 0x3ff6_9b97_f29e_d60d],
            0x40ce_096e_3bf4_b866_u64,
            -1.0,
        ),
        (
            [0xbd07_e0e8_35fc_4c02, 0x3ff6_9bc9_bcef_987b],
            0x40cf_de41_19c8_3c2a,
            -1.0,
        ),
        (
            [0xbd0c_b30a_c7b2_64a8, 0x3ff6_9bc3_52a2_29ba],
            0x40e7_b767_e378_bdad,
            1.0,
        ),
        (
            [0x3d0a_ca4c_0271_d375, 0x3ff6_9c03_1c41_8bc2],
            0x40f5_6354_e71f_446c,
            1.0,
        ),
    ] {
        let start = planar(velocity.map(f64::from_bits));
        for (initial, scale, sign) in variants(planar([1.0, 0.0]), start) {
            let seconds = f64::from_bits(seconds) * scale * sign;
            match propagate(initial, scale, seconds) {
                Ok(actual) => assert!(returned_radial_product(actual) * physical * sign > 0.0),
                Err(error) => assert_eq!(error, Error::OutOfRange),
            }
            // One clock step away the direction is certain.
            for near in [seconds.next_up(), seconds.next_down()] {
                let expected = reference(initial, scale, near);
                let actual = propagate(initial, scale, near).unwrap();
                assert_within(actual, expected.rounded(), "one step from the apsis");
                assert!(returned_radial_product(actual) * expected.radial_product() > 0.0);
            }
        }
    }
}

#[test]
fn the_velocity_limit_covers_the_whole_outer_half() {
    // After 884,168.8 turns the endpoint lies 1.45 semi-major axes from the
    // center. Its velocity would be wrong by 1.2e-8, although the speed is not
    // small there.
    let initial = state(
        Vector3::new(
            0.718_753_434_575_343_6,
            0.420_175_940_686_553_23,
            0.553_936_529_896_988_7,
        ),
        Vector3::new(
            -1.045_132_042_623_065_7,
            -0.378_745_057_360_193_6,
            -0.536_450_434_436_337_2,
        ),
    );
    let seconds = f64::from_bits(0x4170_1bcf_eb9b_9ce4);
    let expected = reference(initial, 1.0, seconds);
    let distance = expected.radius() / expected.conic.a.value();
    assert!((1.0..1.5).contains(&distance), "{distance}");
    match propagate(initial, 1.0, seconds) {
        Ok(actual) => assert_within(actual, expected.rounded(), "outer half"),
        Err(error) => assert_eq!(error, Error::OutOfRange),
    }
}

#[test]
fn a_bound_fall_into_an_unresolved_periapsis_is_out_of_range() {
    // Nearly radial falls that end a tiny distance from the center. Rounding
    // of the time equation stops the search. No budget is exhausted, and the
    // clock does not resolve the local motion.
    for (velocity, seconds) in [
        (
            [0xbfe4_7b9f_0560_7b67, 0x3e71_cf62_6c6a_e277],
            0x3fe6_426f_a05d_9f52_u64,
        ),
        (
            [0xbff5_bcbb_e464_240e, 0x3e80_7e12_3492_e74a],
            0x3fde_e5fd_480b_0081,
        ),
    ] {
        let start = planar(velocity.map(f64::from_bits));
        for (initial, scale, sign) in variants(planar([1.0, 0.0]), start) {
            assert!(Conic::new(initial, scale).elliptic);
            let seconds = f64::from_bits(seconds) * scale * sign;
            assert_eq!(propagate(initial, scale, seconds), Err(Error::OutOfRange));
        }
    }
}

#[test]
fn a_fast_transit_is_limited_at_its_documented_resolution() {
    // An almost straight pass at 16384 m/s that is nearest to the center at
    // 65536 s. The allowance for the clock, 64ε of the duration, is 1e-7 of
    // the time to cross the final radius 9.313e-3 s after that instant.
    let initial = state(
        Vector3::new((1_u64 << 30) as f64, 0.0, 0.0),
        Vector3::new(-16_384.0, 2.0_f64.powi(-26), 0.0),
    );
    let mu = 2.0_f64.powi(-22);
    let allowance = 64.0 * f64::EPSILON * 65_536.0 / 1e-7;
    let inside = 65_536.0 + 0.9 * allowance;
    assert_eq!(propagate(initial, mu, inside), Err(Error::OutOfRange));
    let outside = 65_536.0 + 1.1 * allowance;
    let actual = propagate(initial, mu, outside).unwrap();
    assert_within(actual, reference(initial, mu, outside).rounded(), "transit");
}
