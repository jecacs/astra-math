use astra_math::geometry::{Rotation, Vector3};
use std::f64::consts::FRAC_PI_2;

const BASIS: [Vector3; 3] = [
    Vector3::new(1.0, 0.0, 0.0),
    Vector3::new(0.0, 1.0, 0.0),
    Vector3::new(0.0, 0.0, 1.0),
];

// Lengths in the rotation checks do not depend on the library's own norm.
fn length(vector: Vector3) -> f64 {
    vector.x.hypot(vector.y).hypot(vector.z)
}

fn assert_exact_lengths(units: &[f64]) {
    // 2² + 3² + 6² = 7². A power of two as the unit keeps every component and
    // the length exact, down to a single subnormal step.
    for &unit in units {
        let expected = 7.0 * unit;
        for [x, y, z] in [[2.0, -3.0, 6.0], [6.0, 2.0, -3.0], [-3.0, 6.0, 2.0]] {
            let vector = Vector3::new(x * unit, y * unit, z * unit);
            let norm = vector.norm();
            assert!(
                (norm - expected).abs() <= 4.0 * f64::EPSILON * expected,
                "|{vector:?}| = {norm:e}, expected {expected:e}"
            );
        }
    }
}

#[test]
fn length_of_tiny_components_does_not_underflow() {
    // The squares vanish near 1e-200 and for every subnormal component.
    assert_exact_lengths(&[2.0_f64.powi(-664), f64::MIN_POSITIVE, f64::from_bits(1)]);
}

#[test]
fn length_of_large_components_does_not_overflow() {
    // The squares overflow near 1e200. At 2^1020 the length is 0.875 of 2^1023.
    assert_exact_lengths(&[1.0, 2.0_f64.powi(664), 2.0_f64.powi(1020)]);
}

#[test]
fn an_infinite_component_makes_the_length_infinite() {
    for infinite in [f64::INFINITY, f64::NEG_INFINITY] {
        for other in [
            0.0,
            -3.0,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ] {
            for vector in [
                Vector3::new(infinite, other, 1.0),
                Vector3::new(1.0, infinite, other),
                Vector3::new(other, 1.0, infinite),
            ] {
                assert_eq!(vector.norm(), f64::INFINITY, "{vector:?}");
            }
        }
    }
    for vector in [
        Vector3::new(f64::NAN, 1.0, 2.0),
        Vector3::new(1.0, f64::NAN, 2.0),
        Vector3::new(1.0, 2.0, f64::NAN),
    ] {
        assert!(vector.norm().is_nan(), "{vector:?}");
    }
}

// A quaternion of norm 1 + δ scales a vector perpendicular to its axis by about
// 1 + 4δ sin²(θ/2). Lengths of the rotated basis therefore expose drift in the
// private components. The limit covers one composition and one rotation.
fn rigid_images(rotation: Rotation, step: usize) -> [Vector3; 3] {
    BASIS.map(|axis| {
        let image = rotation.rotate(axis).unwrap();
        let error = (length(image) - 1.0).abs();
        assert!(
            error <= 16.0 * f64::EPSILON,
            "step {step}: length of {image:?} is off by {error:e}"
        );
        image
    })
}

// Every stored factor and every product is off by a few epsilon. Rotations
// preserve these errors, so over a chain they add up at most linearly.
fn assert_orientation(actual: [Vector3; 3], expected: [Vector3; 3], compositions: usize) {
    let tolerance = 4.0 * f64::EPSILON * compositions as f64;
    for (actual, expected) in actual.into_iter().zip(expected) {
        let error = length(actual - expected);
        assert!(
            error <= tolerance,
            "{compositions} compositions: {actual:?} vs {expected:?}, off by {error:e}"
        );
    }
}

#[test]
fn a_long_chain_of_oblique_rotations_stays_rigid() {
    const CYCLES: usize = 120_000;
    // The unit axes are rational and the angles are exact, with no common period.
    let cycle = [
        (Vector3::new(1.0, 2.0, 2.0), 0.5),
        (Vector3::new(2.0, -3.0, 6.0), 1.25),
        (Vector3::new(-4.0, 1.0, 8.0), 2.0),
    ]
    .map(|(axis, angle)| Rotation::from_axis_angle(axis, angle).unwrap());

    let mut chain = Rotation::IDENTITY;
    for step in 1..=CYCLES {
        for turn in cycle {
            chain = chain.then(turn);
        }
        rigid_images(chain, step);
    }
    // The 120000th power of the exact cycle at 90 decimal digits. De Moivre's
    // formula and repeated squaring of Rodrigues matrices agree to 80 digits.
    let expected = [
        Vector3::new(
            -0.936_881_841_853_783_1,
            0.235_141_614_724_563_13,
            -0.258_767_918_083_729_95,
        ),
        Vector3::new(
            -0.346_911_410_707_245,
            -0.717_519_428_187_485_5,
            0.604_001_939_810_306_5,
        ),
        Vector3::new(
            -0.043_645_017_192_940_16,
            0.655_647_993_360_941_4,
            0.753_804_232_726_242_4,
        ),
    ];
    assert_orientation(rigid_images(chain, CYCLES), expected, 3 * CYCLES);
}

#[test]
fn a_long_chain_of_quarter_turns_matches_exact_images() {
    let turns = BASIS.map(|axis| Rotation::from_axis_angle(axis, FRAC_PI_2).unwrap());
    let mut chain = Rotation::IDENTITY;
    let mut exact = BASIS;
    for step in 1..=100_000_usize {
        // The binary digit sum orders the three axes without a period.
        let axis = step.count_ones() as usize % 3;
        chain = chain.then(turns[axis]);
        // A quarter turn only permutes and negates components.
        exact = exact.map(|v| match axis {
            0 => Vector3::new(v.x, -v.z, v.y),
            1 => Vector3::new(v.z, v.y, -v.x),
            _ => Vector3::new(-v.y, v.x, v.z),
        });
        assert_orientation(rigid_images(chain, step), exact, step);
    }
}
