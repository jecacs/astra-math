use astra_math::geometry::{Point3, Vector3, Velocity};
use astra_math::kepler::{InertialState, propagate};
use std::f64::consts::TAU;

fn assert_vector(actual: Vector3, expected: Vector3, limit: f64) {
    assert!(actual.is_finite(), "non-finite result: {actual:?}");
    let error = (actual - expected).norm();
    assert!(
        error < limit,
        "{actual:?} vs {expected:?}; error {error}, limit {limit}"
    );
}

#[test]
fn circular_quarter_orbit_and_ten_period_return() {
    let mu: f64 = 4.282837e13;
    let radius = 3_789_500.0;
    let speed = (mu / radius).sqrt();
    let period = TAU * radius / speed;
    let initial = InertialState {
        position: Point3(Vector3::new(radius, 0.0, 0.0)),
        velocity: Velocity(Vector3::new(0.0, speed, 0.0)),
    };
    let quarter = propagate(initial, mu, period / 4.0).unwrap();
    assert_vector(quarter.position.0, Vector3::new(0.0, radius, 0.0), 1e-3);
    assert_vector(quarter.velocity.0, Vector3::new(-speed, 0.0, 0.0), 1e-6);

    let ten = propagate(initial, mu, 10.0 * period).unwrap();
    assert_vector(ten.position.0, initial.position.0, 1e-2);
    assert_vector(ten.velocity.0, initial.velocity.0, 1e-5);
}

fn orbit(position: Vector3, velocity: Vector3) -> InertialState {
    InertialState {
        position: Point3(position),
        velocity: Velocity(velocity),
    }
}

fn tangential(speed: f64) -> InertialState {
    orbit(Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, speed, 0.0))
}

fn assert_small_state(actual: InertialState, expected: InertialState) {
    assert_vector(actual.position.0, expected.position.0, 1e-8);
    assert_vector(actual.velocity.0, expected.velocity.0, 1e-8);
}

fn energy(state: InertialState, mu: f64) -> f64 {
    assert!(state.position.0.is_finite() && state.velocity.0.is_finite());
    0.5 * state.velocity.0.dot(state.velocity.0) - mu / state.position.0.norm()
}

fn assert_invariants(initial: InertialState, actual: InertialState, mu: f64) {
    let energy_error = (energy(actual, mu) - energy(initial, mu)).abs();
    assert!(energy_error < 1e-10 * mu / initial.position.0.norm());
    let expected_momentum = initial.position.0.cross(initial.velocity.0);
    let actual_momentum = actual.position.0.cross(actual.velocity.0);
    assert_vector(
        actual_momentum,
        expected_momentum,
        1e-10 * expected_momentum.norm(),
    );
}

#[test]
fn exact_parabolic_motion_has_independent_states_at_both_time_signs() {
    let initial = tangential(2.0);
    assert_eq!(energy(initial, 2.0), 0.0);
    for sign in [-1.0, 1.0] {
        let seconds = sign * 4.0 / 3.0;
        let actual = propagate(initial, 2.0, seconds).unwrap();
        assert_small_state(
            actual,
            orbit(
                Vector3::new(0.0, sign * 2.0, 0.0),
                Vector3::new(-sign, 1.0, 0.0),
            ),
        );
        assert_invariants(initial, actual, 2.0);
        assert_small_state(propagate(actual, 2.0, -seconds).unwrap(), initial);
    }
}

#[test]
fn both_near_escape_speeds_have_distinct_direct_states() {
    let perturbation = 1.0 / (1_u64 << 20) as f64;
    for (sign, position, velocity) in [
        (
            -1.0,
            Vector3::new(-0.000_000_762_940_076_779, 1.999_996_948_241_574_3, 0.0),
            Vector3::new(-1.000_000_953_675_153, 0.999_996_757_505_157, 0.0),
        ),
        (
            1.0,
            Vector3::new(0.000_000_762_938_829_472, 2.000_003_051_757_199, 0.0),
            Vector3::new(-0.999_999_046_326_520_4, 1.000_003_242_490_508_5, 0.0),
        ),
    ] {
        let initial = tangential(2.0 * (1.0 + sign * perturbation));
        assert!(sign * energy(initial, 2.0) > 0.0);
        let actual = propagate(initial, 2.0, 4.0 / 3.0).unwrap();
        assert_small_state(actual, orbit(position, velocity));
        assert_invariants(initial, actual, 2.0);
        assert_small_state(propagate(actual, 2.0, -4.0 / 3.0).unwrap(), initial);
    }
}

#[test]
fn noncircular_ellipse_and_hyperbola_match_independent_states() {
    let semi_major = 2.0_f64;
    let sqrt_three = 3.0_f64.sqrt();
    for (speed, seconds, expected) in [
        (
            1.5_f64.sqrt(),
            TAU * semi_major.sqrt(),
            orbit(
                Vector3::new(-3.0, 0.0, 0.0),
                Vector3::new(0.0, -1.0 / 6.0_f64.sqrt(), 0.0),
            ),
        ),
        (
            sqrt_three,
            2.0 * sqrt_three - 2.0_f64.acosh(),
            orbit(
                Vector3::new(0.0, 3.0, 0.0),
                Vector3::new(-1.0 / sqrt_three, 2.0 / sqrt_three, 0.0),
            ),
        ),
    ] {
        let initial = tangential(speed);
        let actual = propagate(initial, 1.0, seconds).unwrap();
        assert_small_state(actual, expected);
        assert_invariants(initial, actual, 1.0);
        assert_small_state(propagate(actual, 1.0, -seconds).unwrap(), initial);
    }
}

#[test]
fn nonzero_radial_speed_has_signed_motion() {
    // In the analytic parabola, t = D + D³/3. Advance from D = 1 to 2.
    let initial = orbit(Vector3::new(0.0, 2.0, 0.0), Vector3::new(-1.0, 1.0, 0.0));
    let expected = orbit(
        Vector3::new(-3.0, 4.0, 0.0),
        Vector3::new(-4.0 / 5.0, 2.0 / 5.0, 0.0),
    );
    let actual = propagate(initial, 2.0, 10.0 / 3.0).unwrap();
    assert_small_state(actual, expected);
    assert_invariants(initial, actual, 2.0);
    assert_small_state(propagate(expected, 2.0, -10.0 / 3.0).unwrap(), initial);
}

#[test]
fn ellipse_long_arc_agrees_with_apoapsis_and_subdivisions() {
    let initial = tangential(1.5_f64.sqrt());
    let seconds = 10.5 * TAU * 8.0_f64.sqrt();
    let expected = orbit(
        Vector3::new(-3.0, 0.0, 0.0),
        Vector3::new(0.0, -1.0 / 6.0_f64.sqrt(), 0.0),
    );
    let direct = propagate(initial, 1.0, seconds).unwrap();
    assert_small_state(direct, expected);
    let mut stepped = initial;
    for _ in 0..1000 {
        stepped = propagate(stepped, 1.0, seconds / 1000.0).unwrap();
    }
    assert_small_state(stepped, expected);
    assert_small_state(stepped, direct);
}

#[test]
fn orbital_energy_signs_and_invariants_hold_in_three_dimensions() {
    let mu = 4.282837e13;
    let position = Vector3::new(3_600_000.0, 400_000.0, -200_000.0);
    let reference = Vector3::new(-300.0, 3000.0, 900.0);
    // The reference uses the decimal factor 1.41421356.
    let reference_factor = 141_421_356.0 / 100_000_000.0;
    for (factor, sign) in [
        (0.7, -1.0),
        (1.2, -1.0),
        (reference_factor, -1.0),
        (1.9, 1.0),
    ] {
        let initial = orbit(position, reference * factor);
        assert!(sign * energy(initial, mu) > 0.0);
        let actual = propagate(initial, mu, 2000.0).unwrap();
        assert_invariants(initial, actual, mu);
        assert!((actual.position.0 - position).norm() > 1.0);
    }
}

#[test]
fn propagation_validates_inputs_even_at_zero_time() {
    use astra_math::Error;

    let valid = tangential(1.0);
    let rest = tangential(0.0);
    let radial = orbit(valid.position.0, Vector3::new(-1.0, 0.0, 0.0));
    let unresolved = orbit(
        valid.position.0,
        Vector3::new(-1.0, 16.0 * f64::EPSILON, 0.0),
    );
    let nonfinite = Vector3::new(0.0, f64::NAN, 0.0);
    for mu in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            propagate(orbit(nonfinite, Vector3::ZERO), mu, 0.0),
            Err(Error::InvalidMu)
        );
    }
    assert_eq!(
        propagate(orbit(nonfinite, valid.velocity.0), 1.0, 0.0),
        Err(Error::NonFinite)
    );
    assert_eq!(
        propagate(orbit(valid.position.0, nonfinite), 1.0, 0.0),
        Err(Error::NonFinite)
    );
    for seconds in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(propagate(valid, 1.0, seconds), Err(Error::NonFinite));
    }
    assert_eq!(
        propagate(orbit(Vector3::ZERO, Vector3::ZERO), 1.0, 0.0),
        Err(Error::SingularOrigin)
    );
    for degenerate in [rest, radial, unresolved] {
        assert_eq!(propagate(degenerate, 1.0, 0.0), Err(Error::DegenerateOrbit));
        assert_eq!(propagate(degenerate, 1.0, 1.0), Err(Error::DegenerateOrbit));
    }

    for scale in [f64::from_bits(1), 1.0, f64::MAX] {
        let initial = orbit(
            Vector3::new(scale, scale, -0.0),
            Vector3::new(scale, -scale, -0.0),
        );
        let same = propagate(initial, 1.0, -0.0).unwrap();
        assert_eq!(same, initial);
        assert_eq!(same.position.0.z.to_bits(), (-0.0_f64).to_bits());
        assert_eq!(same.velocity.0.z.to_bits(), (-0.0_f64).to_bits());
    }
}

#[test]
fn propagation_rejects_unresolved_periods_and_unrepresentable_scales() {
    use astra_math::Error;

    assert_eq!(
        propagate(tangential(1.0), 1.0, (1_u64 << 21) as f64 * TAU),
        Err(Error::OutOfRange)
    );
    let approach_to_escape = f64::from_bits(std::f64::consts::SQRT_2.to_bits() - 1);
    let alpha = 2.0 - approach_to_escape * approach_to_escape;
    let unresolved_period = TAU / (alpha * alpha.sqrt());
    assert_eq!(
        propagate(tangential(approach_to_escape), 1.0, unresolved_period),
        Err(Error::OutOfRange)
    );

    let unrepresentable_radius = orbit(
        Vector3::new(f64::MAX, f64::MAX, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    assert_eq!(
        propagate(unrepresentable_radius, 1.0, 1.0),
        Err(Error::OutOfRange)
    );
    let unrepresentable_result = orbit(Vector3::new(1e308, 0.0, 0.0), Vector3::new(0.0, 5.0, 0.0));
    assert_eq!(
        propagate(unrepresentable_result, 1e308, 1e308),
        Err(Error::OutOfRange)
    );
}

#[test]
fn parabolic_bracket_exhaustion_is_a_typed_error() {
    use astra_math::Error;

    let initial = orbit(Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 1.0, 1.0));
    assert_eq!(energy(initial, 1.0), 0.0);
    assert_eq!(propagate(initial, 1.0, 1e100), Err(Error::NoConvergence));
}

#[test]
fn eccentric_ellipse_follows_the_analytical_periapsis_approach() {
    // At a = μ = 1, eccentric anomaly E gives t = E - e sin(E).
    let eccentricity = 0.99;
    let minor_axis = (1.0_f64 - eccentricity * eccentricity).sqrt();
    let at = |anomaly: f64| {
        let (sine, cosine) = anomaly.sin_cos();
        let radius = 1.0 - eccentricity * cosine;
        let state = orbit(
            Vector3::new(cosine - eccentricity, minor_axis * sine, 0.0),
            Vector3::new(-sine / radius, minor_axis * cosine / radius, 0.0),
        );
        (state, anomaly - eccentricity * sine)
    };
    let (initial, t0) = at(-2.5);
    let (expected, t1) = at(-0.25);
    let actual = propagate(initial, 1.0, t1 - t0).unwrap();
    assert_small_state(actual, expected);
}

#[test]
fn hyperbolic_arc_rejects_loss_of_transverse_motion() {
    use astra_math::Error;

    let initial = tangential(3.0_f64.sqrt());
    // The true angular momentum stays sqrt(3), but the angle between the
    // output vectors falls below the supported relative separation.
    assert_eq!(propagate(initial, 1.0, 1e18), Err(Error::OutOfRange));
}

#[test]
fn rejects_unresolved_eccentric_periapsis_at_both_time_signs() {
    use astra_math::Error;
    use std::f64::consts::PI;

    for (exponent, fixed_time) in [
        (-16, Some(1.110_720_734_733_548_8)),
        (-15, None),
        (-27, Some(1.110_720_734_539_591_5)),
    ] {
        // The circular speed at the initial radius is 1. A slower tangential
        // start is at apoapsis, and half of 2πa^(3/2) reaches periapsis.
        let speed = 2.0_f64.powi(exponent);
        let alpha = 2.0 - speed * speed;
        let half_period = fixed_time.unwrap_or_else(|| PI / (alpha * alpha.sqrt()));
        let initial = tangential(speed);
        for sign in [1.0, -1.0] {
            assert_eq!(
                propagate(initial, 1.0, sign * half_period),
                Err(Error::OutOfRange),
                "apoapsis speed 2^{exponent}, time sign {sign}"
            );
        }
    }
}

#[test]
fn rejects_unresolved_dimensionless_scales_at_both_time_signs() {
    use astra_math::Error;

    let initial = orbit(
        Vector3::new(1e200, 0.0, 0.0),
        Vector3::new(0.0, 3e-270, 0.0),
    );
    // The true velocity is essentially (-8e-270, 3e-270, 0) for positive
    // time. Scaling time and speed to just a few subnormal steps changes both
    // components materially before the solver starts.
    for seconds in [8e-178, -8e-178] {
        assert_eq!(propagate(initial, 1e308, seconds), Err(Error::OutOfRange));
    }
    assert_eq!(propagate(initial, 1e308, 0.0), Ok(initial));
}

#[test]
fn rejects_subnormal_time_with_resolved_dimensionless_velocity() {
    use astra_math::Error;

    let initial = orbit(Vector3::new(1e200, 0.0, 0.0), Vector3::new(0.0, 1e54, 0.0));
    // The scaled speed is one while the dimensionless time is subnormal.
    assert_eq!(propagate(initial, 1e308, 8e-178), Err(Error::OutOfRange));
    assert_eq!(propagate(initial, 1e308, 1e-178), Err(Error::OutOfRange));
}

#[test]
fn rejects_unresolved_components_with_normal_dimensionless_time() {
    use astra_math::Error;

    let radius = Vector3::new(1e200, 0.0, 0.0);
    // First a subnormal tangential speed, then a third velocity component
    // that rounds to zero while the tangential speed remains normal.
    for (velocity, seconds) in [
        (Vector3::new(0.0, 1e-256, 0.0), 1e-160),
        (Vector3::new(0.0, 1e54, 1e-300), 1e146),
    ] {
        assert_eq!(
            propagate(orbit(radius, velocity), 1e308, seconds),
            Err(Error::OutOfRange)
        );
    }
    let velocity = Vector3::new(0.0, 1e54, 0.0);
    // A divided position component is subnormal, then rounds all the way to zero.
    for offset in [1e-110, 1e-280] {
        let position = Vector3::new(radius.x, offset, 0.0);
        assert_eq!(
            propagate(orbit(position, velocity), 1e308, 1e146),
            Err(Error::OutOfRange)
        );
    }
}

#[test]
fn periapsis_phase_resolution_uses_time_before_period_reduction() {
    use astra_math::Error;
    use std::f64::consts::PI;

    let speed = 2.0_f64.powi(-7);
    let alpha = 2.0 - speed * speed;
    let half_period = PI / (alpha * alpha.sqrt());
    let periapsis = speed * speed / alpha;
    let initial = tangential(speed);
    for sign in [1.0, -1.0] {
        // The small periapsis is still resolved at half a period. Velocity is
        // sensitive to phase here; allow 1e-5 m/s at a speed near 256 m/s.
        let close = propagate(initial, 1.0, sign * half_period).unwrap();
        assert_vector(close.position.0, Vector3::new(-periapsis, 0.0, 0.0), 1e-11);
        assert_vector(
            close.velocity.0,
            Vector3::new(0.0, -speed / periapsis, 0.0),
            1e-5,
        );
        // Adding a full period has the same reduced phase but more uncertainty
        // in elapsed time, enough to exceed the local resolution limit.
        assert_eq!(
            propagate(initial, 1.0, sign * 3.0 * half_period),
            Err(Error::OutOfRange)
        );
    }
}

#[test]
fn rejects_unresolved_near_escape_period_returns_at_both_time_signs() {
    use astra_math::Error;

    let initial = tangential(1.414_213_505_804_552);
    // The period formed from binary64 alpha is about 102 s shorter than
    // the period of the specified input state. A finite remainder, or even
    // a remainder equal to zero, does not resolve the actual motion.
    let computed_period = 98_174_771_728.397_13;
    for seconds in [computed_period, computed_period + 0.001] {
        for sign in [1.0, -1.0] {
            assert_eq!(
                propagate(initial, 1.0, sign * seconds),
                Err(Error::OutOfRange)
            );
        }
    }
}

#[test]
fn rejects_locally_unresolved_removed_turns_even_when_global_phase_passes() {
    use astra_math::Error;

    let speed = 1.998_f64.sqrt();
    let alpha = 2.0 - speed * speed;
    let period = TAU / (alpha * alpha.sqrt());
    // Near the starting periapsis, the estimated scaled-time uncertainty
    // from one removed turn is about 5e-7 at alpha ≈ 0.002. The unamplified
    // estimate is about 1e-9, and the uncertainty in turn count is about
    // 7e-12. Neither of those estimates exceeds its respective limit.
    for seconds in [period, period + 0.001] {
        for sign in [1.0, -1.0] {
            assert_eq!(
                propagate(tangential(speed), 1.0, sign * seconds),
                Err(Error::OutOfRange)
            );
        }
    }
}

#[test]
fn well_resolved_period_returns_preserve_the_remainder_and_direction() {
    let initial = tangential(1.0);
    let remainder = 0.001;
    for sign in [1.0, -1.0] {
        assert_eq!(propagate(initial, 1.0, sign * TAU), Ok(initial));
        let angle: f64 = sign * remainder;
        let (sine, cosine) = angle.sin_cos();
        let actual = propagate(initial, 1.0, sign * (TAU + remainder)).unwrap();
        assert_vector(actual.position.0, Vector3::new(cosine, sine, 0.0), 1e-12);
        assert_vector(actual.velocity.0, Vector3::new(-sine, cosine, 0.0), 1e-12);
    }
}

#[test]
fn unreduced_near_escape_arc_does_not_inherit_period_uncertainty() {
    // A speed component just below 1/sqrt(2) places this state just inside
    // escape. The short signed arc from D=1 to D=0 has the parabolic answer
    // to the stated tolerance, and finishes at a smaller radius.
    let component = std::f64::consts::FRAC_1_SQRT_2.next_down();
    let seconds = 4.0 * std::f64::consts::SQRT_2 / 3.0;
    for sign in [1.0, -1.0] {
        let initial = orbit(
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(sign * component, -sign * component, 0.0),
        );
        assert!(energy(initial, 1.0) < 0.0);
        let actual = propagate(initial, 1.0, sign * seconds).unwrap();
        assert_small_state(actual, tangential(-sign * std::f64::consts::SQRT_2));
    }
}

fn assert_reference_vector(actual: Vector3, expected: Vector3, relative_limit: f64, units: &str) {
    assert!(actual.is_finite() && expected.is_finite());
    let delta = actual - expected;
    let error = delta.x.hypot(delta.y).hypot(delta.z);
    let limit = relative_limit * expected.x.hypot(expected.y).hypot(expected.z);
    assert!(
        error <= limit,
        "{actual:?} vs {expected:?}; error {error}, limit {limit} {units}"
    );
}

fn assert_signed_reference(
    initial: InertialState,
    mu: f64,
    duration: f64,
    expected: InertialState,
    oblique: bool,
) {
    for sign in [1.0, -1.0] {
        let initial = orbit(initial.position.0, initial.velocity.0 * sign);
        let actual = propagate(initial, mu, duration * sign).unwrap();
        assert!(actual.position.0.is_finite() && actual.velocity.0.is_finite());
        let initial_h = initial.position.0.cross(initial.velocity.0);
        let actual_h = actual.position.0.cross(actual.velocity.0);
        assert!(initial_h.is_finite() && actual_h.is_finite());
        assert!(
            actual_h.dot(initial_h) > 0.0,
            "angular momentum changed orientation: {initial_h:?} vs {actual_h:?}"
        );
        if oblique {
            let limit = 16.0
                * f64::EPSILON
                * (actual.position.0.norm() * actual.velocity.0.norm()
                    + initial.position.0.norm() * initial.velocity.0.norm());
            assert_vector(actual_h, initial_h, limit);
        } else {
            assert_reference_vector(actual_h, initial_h, 1e-6, "m²/s");
        }
        assert_reference_vector(actual.position.0, expected.position.0, 1e-8, "m");
        assert_reference_vector(actual.velocity.0, expected.velocity.0 * sign, 1e-8, "m/s");
        let energy_error = (energy(actual, mu) - energy(initial, mu)).abs();
        let energy_scale =
            (mu / initial.position.0.norm()).max(initial.velocity.0.dot(initial.velocity.0));
        assert!(
            energy_error <= 1e-10 * energy_scale,
            "specific energy error {energy_error} J/kg"
        );
    }
}

#[test]
fn incoming_flyby_matches_reference_in_both_time_directions() {
    assert_signed_reference(
        orbit(Vector3::new(1e9, 0.0, 0.0), Vector3::new(-1e4, 0.1, 0.0)),
        1e5,
        3e5,
        orbit(
            Vector3::new(-2_000_000_000.026_065_3, 29_600.000_000_233_536, 0.0),
            Vector3::new(-10_000.000_000_014_8, 0.098_000_000_000_109_53, 0.0),
        ),
        false,
    );
}

#[test]
fn shorter_incoming_flyby_matches_reference_in_both_time_directions() {
    assert_signed_reference(
        orbit(Vector3::new(1e8, 0.0, 0.0), Vector3::new(-1e4, 0.5, 0.0)),
        1e3,
        3e4,
        orbit(
            Vector3::new(-200_000_000.000_228_85, 14_999.200_000_010_318, 0.0),
            Vector3::new(-10_000.000_000_001_5, 0.499_960_000_000_056_25, 0.0),
        ),
        false,
    );
}

#[test]
fn nearby_incoming_flyby_matches_reference_in_both_time_directions() {
    assert_signed_reference(
        orbit(Vector3::new(1e9, 0.0, 0.0), Vector3::new(-1e4, 0.125, 0.0)),
        1e5,
        295_000.0,
        orbit(
            Vector3::new(-1_950_000_000.025_558_7, 36_563.000_000_287_975, 0.0),
            Vector3::new(-10_000.000_000_015, 0.123_400_000_000_140_63, 0.0),
        ),
        false,
    );
}

#[test]
fn nearly_radial_flyby_preserves_angular_momentum_orientation() {
    assert_signed_reference(
        orbit(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(-2048.0, 0.0001, 0.0),
        ),
        1.0,
        3.0 / 2048.0,
        orbit(
            Vector3::new(1.838_987_500_417_765_6, -0.786_225_943_691_992_7, 0.0),
            Vector3::new(1_883.116_813_987_195_2, -805.092_581_555_340_3, 0.0),
        ),
        false,
    );
}

#[test]
fn nearby_nearly_radial_flyby_resolves_the_terminal_state() {
    assert_signed_reference(
        orbit(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(-2048.0, 0.00012, 0.0),
        ),
        1.0,
        3.0 / 2048.0,
        orbit(
            Vector3::new(1.772_174_477_476_992_7, -0.927_051_166_798_562_3, 0.0),
            Vector3::new(1_814.700_523_192_310_8, -949.297_114_249_425_7, 0.0),
        ),
        false,
    );
}

#[test]
fn nearby_nearly_radial_duration_resolves_the_terminal_state() {
    assert_signed_reference(
        orbit(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(-2048.0, 0.0001, 0.0),
        ),
        1.0,
        0.001_337_402_343_75,
        orbit(
            Vector3::new(1.599_000_443_463_352_5, -0.683_623_812_062_037, 0.0),
            Vector3::new(1_883.116_847_679_076_4, -805.092_595_959_696_7, 0.0),
        ),
        false,
    );
}

#[test]
fn oblique_nearly_radial_flyby_preserves_the_orbital_plane() {
    assert_signed_reference(
        orbit(
            Vector3::new(3.0, 4.0, 0.0),
            Vector3::new(-60_000.000_008, -79_999.999_994, 0.0),
        ),
        5.0,
        0.00015,
        orbit(
            Vector3::new(7.999_997_985_460_543, -6.000_002_721_416_648_5, 0.0),
            Vector3::new(79_999.979_683_853_5, -60_000.027_079_852_45, 0.0),
        ),
        true,
    );
}

fn just_above_escape(delta: f64) -> InertialState {
    orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0 + delta, 1.0 - delta),
    )
}

fn assert_escape_speed_lower_bound(initial: InertialState, delta: f64) {
    // In the exact binary inputs, the linear terms in the two squares
    // cancel, leaving twice delta squared in excess of escape speed squared.
    let minimum_speed = std::f64::consts::SQRT_2 * delta;
    for seconds in [1e27, -1e27] {
        let actual = propagate(initial, 1.0, seconds).unwrap();
        let actual = actual.velocity.0;
        assert!(actual.is_finite());
        assert!(
            actual.norm() >= minimum_speed,
            "speed {} below {minimum_speed} m/s",
            actual.norm()
        );
    }
}

#[test]
fn long_escape_arc_resolves_energy_below_one_rounded_dot_product_ulp() {
    let delta = 2.0_f64.powi(-27);
    let initial = just_above_escape(delta);
    assert_escape_speed_lower_bound(initial, delta);
    assert_signed_reference(
        initial,
        1.0,
        1e27,
        orbit(
            Vector3::new(
                -1.059_764_388_486_691e19,
                111_759_189_647.920_1,
                111_759_187_982.578_41,
            ),
            Vector3::new(
                -1.054_566_373_709_138_7e-8,
                1.111_166_638_870_436e-16,
                1.111_166_622_312_763e-16,
            ),
        ),
        false,
    );
}

#[test]
fn nearby_long_escape_arc_preserves_direct_state_and_escape_bound() {
    let delta = 2.0_f64.powi(-26);
    let initial = just_above_escape(delta);
    assert_escape_speed_lower_bound(initial, delta);
    assert_signed_reference(
        initial,
        1.0,
        1e27,
        orbit(
            Vector3::new(
                -2.109_332_631_401_73e19,
                444_556_071_598.446,
                444_556_058_349.642_8,
            ),
            Vector3::new(
                -2.107_567_381_056_538_8e-8,
                4.441_366_248_278_586e-16,
                4.441_366_115_915_558e-16,
            ),
        ),
        false,
    );
}

#[test]
fn unresolved_instantaneous_energy_does_not_spoil_short_escape_motion() {
    let initial = just_above_escape(2.0_f64.powi(-27));
    let expected = orbit(
        Vector3::new(
            0.608_721_781_282_468_8,
            0.884_622_206_987_854_3,
            0.884_622_193_805_956_3,
        ),
        Vector3::new(
            -0.635_834_147_689_268_6,
            0.718_763_503_947_019_6,
            0.718_763_493_236_608_8,
        ),
    );
    for sign in [1.0, -1.0] {
        let actual = propagate(
            orbit(initial.position.0, initial.velocity.0 * sign),
            1.0,
            sign,
        )
        .unwrap();
        assert_small_state(
            actual,
            orbit(expected.position.0, expected.velocity.0 * sign),
        );
    }
}

fn assert_oblique_parabola(m: f64, scaled_time: f64) {
    let radius = m * m + 1.0;
    let initial = orbit(
        Vector3::new(m * m - 1.0, 2.0 * m, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    let seconds = (scaled_time * radius) * std::f64::consts::SQRT_2;
    // The Pythagorean initial radius is exact. Independently solve Barker's
    // equation for D at this physical time, starting from periapsis.
    let elapsed = seconds / (2.0 * radius);
    let mut lower = 0.0;
    let mut upper = 2.0 * elapsed.cbrt();
    for _ in 0..96 {
        let middle = lower + (upper - lower) * 0.5;
        if middle + middle * middle * middle / 3.0 < elapsed {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    let d = lower + (upper - lower) * 0.5;
    let radial = initial.position.0 * radius.recip();
    let transverse = initial.velocity.0;
    let expected = orbit(
        (radial * (1.0 - d * d) + transverse * (2.0 * d)) * radius,
        (transverse - radial * d) * (1.0 + d * d).recip(),
    );
    assert_signed_reference(initial, radius / 2.0, seconds, expected, false);
}

#[test]
fn exact_oblique_parabola_remains_resolved_at_long_duration() {
    assert_oblique_parabola(20_000.0, 1e34);
}

#[test]
fn neighboring_exact_oblique_parabola_remains_resolved() {
    assert_oblique_parabola(20_001.0, 1e34);
}

#[test]
fn oblique_parabola_retains_resolved_shorter_and_smaller_controls() {
    assert_oblique_parabola(20_000.0, 1e32);
    assert_oblique_parabola(200.0, 1e34);
}

#[test]
fn one_ulp_below_parabolic_mu_propagates_a_distinct_hyperbola() {
    let radius = 400_000_001.0_f64;
    let mu = (radius * 0.5).next_down();
    let initial = orbit(
        Vector3::new(399_999_999.0, 40_000.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    let seconds = (1e25 * radius) * std::f64::consts::SQRT_2;
    assert_signed_reference(
        initial,
        mu,
        seconds,
        orbit(
            Vector3::new(
                -7.406_041_179_704_03e25,
                -7.406_041_198_219_133e21,
                1.840_591_868_553_832_7e18,
            ),
            Vector3::new(
                -1.242_628_690_204_953_4e-8,
                -1.242_628_693_311_525_2e-12,
                3.034_242_192_821_215e-16,
            ),
        ),
        false,
    );
}

fn tiny_energy_initial(exponent: i32) -> InertialState {
    orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(2.0_f64.powi(-exponent), 1.0, 1.0),
    )
}

fn negligible_tail_perturbation() -> InertialState {
    // Independent high-precision hyperbolic references for both 2^-100
    // and 2^-600 radial velocities round to these same binary64 values.
    orbit(
        Vector3::new(
            -3.556_893_304_490_063e23,
            843_432_665_301.749_3,
            843_432_665_301.749_3,
        ),
        Vector3::new(
            -2.371_262_202_993_375_4e-12,
            2.811_442_217_672_497_5e-24,
            2.811_442_217_672_497_5e-24,
        ),
    )
}

#[test]
fn an_underflowing_nonzero_square_cannot_certify_an_exact_parabola() {
    // The energy is positive but its perturbation at this duration is
    // smaller than the precision needed for the computed state.
    assert_signed_reference(
        tiny_energy_initial(600),
        1.0,
        1e35,
        negligible_tail_perturbation(),
        false,
    );
}

#[test]
fn a_tiny_representable_energy_preserves_a_resolved_long_arc() {
    assert_signed_reference(
        tiny_energy_initial(100),
        1.0,
        1e35,
        negligible_tail_perturbation(),
        false,
    );
}

#[test]
fn material_energy_near_the_crossover_remains_hyperbolic() {
    let expected = orbit(
        Vector3::new(
            -3.956_265_713_787_918_5e23,
            1_863_815_200_472.119_4,
            1_863_815_200_472.119_4,
        ),
        Vector3::new(
            -2.892_057_162_352_300_3e-12,
            1.109_697_987_303_040_8e-23,
            1.109_697_987_303_040_8e-23,
        ),
    );
    assert_signed_reference(tiny_energy_initial(39), 1.0, 1e35, expected, false);
}

#[test]
fn tiny_energy_does_not_spoil_short_arcs() {
    let expected = orbit(
        Vector3::new(
            0.608_721_781_282_468_8,
            0.884_622_200_396_905_3,
            0.884_622_200_396_905_3,
        ),
        Vector3::new(
            -0.635_834_147_689_268_6,
            0.718_763_498_591_814_2,
            0.718_763_498_591_814_2,
        ),
    );
    for exponent in [100, 600] {
        assert_signed_reference(tiny_energy_initial(exponent), 1.0, 1.0, expected, false);
    }
}

fn transit_initial() -> InertialState {
    orbit(
        Vector3::new((1_u64 << 30) as f64, 0.0, 0.0),
        Vector3::new(-16_384.0, 2.0_f64.powi(-26), 0.0),
    )
}

#[test]
fn fast_unbound_transit_rejects_an_unresolved_endpoint() {
    use astra_math::Error;

    let initial = transit_initial();
    let mu = 2.0_f64.powi(-22);
    for sign in [1.0, -1.0] {
        let initial = orbit(initial.position.0, initial.velocity.0 * sign);
        assert_eq!(
            propagate(initial, mu, sign * 65_536.0),
            Err(Error::OutOfRange)
        );
    }
}

#[test]
fn fast_unbound_transit_preserves_resolved_neighbors() {
    let initial = transit_initial();
    let mu = 2.0_f64.powi(-22);
    for (seconds, x, y, vy) in [
        (
            65_536.062_5,
            -1024.0,
            0.000_976_561_568_677_425_4,
            -1.490_116_119_384_088e-8,
        ),
        (
            65_536.125,
            -2048.0,
            0.000_976_560_637_354_850_8,
            -1.490_116_119_384_596_2e-8,
        ),
    ] {
        let expected = orbit(Vector3::new(x, y, 0.0), Vector3::new(-16_384.0, vy, 0.0));
        assert_signed_reference(initial, mu, seconds, expected, false);
    }
}

fn outbound_initial() -> InertialState {
    orbit(Vector3::new(6.0, 3.0, 2.0), Vector3::new(2.0, 1.0, 2.0))
}

const OUTBOUND_MU: f64 = f64::from_bits(0x403f_7fff_c100_0000);
const OUTBOUND_TIME: f64 = f64::from_bits(0x442f_cd46_69f1_b2f1);
const OUTBOUND_VELOCITY: Vector3 = Vector3::new(
    0.000_361_959_027_071_357_9,
    0.000_180_979_513_535_678_96,
    0.000_953_475_581_525_995_3,
);

#[test]
fn long_outbound_hyperbola_resolves_between_adjacent_anomalies() {
    let initial = outbound_initial();
    let position = Vector3::new(
        1.061_699_474_259_987_4e17,
        5.308_497_371_299_937e16,
        2.796_737_884_440_814e17,
    );
    // Scaling length, time and μ together leaves both physical velocities
    // and the dimensionless trajectory unchanged.
    for scale in [1.0, 2.0_f64.powi(-20), 2.0_f64.powi(20)] {
        assert_signed_reference(
            orbit(initial.position.0 * scale, initial.velocity.0),
            OUTBOUND_MU * scale,
            OUTBOUND_TIME * scale,
            orbit(position * scale, OUTBOUND_VELOCITY),
            true,
        );
    }
}

#[test]
fn long_outbound_hyperbola_preserves_resolved_neighbors() {
    for (seconds, position) in [
        (
            OUTBOUND_TIME.next_down(),
            Vector3::new(
                1.061_699_474_259_987_2e17,
                5.308_497_371_299_936e16,
                2.796_737_884_440_813_8e17,
            ),
        ),
        (
            OUTBOUND_TIME.next_up(),
            Vector3::new(
                1.061_699_474_259_987_5e17,
                5.308_497_371_299_938e16,
                2.796_737_884_440_814_4e17,
            ),
        ),
    ] {
        assert_signed_reference(
            outbound_initial(),
            OUTBOUND_MU,
            seconds,
            orbit(position, OUTBOUND_VELOCITY),
            true,
        );
    }
}

fn near_escape_ellipse(exponent: i32) -> InertialState {
    orbit(
        Vector3::new(
            1.0,
            2.0_f64.powi(-26) * (1.0 - 2.0_f64.powi(-exponent)),
            0.0,
        ),
        Vector3::new(1.0, 1.0_f64.next_down(), 0.0),
    )
}

fn cyclic_axes(vector: Vector3) -> Vector3 {
    Vector3::new(vector.z, vector.x, vector.y)
}

fn transformed(
    state: InertialState,
    length: f64,
    velocity_sign: f64,
    rotate: bool,
) -> InertialState {
    let (p, v) = (state.position.0 * length, state.velocity.0 * velocity_sign);
    if rotate {
        orbit(cyclic_axes(p), cyclic_axes(v))
    } else {
        orbit(p, v)
    }
}

fn assert_direct_state(actual: InertialState, expected: InertialState) {
    assert_reference_vector(actual.position.0, expected.position.0, 1e-8, "m");
    assert_reference_vector(actual.velocity.0, expected.velocity.0, 1e-8, "m/s");
}

fn assert_radial_direction(actual: InertialState, expected: InertialState) {
    let radial = actual.position.0.dot(actual.velocity.0);
    let reference = expected.position.0.dot(expected.velocity.0);
    assert!(
        radial * reference > 0.0,
        "radial motion {radial:e} vs {reference:e}"
    );
}

#[test]
fn nearly_parabolic_ellipse_guards_the_elapsed_half_turn() {
    use astra_math::Error;

    let initial = near_escape_ellipse(20);
    for (length, rotate) in [(1.0, false), (2.0_f64.powi(-20), true)] {
        for time_sign in [1.0, -1.0] {
            for velocity_sign in [1.0, -1.0] {
                for bits in [0x46b1_c583_f01b_1f1c, 0x46b3_fe34_6e1c_033a] {
                    let seconds = f64::from_bits(bits) * length * time_sign;
                    assert_eq!(
                        propagate(
                            transformed(initial, length, velocity_sign, rotate),
                            length,
                            seconds
                        ),
                        Err(Error::OutOfRange),
                        "time bits {bits:x}, time sign {time_sign}, velocity sign {velocity_sign}"
                    );
                }
            }
        }
    }
}

#[test]
fn nearly_parabolic_ellipse_resolves_velocity_or_rejects_near_apoapsis() {
    use astra_math::Error;

    let seconds = f64::from_bits(0x46b1_c583_f018_e66b);
    // Decimal perifocal reference at the exact represented time and inputs.
    let expected = orbit(
        Vector3::new(70_368_711_143_409.266, 4.722_368_734_395_656e21, 0.0),
        Vector3::new(-2.117_581_326_962_207e-22, 3.040_908_944_134_507_6e-27, 0.0),
    );
    for (length, rotate) in [(1.0, false), (2.0_f64.powi(20), true)] {
        for sign in [1.0, -1.0] {
            let initial = transformed(near_escape_ellipse(20), length, sign, rotate);
            let expected = transformed(expected, length, sign, rotate);
            match propagate(initial, length, seconds * length * sign) {
                Ok(actual) => {
                    assert_direct_state(actual, expected);
                    assert_radial_direction(actual, expected);
                }
                Err(Error::OutOfRange) => (),
                Err(error) => panic!("unexpected error near apoapsis: {error:?}"),
            }
        }
    }
}

#[test]
fn nearly_parabolic_ellipse_preserves_resolved_neighbors_at_several_energies() {
    // Decimal perifocal references at roughly 0.875 of the first half turn.
    for (energy_exponent, time_bits, x, y, vx, vy) in [
        (
            20,
            0x46af_19a6_e42b_933d,
            69_697_792_993_587.82,
            4.676_705_922_373_141_4e21,
            3.009_194_341_464_853_4e-20,
            2.033_510_156_930_541e-12,
        ),
        (
            24,
            0x470f_19a5_859c_0f54,
            1_115_051_063_819_031.8,
            7.482_726_124_222_905e22,
            7.562_311_295_589_008e-21,
            5.083_776_530_858_477e-13,
        ),
        (
            40,
            0x488f_18ea_d8c7_dab2,
            7.306_904_569_961_16e19,
            4.903_579_960_423_983e27,
            2.959_217_775_198_102e-23,
            1.985_910_838_447_900_6e-15,
        ),
    ] {
        let expected = orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0));
        for (length, rotate) in [
            (1.0, false),
            (2.0_f64.powi(-20), true),
            (2.0_f64.powi(20), true),
        ] {
            for sign in [1.0, -1.0] {
                let initial =
                    transformed(near_escape_ellipse(energy_exponent), length, sign, rotate);
                let actual = propagate(initial, length, f64::from_bits(time_bits) * length * sign)
                    .unwrap_or_else(|error| {
                        panic!(
                            "neighbor {energy_exponent}, length {length:e}, sign {sign}: {error:?}"
                        )
                    });
                let expected = transformed(expected, length, sign, rotate);
                assert_direct_state(actual, expected);
                assert_radial_direction(actual, expected);
            }
        }
    }
    let expected = orbit(
        Vector3::new(69_678_772_735_883.0, 4.676_705_922_373_141_4e21, 0.0),
        Vector3::new(
            -3.051_132_451_654_434_6e-20,
            -2.033_510_156_930_541e-12,
            0.0,
        ),
    );
    let actual = propagate(
        near_escape_ellipse(20),
        1.0,
        -f64::from_bits(0x46af_19a6_e42b_933d),
    )
    .unwrap();
    assert_direct_state(actual, expected);
    assert_radial_direction(actual, expected);
}

fn signed_epoch_case(
    speed_bits: u64,
    time_bits: u64,
    radial_speed: f64,
    expected: InertialState,
    allow_unresolved: bool,
) {
    use astra_math::Error;

    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(radial_speed, f64::from_bits(speed_bits), 0.0),
    );
    // Matching the elapsed fraction does not fix the initial radial phase.
    for sign in [1.0, -1.0] {
        let initial = transformed(initial, 1.0, sign, false);
        let expected = transformed(expected, 1.0, sign, false);
        match propagate(initial, 1.0, f64::from_bits(time_bits) * sign) {
            Ok(actual) => {
                assert_direct_state(actual, expected);
                assert_radial_direction(actual, expected);
            }
            Err(Error::OutOfRange) if allow_unresolved => (),
            Err(error) => {
                panic!("signed epoch {speed_bits:x} {time_bits:x} {radial_speed}: {error:?}")
            }
        }
    }
}

#[test]
fn nearly_parabolic_ellipse_uses_the_signed_epoch_at_equal_elapsed_phase() {
    for (bits, radial_speed, x, y, vx, vy, allow_unresolved) in [
        (
            0x4250_5b1d_a9c4_1631,
            1.0,
            2.000_000_016_666_513,
            39_999_999.532_556_09,
            -2.499_999_966_715_238_4e-8,
            1.041_662_842_206_799_9e-15,
            false,
        ),
        (
            0x4250_5b1d_a9c4_1631,
            -1.0,
            2.000_000_000_000_153,
            -39_999_999.532_556_09,
            2.499_999_966_715_240_7e-8,
            6.250_038_196_635_215e-16,
            false,
        ),
        (
            0x4250_5b1d_a9c4_00dc,
            1.0,
            2.000_000_024_999_337_7,
            39_999_999.532_556_09,
            -2.499_999_966_715_237_4e-8,
            1.249_983_464_751_490_7e-15,
            true,
        ),
        (
            0x4250_5b1d_a9c4_00dc,
            -1.0,
            1.999_999_991_667_328_3,
            -39_999_999.532_556_09,
            2.499_999_966_715_241_7e-8,
            4.166_831_971_188_307e-16,
            false,
        ),
        (
            0x4250_5b1d_a9c2_80dc,
            1.0,
            2.000_000_174_999_336,
            39_999_999.532_556_09,
            -2.499_999_966_715_218_5e-8,
            4.999_983_552_397_212_4e-15,
            false,
        ),
    ] {
        signed_epoch_case(
            0x3fef_ffff_f294_06b0,
            bits,
            radial_speed,
            orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
            allow_unresolved,
        );
    }
}

#[test]
fn nearly_parabolic_ellipse_resolves_energy_above_the_compensation_transition() {
    for (radial_speed, x, y, vx, vy) in [
        (
            1.0,
            2.000_000_366_666_504_3,
            1_818_181.318_345_253_6,
            -5.499_998_486_998_814e-7,
            5.041_667_436_907_487e-13,
        ),
        (
            -1.0,
            1.999_999_999_999_819_5,
            -1_818_181.318_345_253_6,
            5.499_998_487_001_033e-7,
            3.024_999_006_464_047e-13,
        ),
    ] {
        signed_epoch_case(
            0x3fef_fffe_d8b8_8e08,
            0x41e4_49de_4465_65fb,
            radial_speed,
            orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
            false,
        );
    }
}

// One rounded product and its FMA residual recover each small determinant
// without the two rounding errors of multiplying before subtracting.
fn determinant(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let product = c * d;
    a.mul_add(b, -product) - c.mul_add(d, -product)
}

fn precise_momentum(state: InertialState) -> Vector3 {
    let p = state.position.0;
    let v = state.velocity.0;
    Vector3::new(
        determinant(p.y, v.z, p.z, v.y),
        determinant(p.z, v.x, p.x, v.z),
        determinant(p.x, v.y, p.y, v.x),
    )
}

fn momentum_agrees(initial: InertialState, actual: InertialState) -> bool {
    let initial_h = precise_momentum(initial);
    let actual_h = precise_momentum(actual);
    let limit = 16.0
        * f64::EPSILON
        * (actual.position.0.norm() * actual.velocity.0.norm()
            + initial.position.0.norm() * initial.velocity.0.norm());
    initial_h.dot(actual_h) > 0.0 && (actual_h - initial_h).norm() <= limit
}

fn assert_plane_reference(initial: InertialState, actual: InertialState, expected: InertialState) {
    assert_direct_state(actual, expected);
    assert!(
        momentum_agrees(initial, actual),
        "angular momentum changed: {:?} vs {:?}",
        precise_momentum(initial),
        precise_momentum(actual)
    );
}

fn long_plane_initial() -> InertialState {
    orbit(
        Vector3::new(6.0, -2.0, -3.0),
        Vector3::new(-7.0, 10.0, -5.0),
    )
}

#[test]
fn hyperbolic_endpoint_rejects_a_lost_plane() {
    use astra_math::Error;

    for (length, rotate) in [(1.0, false), (2.0_f64.powi(-20), true)] {
        for sign in [1.0, -1.0] {
            let initial = transformed(long_plane_initial(), length, sign, rotate);
            for seconds in [-65_422_950_342_166.04, -71_965_245_376_382.66] {
                assert_eq!(
                    propagate(initial, length, seconds * sign * length),
                    Err(Error::OutOfRange)
                );
            }
        }
    }
}

#[test]
fn hyperbolic_endpoint_preserves_a_resolved_plane() {
    let expected = orbit(
        Vector3::new(
            228_654_412_513_513.5,
            -326_869_553_522_334.1,
            163_568_928_893_445.62,
        ),
        Vector3::new(
            -6.990_036_717_012_327,
            9.992_504_214_890_468,
            -5.000_353_179_976_539,
        ),
    );
    for (length, rotate) in [(1.0, false), (2.0_f64.powi(20), true)] {
        for sign in [1.0, -1.0] {
            let initial = transformed(long_plane_initial(), length, sign, rotate);
            let actual =
                propagate(initial, length, -32_711_475_171_083.02 * length * sign).unwrap();
            assert_plane_reference(initial, actual, transformed(expected, length, sign, rotate));
        }
    }
}

fn oblique_plane_initial(wide: bool) -> InertialState {
    let velocity = if wide {
        Vector3::new(
            -11.999_999_999_999_805,
            -10.000_000_000_000_206,
            12.000_000_000_000_021,
        )
    } else {
        Vector3::new(
            -11.999_999_999_999_902,
            -10.000_000_000_000_103,
            12.000_000_000_000_01,
        )
    };
    orbit(Vector3::new(6.0, 5.0, -6.0), velocity)
}

fn state_bits(state: InertialState) -> [u64; 6] {
    let p = state.position.0;
    let v = state.velocity.0;
    [
        p.x.to_bits(),
        p.y.to_bits(),
        p.z.to_bits(),
        v.x.to_bits(),
        v.y.to_bits(),
        v.z.to_bits(),
    ]
}

#[test]
fn oblique_input_just_above_the_plane_boundary_propagates() {
    let initial = oblique_plane_initial(false);
    let expected = orbit(
        Vector3::new(
            5.399_991_583_327_111,
            4.499_992_986_105_917,
            -5.399_991_583_327_106,
        ),
        Vector3::new(
            -12.000_348_916_573_603,
            -10.000_290_763_811_52,
            12.000_348_916_573_712,
        ),
    );
    for (length, rotate) in [(1.0, false), (2.0_f64.powi(20), true)] {
        for sign in [1.0, -1.0] {
            let initial = transformed(initial, length, sign, rotate);
            let actual = propagate(initial, length, 0.05 * length * sign).unwrap();
            assert_plane_reference(initial, actual, transformed(expected, length, sign, rotate));
        }
    }
}

#[test]
fn oblique_input_just_above_the_plane_boundary_has_zero_time_identity() {
    let initial = oblique_plane_initial(false);
    for (length, rotate) in [(1.0, false), (2.0_f64.powi(-20), true)] {
        for velocity_sign in [1.0, -1.0] {
            let initial = transformed(initial, length, velocity_sign, rotate);
            for seconds in [0.0, -0.0] {
                assert_eq!(
                    state_bits(propagate(initial, length, seconds).unwrap()),
                    state_bits(initial)
                );
            }
        }
    }
}

#[test]
fn oblique_plane_neighbors_preserve_signed_momentum() {
    use astra_math::Error;

    let initial = oblique_plane_initial(true);
    for (seconds, expected) in [
        (
            0.05,
            orbit(
                Vector3::new(
                    5.399_991_583_327_116,
                    4.499_992_986_105_912,
                    -5.399_991_583_327_106,
                ),
                Vector3::new(
                    -12.000_348_916_573_506,
                    -10.000_290_763_811_623,
                    12.000_348_916_573_722,
                ),
            ),
        ),
        (
            -0.05,
            orbit(
                Vector3::new(
                    6.599_992_636_402_963,
                    5.499_993_863_669_155,
                    -6.599_992_636_402_974,
                ),
                Vector3::new(
                    -11.999_714_522_891_734,
                    -9.999_762_102_410_148,
                    11.999_714_522_891_951,
                ),
            ),
        ),
    ] {
        for sign in [1.0, -1.0] {
            let initial = transformed(initial, 1.0, sign, false);
            let expected = transformed(expected, 1.0, sign, false);
            let actual = propagate(initial, 1.0, seconds * sign).unwrap();
            assert_plane_reference(initial, actual, expected);

            let p = actual.position.0;
            let transverse = precise_momentum(actual).cross(p) * p.dot(p).recip();
            let reversed = orbit(p, actual.velocity.0 - transverse * 2.0);
            assert_direct_state(reversed, expected);
            assert!(
                precise_momentum(reversed).norm()
                    > 32.0 * f64::EPSILON * p.norm() * reversed.velocity.0.norm()
            );
            assert!(precise_momentum(initial).dot(precise_momentum(reversed)) < 0.0);
            assert!(!momentum_agrees(initial, reversed));

            let enlarged = orbit(p, actual.velocity.0 + transverse * 4.0);
            assert_direct_state(enlarged, expected);
            assert!(precise_momentum(initial).dot(precise_momentum(enlarged)) > 0.0);
            assert!(!momentum_agrees(initial, enlarged));
        }
    }
    assert_eq!(
        propagate(
            orbit(initial.position.0, Vector3::new(-12.0, -10.0, 12.0)),
            1.0,
            0.05
        ),
        Err(Error::DegenerateOrbit)
    );
}

#[test]
fn oblique_endpoint_can_lose_its_plane_when_time_alone_is_reversed() {
    use astra_math::Error;

    assert_eq!(
        propagate(oblique_plane_initial(false), 1.0, -0.05),
        Err(Error::OutOfRange)
    );
}

#[test]
fn uncertain_plane_comparison_rejects_the_rounded_tie_below_threshold() {
    use astra_math::Error;

    let separation = 2.0_f64.powi(-47);
    for z in [0.0, 2.0_f64.powi(-94)] {
        for (length, speed, rotate) in [
            (1.0, 1.0, false),
            (2.0_f64.powi(1023), 2.0_f64.powi(-980), true),
        ] {
            let initial = transformed(
                orbit(
                    Vector3::new(1.0, 0.0, 0.0),
                    Vector3::new(1.0, separation, z) * speed,
                ),
                length,
                1.0,
                rotate,
            );
            for seconds in [0.0, -0.0] {
                assert_eq!(
                    propagate(initial, 1.0, seconds),
                    Err(Error::DegenerateOrbit)
                );
            }
        }
    }
}

#[test]
fn uncertain_plane_comparison_accepts_the_rounded_tie_above_threshold() {
    let separation = 2.0_f64.powi(-47);
    for (length, speed, rotate) in [
        (1.0, 1.0, false),
        (2.0_f64.powi(1023), 2.0_f64.powi(-980), true),
    ] {
        let initial = transformed(
            orbit(
                Vector3::new(1.0, 0.0, -0.0),
                Vector3::new(1.0, separation, 2.0_f64.powi(-93)) * speed,
            ),
            length,
            1.0,
            rotate,
        );
        for seconds in [0.0, -0.0] {
            assert_eq!(
                state_bits(propagate(initial, 1.0, seconds).unwrap()),
                state_bits(initial)
            );
        }
    }
}

fn approaching_escape_apoapsis_sample(
    speed_bits: u64,
    time_bits: u64,
    [x, y, vx, vy]: [f64; 4],
    allow_unresolved: bool,
) {
    signed_epoch_case(
        speed_bits,
        time_bits,
        1.0,
        orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
        allow_unresolved,
    );
}

#[test]
fn eccentric_ellipse_requires_outward_motion_before_its_first_apoapsis() {
    // Impose a sign test even when both Cartesian vectors pass tolerance.
    for (speed, time, reference) in [
        (
            0x3fef_fbff_bffe_ded4,
            0x40f9_21f0_e991_1983,
            [
                2.000_488_161_586_216_2,
                2_047.499_598_827_217,
                -0.000_488_161_583_018_518_53,
                4.769_531_928_243_646e-7,
            ],
        ),
        (
            0x3fef_fbff_bff1_1eac,
            0x40f9_21f0_6808_9cb1,
            [
                2.000_488_161_686_17,
                2_047.499_179_396_716,
                -0.000_488_161_682_969_434,
                4.769_533_882_097_541e-7,
            ],
        ),
    ] {
        approaching_escape_apoapsis_sample(speed, time, reference, true);
    }
}

#[test]
fn eccentric_ellipse_requires_inward_motion_after_its_first_apoapsis() {
    for (speed, time, reference) in [
        (
            0x3fef_fbff_bffe_ded4,
            0x40f9_21f0_e991_1d07,
            [
                2.000_488_161_579_822_7,
                2_047.499_598_827_217,
                -0.000_488_161_583_018_521_6,
                4.769_531_897_003_405e-7,
            ],
        ),
        (
            0x3fef_f7cd_cc62_3eeb,
            0x40e1_266d_02c7_2cca,
            [
                2.000_999_496_493_142,
                999.498_747_748_733_5,
                -0.000_999_496_495_377_857_8,
                2.000_994_985_002_733_3e-6,
            ],
        ),
    ] {
        approaching_escape_apoapsis_sample(speed, time, reference, true);
    }
}

#[test]
fn eccentric_ellipse_preserves_resolved_neighbors_on_both_sides_of_apoapsis() {
    // The Decimal perifocal references are for mean anomalies 1e-8 radian
    // before and after the physical apoapsis of each represented ellipse.
    for (speed, time, reference) in [
        (
            0x3fef_fbff_bffe_ded4,
            0x40f9_21f0_e839_8254,
            [
                2.000_488_321_543_827_4,
                2_047.499_598_827_060_5,
                -0.000_488_161_582_942_151_6,
                4.770_313_543_519_449e-7,
            ],
        ),
        (
            0x3fef_fbff_bffe_ded4,
            0x40f9_21f0_eae8_b437,
            [
                2.000_488_001_622_204_4,
                2_047.499_598_827_373,
                -0.000_488_161_583_094_888_5,
                4.768_750_281_692_889e-7,
            ],
        ),
        (
            0x3fef_fbff_bff1_1eac,
            0x40f9_21f0_66b1_0589,
            [
                2.000_488_321_643_764_3,
                2_047.499_179_396_56,
                -0.000_488_161_682_893_067_1,
                4.770_315_497_450_592e-7,
            ],
        ),
        (
            0x3fef_fbff_bff1_1eac,
            0x40f9_21f0_6960_375e,
            [
                2.000_488_001_722_175_6,
                2_047.499_179_396_872_3,
                -0.000_488_161_683_045_804,
                4.768_752_235_469_523e-7,
            ],
        ),
        (
            0x3fef_f7cd_cc62_3eeb,
            0x40e1_266d_01dc_b398,
            [
                2.000_999_608_242_486,
                999.498_747_748_509_8,
                -0.000_999_496_495_153_799_4,
                2.001_106_902_138_752e-6,
            ],
        ),
        (
            0x3fef_f7cd_cc62_3eeb,
            0x40e1_266d_03b1_a395,
            [
                2.000_999_384_748_27,
                999.498_747_748_957_2,
                -0.000_999_496_495_601_907_3,
                2.000_883_072_345_890_8e-6,
            ],
        ),
    ] {
        approaching_escape_apoapsis_sample(speed, time, reference, false);
    }
}

#[test]
fn tangential_ellipse_requires_inward_motion_just_after_its_first_apoapsis() {
    signed_epoch_case(
        0x3ff6_9f2b_a05d_794b,
        0x40f8_411e_1f5e_0067,
        0.0,
        orbit(
            Vector3::new(-1_999.000_000_000_522_5, -4.470_995_316_946_357e-12, 0.0),
            Vector3::new(
                1.581_921_846_700_110_6e-15,
                -0.000_707_283_624_200_553_5,
                0.0,
            ),
        ),
        true,
    );
}

#[test]
fn tangential_ellipse_preserves_resolved_neighbors_on_both_sides_of_apoapsis() {
    for (time, y, vx) in [
        (
            0x40f8_411e_1e12_67f6,
            2.236_627_203_109_940_7e-7,
            -7.913_605_773_892_678e-11,
        ),
        (
            0x40f8_411e_20a9_9573,
            -2.236_627_182_656_919_7e-7,
            7.913_605_701_526_059e-11,
        ),
    ] {
        signed_epoch_case(
            0x3ff6_9f2b_a05d_794b,
            time,
            0.0,
            orbit(
                Vector3::new(-1_999.000_000_000_522_5, y, 0.0),
                Vector3::new(vx, -0.000_707_283_624_200_553_5, 0.0),
            ),
            false,
        );
    }
}

#[test]
fn tangential_ellipse_keeps_the_radial_sign_within_one_time_ulp_of_apoapsis() {
    use astra_math::Error;

    // Decimal perifocal endpoints with agreement at 95 and 145 digits.
    // The tight instant may be rejected if its sign cannot be certified.
    // The adjacent representable durations must still compute.
    for (speed, time, x, y, vx, vy, allow_unresolved) in [
        (
            0x3ff6_9f2b_a05d_794b,
            0x40f8_411e_1f5d_feb5,
            -1_999.000_000_000_522_5,
            -4.123_514_614_473_131_4e-15,
            1.458_976_668_818_661_6e-18,
            -0.000_707_283_624_200_553_5,
            true,
        ),
        (
            0x3ff6_9f2b_a05d_794b,
            0x40f8_411e_1f5d_feb4,
            -1_999.000_000_000_522_5,
            6.168_816_727_305_401_5e-15,
            -2.182_642_847_382_472e-18,
            -0.000_707_283_624_200_553_5,
            false,
        ),
        (
            0x3ff6_9f2b_a05d_794b,
            0x40f8_411e_1f5d_feb6,
            -1_999.000_000_000_522_5,
            -1.441_584_595_625_166_4e-14,
            5.100_596_185_019_795e-18,
            -0.000_707_283_624_200_553_5,
            false,
        ),
        (
            0x3ff6_9f06_8b3f_0d62,
            0x40f5_05f7_04b0_ff24,
            -1_817.181_818_181_144_3,
            1.100_022_938_173_511_6e-14,
            -4.281_617_083_092_491e-18,
            -0.000_778_031_447_380_927_5,
            true,
        ),
        (
            0x3ff6_9f06_8b3f_0d62,
            0x40f5_05f7_04b0_ff26,
            -1_817.181_818_181_144_3,
            -1.164_346_595_284_653_1e-14,
            4.531_983_925_070_658e-18,
            -0.000_778_031_447_380_927_5,
            true,
        ),
    ] {
        let initial = tangential(f64::from_bits(speed));
        let expected = orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0));
        for (length, rotate) in [(1.0, false), (2.0_f64.powi(20), true)] {
            for sign in [1.0, -1.0] {
                let initial = transformed(initial, length, sign, rotate);
                let expected = transformed(expected, length, sign, rotate);
                match propagate(initial, length, f64::from_bits(time) * length * sign) {
                    Ok(actual) => {
                        assert_direct_state(actual, expected);
                        assert_radial_direction(actual, expected);
                    }
                    Err(Error::OutOfRange) if allow_unresolved => (),
                    Err(error) => panic!("near-apoapsis time {time:x}: {error:?}"),
                }
            }
        }
    }
}

fn moderate_ellipse_arcs(cases: &[(u64, [f64; 4])]) {
    for &(bits, [x, y, vx, vy]) in cases {
        signed_epoch_case(
            1.25_f64.to_bits(),
            bits,
            0.03125,
            orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
            false,
        );
    }
}

#[test]
fn moderate_eccentric_ellipse_preserves_resolved_endpoints_after_many_turns() {
    moderate_ellipse_arcs(&[
        (
            0x410a_9842_040b_63c9,
            [
                -3.355_311_749_902_968,
                0.948_990_776_000_322_8,
                -0.186_475_050_019_516_6,
                -0.319_802_443_873_750_6,
            ],
        ),
        (
            0x410a_9844_ca24_9bdd,
            [
                -3.415_223_089_769_834,
                0.836_824_662_948_617_9,
                -0.159_140_175_336_828_78,
                -0.327_014_530_839_167_5,
            ],
        ),
    ]);
}

#[test]
fn moderate_eccentric_ellipse_preserves_resolved_phase_and_duration_neighbors() {
    moderate_ellipse_arcs(&[
        (
            0x410a_9836_eba6_8377,
            [
                -3.019_544_914_615_466_3,
                1.366_538_040_552_532_5,
                -0.298_595_182_921_569_4,
                -0.278_836_164_925_586_3,
            ],
        ),
        (
            0x40d5_4893_9dbc_994c,
            [
                -3.355_311_749_901_741_5,
                0.948_990_776_002_426_3,
                -0.186_475_050_020_037_2,
                -0.319_802_443_873_603_4,
            ],
        ),
    ]);
}

fn signed_dot_of_returned_bits(state: InertialState) -> f64 {
    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let sum = a + b;
        let rounded_b = sum - a;
        (sum, (a - (sum - rounded_b)) + (b - rounded_b))
    }

    let p = state.position.0;
    let v = state.velocity.0;
    let x = p.x * v.x;
    let y = p.y * v.y;
    let z = p.z * v.z;
    let (xy, xy_error) = two_sum(x, y);
    let (dot, dot_error) = two_sum(xy, z);
    dot + (xy_error
        + dot_error
        + p.x.mul_add(v.x, -x)
        + p.y.mul_add(v.y, -y)
        + p.z.mul_add(v.z, -z))
}

fn oblique_apsidal_reference(
    time: u64,
    [x, y, z, vx, vy, vz]: [f64; 6],
    expected_sign: f64,
    allow_unresolved: bool,
) {
    use astra_math::Error;

    let initial = orbit(
        Vector3::new(5.0, -3.0, 7.0),
        Vector3::new(0.375, 0.625, 0.0),
    );
    let expected = orbit(Vector3::new(x, y, z), Vector3::new(vx, vy, vz));
    for (length, rotate) in [
        (1.0, false),
        (2.0_f64.powi(20), true),
        (2.0_f64.powi(-20), true),
    ] {
        for mirror in [1.0, -1.0] {
            let initial = transformed(initial, length, mirror, rotate);
            let expected = transformed(expected, length, mirror, rotate);
            match propagate(
                initial,
                3.75 * length,
                f64::from_bits(time) * length * mirror,
            ) {
                Ok(actual) => {
                    assert_direct_state(actual, expected);
                    let radial = signed_dot_of_returned_bits(actual);
                    assert!(
                        radial * expected_sign * mirror > 0.0,
                        "time {time:x}, scale {length:e}, mirror {mirror}: signed dot {radial:e}, expected sign {expected_sign}"
                    );
                }
                Err(Error::OutOfRange) if allow_unresolved => (),
                Err(error) => panic!("oblique apsis {time:x}: {error:?}"),
            }
        }
    }
}

#[test]
fn oblique_periapsis_departure_preserves_the_physical_sign_near_half_a_turn() {
    // At this exact elapsed time the orbit is still before apoapsis.
    // The independently rounded reference vectors have a negative dot
    // even though the unrounded state is moving outward.
    oblique_apsidal_reference(
        0x4052_aae4_0c06_b207,
        [
            -9.097_308_928_525_978,
            5.458_385_357_115_588,
            -12.736_232_499_936_369,
            -0.206_104_905_827_772_4,
            -0.343_508_176_379_620_7,
            -1.394_010_646_809_659e-17,
        ],
        1.0,
        true,
    );
}

#[test]
fn oblique_periapsis_departure_preserves_the_physical_sign_in_reverse_time() {
    for (time, reference) in [
        (
            0xc052_aae4_0c06_b206,
            [
                -9.097_308_928_525_981,
                5.458_385_357_115_581,
                -12.736_232_499_936_369,
                -0.206_104_905_827_772_33,
                -0.343_508_176_379_620_8,
                1.629_607_695_972_343_2e-16,
            ],
        ),
        (
            0xc052_aae4_0c06_b207,
            [
                -9.097_308_928_525_978,
                5.458_385_357_115_587,
                -12.736_232_499_936_369,
                -0.206_104_905_827_772_4,
                -0.343_508_176_379_620_7,
                1.394_010_646_809_659e-17,
            ],
        ),
    ] {
        oblique_apsidal_reference(time, reference, -1.0, true);
    }
}

#[test]
fn oblique_periapsis_departure_preserves_resolved_neighbors_of_apoapsis() {
    // Independently computed endpoints at roughly half a turn ±1e-8 turns.
    for (time, sign, reference) in [
        (
            0x4052_aae4_05c3_2a6f,
            1.0,
            [
                -9.097_308_620_728_208,
                5.458_385_870_111_852,
                -12.736_232_499_936_358,
                -0.206_104_917_013_786_9,
                -0.343_508_169_668_011_6,
                -1.566_042_055_986_501e-8,
            ],
        ),
        (
            0x4052_aae4_124a_399f,
            -1.0,
            [
                -9.097_309_236_323_731,
                5.458_384_844_119_313,
                -12.736_232_499_936_358,
                -0.206_104_894_641_757_55,
                -0.343_508_183_091_229_2,
                1.566_042_053_198_479_7e-8,
            ],
        ),
        (
            0xc052_aae4_05c3_2a6f,
            -1.0,
            [
                -9.097_309_236_323_731,
                5.458_384_844_119_312,
                -12.736_232_499_936_358,
                -0.206_104_894_641_757_55,
                -0.343_508_183_091_229_2,
                1.566_042_055_986_501e-8,
            ],
        ),
        (
            0xc052_aae4_124a_399f,
            1.0,
            [
                -9.097_308_620_728_208,
                5.458_385_870_111_851,
                -12.736_232_499_936_358,
                -0.206_104_917_013_786_9,
                -0.343_508_169_668_011_6,
                -1.566_042_053_198_479_7e-8,
            ],
        ),
    ] {
        oblique_apsidal_reference(time, reference, sign, false);
    }
}

fn repeated_ellipse_initial(radial_bits: u64) -> InertialState {
    orbit(
        Vector3::new(1.0, 0.0, -0.0),
        Vector3::new(f64::from_bits(radial_bits), 2.0_f64.powi(-45), 0.0),
    )
}

fn repeated_ellipse_reference(
    initial: InertialState,
    time: u64,
    [x, y, vx, vy]: [f64; 4],
    allow_unresolved: bool,
) {
    use astra_math::Error;

    let expected = orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0));
    for (length, rotate) in [
        (1.0, false),
        (2.0_f64.powi(20), true),
        (2.0_f64.powi(-20), true),
    ] {
        for mirror in [1.0, -1.0] {
            let initial = transformed(initial, length, mirror, rotate);
            let expected = transformed(expected, length, mirror, rotate);
            match propagate(initial, length, f64::from_bits(time) * length * mirror) {
                Ok(actual) => {
                    assert_direct_state(actual, expected);
                    assert_radial_direction(actual, expected);
                }
                Err(Error::OutOfRange) if allow_unresolved => (),
                Err(error) => panic!("repeated ellipse time {time:x}: {error:?}"),
            }
        }
    }
}

#[test]
fn nearly_parabolic_ellipse_checks_velocity_at_its_second_apoapsis() {
    // Decimal perifocal solution from the exact represented inputs,
    // with independent calculations at 95 and 145 digits.
    repeated_ellipse_reference(
        repeated_ellipse_initial(0x3ff6_a09e_393d_fed2),
        0x421a_a844_a802_c494,
        [
            4_194_303.998_255_59,
            1.685_873_738_762_76e-7,
            6.035_249_171_660_41e-20,
            6.776_263_580_855_075e-21,
        ],
        true,
    );
}

#[test]
fn nearly_radial_ellipse_checks_velocity_at_its_second_apoapsis() {
    repeated_ellipse_reference(
        repeated_ellipse_initial(0x3ff6_732f_8d0e_2f77),
        0x409a_a65f_a845_2d30,
        [
            64.000_000_000_000_2,
            2.552_263_176_840_337_2e-12,
            4.532_280_346_431_406e-16,
            4.440_892_098_500_793e-16,
        ],
        true,
    );
}

#[test]
fn repeated_ellipse_preserves_resolved_neighbors_at_several_revolutions() {
    let narrow = repeated_ellipse_initial(0x3ff6_a09e_393d_fed2);
    let wide = repeated_ellipse_initial(0x3ff6_732f_8d0e_2f77);
    for (initial, time, reference) in [
        (
            narrow,
            0x421a_a78b_4ae0_c68b,
            [
                4_194_303.736_111_585,
                1.685_873_427_600_494_6e-7,
                1.726_334_987_296_320_8e-7,
                1.371_515_652_462_816e-20,
            ],
        ),
        (
            narrow,
            0x421a_a832_1eb2_9193,
            [
                4_194_303.995_634_15,
                1.685_873_717_129_573_1e-7,
                1.726_334_916_092_601e-8,
                7.470_152_884_726_804e-21,
            ],
        ),
        (
            wide,
            0x409a_a5a6_4b23_2d36,
            [
                63.999_996_000_000_12,
                2.552_182_628_591_675_2e-12,
                4.419_417_566_605_167e-5,
                4.458_516_065_817_22e-16,
            ],
        ),
        (
            wide,
            0x409a_a64d_1ef4_f9fd,
            [
                63.999_999_960_000_196,
                2.552_255_136_371_785_7e-12,
                4.419_417_384_734_297e-6,
                4.442_654_520_139_765e-16,
            ],
        ),
        (
            wide,
            0x409a_a672_3195_6063,
            [
                63.999_999_960_000_196,
                2.552_271_214_118_559_3e-12,
                -4.419_417_383_827_840_5e-6,
                4.439_129_671_310_706e-16,
            ],
        ),
        (
            wide,
            0x409a_a719_0567_2d2a,
            [
                63.999_996_000_000_12,
                2.552_343_406_056_095e-12,
                -4.419_417_566_514_521e-5,
                4.423_267_576_072_808e-16,
            ],
        ),
        (
            wide,
            0x40af_1856_406e_f997,
            [
                63.999_996_000_000_12,
                2.552_182_628_591_675_2e-12,
                4.419_417_566_598_444e-5,
                4.458_516_065_817_193e-16,
            ],
        ),
        (
            wide,
            0x40af_190f_9d90_f990,
            [
                63.999_996_000_000_12,
                2.552_343_406_056_095e-12,
                -4.419_417_566_510_141e-5,
                4.423_267_576_072_825e-16,
            ],
        ),
    ] {
        repeated_ellipse_reference(initial, time, reference, false);
    }
}

#[test]
fn nearly_parabolic_ellipse_keeps_the_local_phase_limit_after_folding_two_turns() {
    use astra_math::Error;

    let initial = repeated_ellipse_initial(0x3ff6_a09e_393d_fed2);
    for bits in [0x421a_a857_3152_f795, 0x421a_a8fe_0524_c29d] {
        for (length, rotate) in [(1.0, false), (2.0_f64.powi(20), true)] {
            for sign in [1.0, -1.0] {
                assert_eq!(
                    propagate(
                        transformed(initial, length, sign, rotate),
                        length,
                        f64::from_bits(bits) * length * sign,
                    ),
                    Err(Error::OutOfRange)
                );
            }
        }
    }
}

#[test]
fn first_apoapsis_remains_resolved_at_the_energy_refinement_boundary() {
    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(-0.75, f64::from_bits(0x3ff3_2d43_5949_60a5), 0.0),
    );
    for (time, reference) in [
        (
            0x40f9_2205_15ba_1dec,
            [
                -894.313_868_352_423_4,
                -1_841.619_990_283_284,
                0.000_526_624_742_118_804_3,
                -0.000_255_735_612_017_729_13,
            ],
        ),
        (
            0x40f9_2205_15cf_b4b4,
            [
                -894.313_868_341_580_8,
                -1_841.619_990_288_549_4,
                0.000_526_624_744_264_606_5,
                -0.000_255_735_607_598_976,
            ],
        ),
    ] {
        repeated_ellipse_reference(initial, time, reference, false);
    }
}

#[test]
fn first_apoapsis_preserves_the_adjacent_representable_velocity_control() {
    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(-0.75, f64::from_bits(0x3ff3_2d43_5949_60a6), 0.0),
    );
    for (time, reference) in [
        (
            0x40f9_2205_15ba_3484,
            [
                -894.313_868_352_911_8,
                -1_841.619_990_284_288,
                0.000_526_624_742_118_517_7,
                -0.000_255_735_612_017_588_67,
            ],
        ),
        (
            0x40f9_2205_15cf_cb4c,
            [
                -894.313_868_342_069_1,
                -1_841.619_990_289_553_2,
                0.000_526_624_744_264_319_9,
                -0.000_255_735_607_598_835_55,
            ],
        ),
    ] {
        repeated_ellipse_reference(initial, time, reference, false);
    }
}

#[test]
fn weak_tangential_ellipse_preserves_short_arcs_from_its_apoapsis() {
    let initial = tangential(2.0_f64.powi(-20));
    for (time, x, y, vx, vy) in [
        (
            0x3eb0_c6f7_a0b5_ed8d,
            0.999_999_999_999_5,
            9.536_743_164_060_91e-13,
            -1.000_000_000_000_333_3e-6,
            9.536_743_164_057_731e-7,
        ),
        (
            0x3d06_849b_86a1_2b9b,
            1.0,
            9.536_743_164_062_5e-21,
            -1e-14,
            9.536_743_164_062_5e-7,
        ),
    ] {
        repeated_ellipse_reference(initial, time, [x, y, vx, vy], false);
        repeated_ellipse_reference(initial, time | (1 << 63), [x, -y, -vx, vy], false);
    }
}

#[test]
fn weak_tangential_ellipse_checks_velocity_even_when_the_rounded_remainder_is_zero() {
    repeated_ellipse_reference(
        tangential(2.0_f64.powi(-42)),
        0x40a1_c583_1add_62e4,
        [
            1.0,
            -1.690_669_372_850_997e-26,
            7.435_642_536_697_715e-14,
            2.273_736_754_432_320_6e-13,
        ],
        true,
    );
}

#[test]
fn weak_tangential_ellipse_preserves_resolved_neighbors_of_a_zero_remainder() {
    let initial = tangential(2.0_f64.powi(-42));
    for (time, reference) in [
        (
            0x40a1_c583_1198_baca,
            [
                0.999_999_997_5,
                -1.607_774_682_191_625e-17,
                7.071_067_849_331_888e-5,
                2.273_736_748_747_978_7e-13,
            ],
        ),
        (
            0x40a1_c583_2422_0afe,
            [
                0.999_999_997_5,
                1.607_774_678_810_286_3e-17,
                -7.071_067_834_460_604e-5,
                2.273_736_748_747_978_7e-13,
            ],
        ),
    ] {
        repeated_ellipse_reference(initial, time, reference, false);
    }
}

#[test]
fn tangential_ellipse_preserves_signed_motion_at_later_apoapses() {
    // At each represented time the independently computed state has
    // just passed the corresponding apoapsis, on the second, third,
    // or eleventh revolution.
    let initial = tangential(f64::from_bits(0x3ff6_9f2b_a05d_794b));
    for (time, y, vx) in [
        (
            0x4112_30d6_9786_7f08,
            -2.266_287_518_519_793e-14,
            8.018_549_522_657_118e-18,
        ),
        (
            0x411e_5165_a735_7e62,
            -1.032_524_173_058_712_6e-14,
            3.653_263_827_892_174e-18,
        ),
        (
            0x413f_d577_892b_5e4e,
            -1.586_401_262_963_855e-13,
            5.612_984_665_859_983e-17,
        ),
    ] {
        repeated_ellipse_reference(
            initial,
            time,
            [
                -1_999.000_000_000_522_5,
                y,
                vx,
                -0.000_707_283_624_200_553_5,
            ],
            false,
        );
    }
}

#[test]
fn tangential_ellipse_preserves_the_adjacent_resolved_side_at_later_apoapses() {
    let initial = tangential(f64::from_bits(0x3ff6_9f2b_a05d_794b));
    for (time, y, vx) in [
        (
            0x4112_30d6_9786_7f07,
            1.850_645_018_191_620_3e-14,
            -6.547_928_542_147_416e-18,
        ),
        (
            0x413f_d577_892b_5e4d,
            6.037_175_172_071_032e-15,
            -2.136_065_600_618_308_7e-18,
        ),
    ] {
        repeated_ellipse_reference(
            initial,
            time,
            [
                -1_999.000_000_000_522_5,
                y,
                vx,
                -0.000_707_283_624_200_553_5,
            ],
            false,
        );
    }
}

#[test]
fn a_nominal_folded_return_can_preserve_a_resolved_weak_tangential_velocity() {
    let initial = tangential(2.0_f64.powi(-16));
    let expected = orbit(
        Vector3::new(1.0, -3.336_253_124_074_433e-21, 0.0),
        Vector3::new(2.186_446_847_393_420_5e-16, 1.525_878_906_25e-5, 0.0),
    );
    for sign in [1.0, -1.0] {
        let start = transformed(initial, 1.0, sign, false);
        let reference = transformed(expected, 1.0, sign, false);
        let actual = propagate(start, 1.0, f64::from_bits(0x4001_c583_1aea_b706) * sign).unwrap();
        assert_direct_state(actual, reference);
    }
}

#[test]
fn a_zero_remainder_checks_velocity_for_a_nonapsidal_departure() {
    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(-2.0_f64.powi(-44), 2.0_f64.powi(-42), 0.0),
    );
    repeated_ellipse_reference(
        initial,
        0x40a1_c583_1add_62e4,
        [
            1.0,
            -1.690_669_372_976_339e-26,
            1.751_300_651_168_173e-14,
            2.273_736_754_432_320_6e-13,
        ],
        true,
    );
}

#[test]
fn a_zero_remainder_checks_velocity_without_an_absolute_speed_cutoff() {
    repeated_ellipse_reference(
        tangential(2.0_f64.powi(-10)),
        0x4131_c583_f01f_907b,
        [
            1.0,
            -2.864_697_625_587_074e-14,
            2.933_450_368_601_163_5e-11,
            0.000_976_562_5,
        ],
        true,
    );
}

#[test]
fn a_zero_remainder_preserves_a_resolved_nonapsidal_return() {
    repeated_ellipse_reference(
        orbit(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(2.0_f64.powi(-11), 2.0_f64.powi(-10), 0.0),
        ),
        0x40a1_c584_2570_1e7c,
        [
            1.000_000_000_000_000_2,
            3.109_133_232_058_422e-16,
            0.000_488_281_249_681_624_74,
            0.000_976_562_5,
        ],
        false,
    );
}

fn outer_apsis_reference(speed: f64, time: u64, [x, y, vx, vy]: [f64; 4]) {
    // At an exactly tangential start, reversing time alone reflects
    // position across the initial radius and reverses the radial speed.
    let initial = tangential(speed);
    for (length, rotate) in [
        (1.0, false),
        (2.0_f64.powi(20), true),
        (2.0_f64.powi(-20), true),
    ] {
        for time_sign in [1.0, -1.0] {
            let expected = orbit(
                Vector3::new(x, y * time_sign, 0.0),
                Vector3::new(vx * time_sign, vy, 0.0),
            );
            for mirror in [1.0, -1.0] {
                let initial = transformed(initial, length, mirror, rotate);
                let expected = transformed(expected, length, mirror, rotate);
                let actual = propagate(
                    initial,
                    length,
                    f64::from_bits(time) * length * time_sign * mirror,
                )
                .unwrap_or_else(|error| panic!("outer apsis time {time:x}: {error:?}"));
                assert_plane_reference(initial, actual, expected);
                let radial = signed_dot_of_returned_bits(actual);
                assert!(
                    radial * vx.signum() * time_sign * mirror > 0.0,
                    "outer apsis time {time:x}: radial dot {radial:e}, expected sign {}",
                    vx.signum() * time_sign * mirror
                );
            }
        }
    }
}

#[test]
fn folded_outer_apsis_resolves_velocity_after_ten_thousand_turns() {
    // The independently computed outward direction is positive before
    // rounding the reference vectors. The adjacent instants straddle it.
    for (time, y, vx) in [
        (
            0x40d5_b19a_9a90_7329,
            -3.635_437_928_099_861e-16,
            1.489_075_375_349_703e-12,
        ),
        (
            0x40d5_b19a_9a90_7328,
            -1.251_722_212_510_111_4e-15,
            5.127_054_182_441_416e-12,
        ),
        (
            0x40d5_b19a_9a90_732a,
            5.246_346_268_901_392e-16,
            -2.148_903_431_742_01e-12,
        ),
    ] {
        outer_apsis_reference(2.0_f64.powi(-12), time, [1.0, y, vx, 0.000_244_140_625]);
    }
}

#[test]
fn folded_outer_apsis_resolves_velocity_after_one_million_turns() {
    for (time, y, vx) in [
        (
            0x4140_f2c0_c8c0_d9f8,
            -3.990_709_295_979_911e-14,
            1.634_594_527_633_371_5e-10,
        ),
        (
            0x4140_f2c0_c8c0_d9f7,
            -1.535_939_306_814_151_4e-13,
            6.291_207_400_710_764e-10,
        ),
        (
            0x4140_f2c0_c8c0_d9f9,
            7.377_974_476_181_692e-14,
            -3.022_018_345_444_021e-10,
        ),
    ] {
        outer_apsis_reference(2.0_f64.powi(-12), time, [1.0, y, vx, 0.000_244_140_625]);
    }
}

#[test]
fn folded_outer_apsis_preserves_resolved_offsets_even_at_low_transverse_speed() {
    for (speed, time, reference) in [
        (
            2.0_f64.powi(-12),
            0x4140_f2c0_c828_4378,
            [
                0.999_989_157_938_330_5,
                -1.136_864_308_436_635_3e-6,
                0.004_656_646_695_004_089,
                0.000_244_137_977_983_588_6,
            ],
        ),
        (
            2.0_f64.powi(-12),
            0x4140_f2c0_c959_7078,
            [
                0.999_989_157_939_852_9,
                1.136_864_228_623_314_7e-6,
                -0.004_656_646_368_078_094,
                0.000_244_137_977_983_960_3,
            ],
        ),
        (
            2.0_f64.powi(-15),
            0x40d5_b19a_89f3_bd87,
            [
                0.999_999_999_338_255_5,
                -1.110_223_040_259_359_4e-9,
                3.637_978_860_729_281_5e-5,
                3.051_757_810_480_516e-5,
            ],
        ),
        (
            2.0_f64.powi(-15),
            0x40d5_b19a_8b24_ea87,
            [
                0.999_999_999_338_255_6,
                1.110_223_008_501_164_3e-9,
                -3.637_978_756_664_028e-5,
                3.051_757_810_480_516_2e-5,
            ],
        ),
    ] {
        outer_apsis_reference(speed, time, reference);
    }
}

#[test]
fn folded_outer_apsis_preserves_the_resolved_higher_transverse_speed_controls() {
    for (speed, time, reference) in [
        (
            2.0_f64.powi(-11),
            0x40d5_b19a_cac7_78f9,
            [
                0.999_999_999_338_255_5,
                -1.776_356_857_654_272_7e-8,
                3.637_978_846_883_362_5e-5,
                0.000_488_281_249_676_882_54,
            ],
        ),
        (
            2.0_f64.powi(-11),
            0x40d5_b19a_cbf8_a5f9,
            [
                0.999_999_999_338_255_6,
                1.776_356_820_362_565_3e-8,
                -3.637_978_770_509_945_6e-5,
                0.000_488_281_249_676_882_6,
            ],
        ),
        (
            0.5,
            0x4144_b4f0_77dc_d039,
            [
                0.999_989_157_953_631_2,
                -0.002_328_298_038_546_356_6,
                0.004_656_633_942_673_56,
                0.499_994_578_932_733_97,
            ],
        ),
        (
            0.5,
            0x4144_b4f0_790d_fd39,
            [
                0.999_989_157_953_939_9,
                0.002_328_298_005_393_475_5,
                -0.004_656_633_876_366_18,
                0.499_994_578_932_888_4,
            ],
        ),
    ] {
        outer_apsis_reference(speed, time, reference);
    }
}

fn signed_ellipse_case(
    initial: InertialState,
    mu: f64,
    time: u64,
    expected: InertialState,
    physical_sign: f64,
    allow_unresolved: bool,
) {
    use astra_math::Error;

    for (length, rotate) in [
        (1.0, false),
        (2.0_f64.powi(20), true),
        (2.0_f64.powi(-20), true),
    ] {
        for sign in [1.0, -1.0] {
            let initial = transformed(initial, length, sign, rotate);
            let expected = transformed(expected, length, sign, rotate);
            match propagate(initial, mu * length, f64::from_bits(time) * length * sign) {
                Ok(actual) => {
                    assert_plane_reference(initial, actual, expected);
                    let radial = signed_dot_of_returned_bits(actual);
                    assert!(
                        radial * physical_sign * sign > 0.0,
                        "time {time:x}, scale {length:e}, mirror {sign}: signed dot {radial:e}, expected sign {}",
                        physical_sign * sign
                    );
                }
                Err(Error::OutOfRange) if allow_unresolved => (),
                Err(error) => panic!("ellipse time {time:x}: {error:?}"),
            }
        }
    }
}

#[test]
fn elliptic_cap_rejects_the_first_representable_time_above_it() {
    use astra_math::Error;

    let speed = 1.0 - 1.0 / 1024.0;
    for (initial, mu) in [
        (tangential(speed), 1.0),
        (
            orbit(
                Vector3::new(1.0, 2.0, 2.0),
                Vector3::new(2.0 * speed, speed, -2.0 * speed),
            ),
            27.0,
        ),
    ] {
        for (length, rotate) in [(1.0, false), (2.0_f64.powi(20), true)] {
            for sign in [1.0, -1.0] {
                assert_eq!(
                    propagate(
                        transformed(initial, length, sign, rotate),
                        mu * length,
                        f64::from_bits(0x4159_0f2f_f117_af47) * length * sign,
                    ),
                    Err(Error::OutOfRange)
                );
            }
        }
    }
}

#[test]
fn elliptic_cap_preserves_a_representable_time_on_its_supported_side() {
    // Decimal periapsis/apoapsis reference at 2^20 - 4.80898914446e-11
    // turns. The positive radial sign is determined before rounding.
    let speed = 1.0 - 2.0 / 1024.0;
    let time = 0x4158_fc80_999a_8ee7;
    signed_ellipse_case(
        tangential(speed),
        1.0,
        time,
        orbit(
            Vector3::new(1.0, -2.998_108_478_665_781e-10, 0.0),
            Vector3::new(3.003_975_618_545_753_3e-10, speed, 0.0),
        ),
        1.0,
        false,
    );
    signed_ellipse_case(
        orbit(
            Vector3::new(1.0, 2.0, 2.0),
            Vector3::new(2.0 * speed, speed, -2.0 * speed),
        ),
        27.0,
        time,
        orbit(
            Vector3::new(
                0.999_999_999_400_378_3,
                1.999_999_999_700_189_2,
                2.000_000_000_599_621_7,
            ),
            Vector3::new(
                1.996_093_750_300_397_5,
                0.998_046_875_600_795_1,
                -1.996_093_749_399_204_8,
            ),
        ),
        1.0,
        false,
    );
}

#[test]
fn elliptic_cap_preserves_the_time_preceding_a_refusal() {
    signed_ellipse_case(
        tangential(1.0 - 1.0 / 1024.0),
        1.0,
        0x4159_0f2f_f117_af46,
        orbit(
            Vector3::new(1.0, -8.896_124_966_294_19e-10, 0.0),
            Vector3::new(8.904_821_080_630_743e-10, 0.999_023_437_5, 0.0),
        ),
        1.0,
        false,
    );
}

#[test]
fn moderate_eccentricity_ellipse_preserves_the_signed_side_of_later_apoapsis() {
    signed_ellipse_case(
        orbit(
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(-2.0_f64.powi(-9), 1.2, 0.0),
        ),
        1.0,
        0x411b_7412_e368_519a,
        orbit(
            Vector3::new(-2.571_420_754_648_132, -0.013_697_198_623_671_308, 0.0),
            Vector3::new(0.002_485_732_481_928_461_6, -0.466_654_844_509_361_8, 0.0),
        ),
        -1.0,
        true,
    );
}

#[test]
fn moderate_eccentricity_ellipse_preserves_resolved_neighbors_of_apoapsis() {
    for (speed, time, side, [x, y, vx, vy]) in [
        (
            1.2,
            0x411b_7412_e262_2cbd,
            1.0,
            [
                -2.571_423_164_766_039,
                -0.013_230_543_385_957_798,
                0.002_334_503_359_065_700_3,
                -0.466_655_636_339_498_64,
            ],
        ),
        (
            1.2,
            0x411b_7412_e368_119a,
            1.0,
            [
                -2.571_420_757_018_642_3,
                -0.013_696_753_586_931_107,
                0.002_485_588_258_666_645,
                -0.466_654_845_277_584_05,
            ],
        ),
        (
            1.2,
            0x411b_7412_e368_919a,
            -1.0,
            [
                -2.571_420_752_277_483_7,
                -0.013_697_643_660_410_777,
                0.002_485_876_705_190_145_6,
                -0.466_654_843_741_114_6,
            ],
        ),
        (
            1.2,
            0x411b_7412_e46e_7677,
            -1.0,
            [
                -2.571_418_193_301_177,
                -0.014_163_853_055_832_36,
                0.002_636_961_458_601_627_3,
                -0.466_654_025_234_564_84,
            ],
        ),
        (
            1.19,
            0x4119_c902_d31c_14b5,
            1.0,
            [
                -2.425_233_237_873_895,
                -0.013_535_680_249_913_938,
                0.002_736_875_074_531_564_2,
                -0.490_659_181_125_729_6,
            ],
        ),
        (
            1.19,
            0x4119_c902_d327_d4e7,
            -1.0,
            [
                -2.425_233_115_021_016,
                -0.013_557_674_342_746_281,
                0.002_744_495_843_869_965_7,
                -0.490_659_138_558_233_84,
            ],
        ),
        (
            1.21,
            0x411d_5375_4514_db39,
            1.0,
            [
                -2.732_034_871_744_16,
                -0.013_900_726_764_588_9,
                0.002_251_819_583_498_617_4,
                -0.442_881_864_571_073_26,
            ],
        ),
        (
            1.21,
            0x411d_5375_4522_3881,
            -1.0,
            [
                -2.732_034_756_769_903_3,
                -0.013_923_305_352_117_112,
                0.002_258_649_565_192_212,
                -0.442_881_829_791_569_54,
            ],
        ),
    ] {
        signed_ellipse_case(
            orbit(
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(-2.0_f64.powi(-9), speed, 0.0),
            ),
            1.0,
            time,
            orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
            side,
            false,
        );
    }
}

#[test]
fn nearly_tangent_ellipse_keeps_the_signed_apoapsis_shift_from_its_radial_start() {
    let speed = f64::from_bits(0x3ff0_000a_7c5a_c472);
    for (vx, time, [y, ux, uy]) in [
        (
            -2.0_f64.powi(-46),
            0x40a8_8517_26b8_98f7,
            [
                -7.104_274_605_103_975e-10,
                7.103_777_290_641_132e-10,
                -0.999_970_000_199_997_8,
            ],
        ),
        (
            -2.0_f64.powi(-56),
            0xc009_222c_be5e_5a9f,
            [
                -6.938_605_585_085_563e-13,
                6.938_119_884_560_563e-13,
                -0.999_970_000_199_997_8,
            ],
        ),
    ] {
        signed_ellipse_case(
            orbit(Vector3::new(1.0, 0.0, 0.0), Vector3::new(vx, speed, 0.0)),
            1.0,
            time,
            orbit(
                Vector3::new(-1.000_040_001_000_024_3, y, 0.0),
                Vector3::new(ux, uy, 0.0),
            ),
            1.0,
            false,
        );
    }
}

#[test]
fn nearly_tangent_ellipse_preserves_resolved_neighbors_of_the_shifted_apoapsis() {
    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(
            -2.0_f64.powi(-46),
            f64::from_bits(0x3ff0_000a_7c5a_c472),
            0.0,
        ),
    );
    for (time, side, [x, y, vx, vy]) in [
        (
            0x40a8_8517_2697_0b08,
            1.0,
            [
                -1.000_040_000_999_525,
                9.992_594_565_312_125e-7,
                -9.992_095_088_684_066e-7,
                -0.999_970_000_199_498_6,
            ],
        ),
        (
            0x40a8_8517_26da_26e6,
            -1.0,
            [
                -1.000_040_000_999_523_6,
                -1.000_680_311_452_232_4e-6,
                1.000_630_264_326_534_3e-6,
                -0.999_970_000_199_497_2,
            ],
        ),
    ] {
        signed_ellipse_case(
            initial,
            1.0,
            time,
            orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
            side,
            false,
        );
    }
}

fn last_elliptic_subdivision_start() -> InertialState {
    orbit(
        Vector3::new(-2.998_065_453_588_82, 0.076_163_195_712_227_57, 0.0),
        Vector3::new(-0.020_735_681_987_055_197, -0.407_984_947_133_824, 0.0),
    )
}

#[test]
fn short_elliptic_arc_resolves_the_last_step_just_after_apoapsis() {
    // Decimal perifocal reference at the represented epoch. The inbound
    // direction is established independently before rounding the state.
    signed_ellipse_case(
        last_elliptic_subdivision_start(),
        1.0,
        0x3fc7_e28b_574e_683c,
        orbit(
            Vector3::new(-2.999_999_999_999_974_7, -2.475_554_049_155_476e-13, 0.0),
            Vector3::new(6.192_197_895_727_702e-14, -0.408_248_290_463_865_2, 0.0),
        ),
        -1.0,
        false,
    );
}

#[test]
fn short_elliptic_arc_preserves_the_resolved_sides_of_apoapsis() {
    for (time, side, y, vx) in [
        (
            0x3fc7_e283_574e_683c,
            1.0,
            3.893_356_617_767_397_5e-7,
            -1.059_637_510_120_509e-7,
        ),
        (
            0x3fc7_e293_574e_683c,
            -1.0,
            -3.893_361_568_875_495_5e-7,
            1.059_638_748_560_088_1e-7,
        ),
    ] {
        signed_ellipse_case(
            last_elliptic_subdivision_start(),
            1.0,
            time,
            orbit(
                Vector3::new(-2.999_999_999_999_924, y, 0.0),
                Vector3::new(vx, -0.408_248_290_463_858_3, 0.0),
            ),
            side,
            false,
        );
    }
}

fn short_apsis_reference(
    radial_power: i32,
    transverse: f64,
    time: u64,
    [x, y, vx, vy]: [f64; 4],
    physical_sign: f64,
    allow_unresolved: bool,
) {
    use astra_math::Error;

    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(2.0_f64.powi(-radial_power), transverse, 0.0),
    );
    let expected = orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0));
    for (length, mirror, rotate) in [(1.0, 1.0, false), (1.0, -1.0, false), (1024.0, -1.0, true)] {
        let initial = transformed(initial, length, mirror, rotate);
        let expected = transformed(expected, length, mirror, rotate);
        match propagate(initial, length, f64::from_bits(time) * length * mirror) {
            Ok(actual) => {
                assert_plane_reference(initial, actual, expected);
                let actual_radial = signed_dot_of_returned_bits(actual);
                assert!(
                    actual_radial * physical_sign * mirror > 0.0,
                    "short apsis {time:x}: signed dot {actual_radial:e}, expected sign {}",
                    physical_sign * mirror
                );
            }
            Err(Error::OutOfRange) if allow_unresolved => (),
            Err(error) => panic!("short apsis {time:x}: {error:?}"),
        }
    }
}

#[test]
fn short_outer_ellipse_checks_radial_sign_when_radius_growth_rounds_away() {
    // At these instants radius rounds to its initial value, but the
    // independent high-precision reference resolves the radial sign.
    for (power, transverse, time, side, [y, vx, vy]) in [
        (
            26,
            0.0625,
            0x3e50_1010_1010_1011,
            -1.0,
            [
                9.349_748_200_061_276e-10,
                -5.843_592_625_038_384e-11,
                0.062_499_999_999_999_99,
            ],
        ),
        (
            26,
            0.000_244_140_625,
            0x3e50_0000_1000_0011,
            -1.0,
            [
                3.637_979_023_932_161e-12,
                -8.881_784_737_425_917e-16,
                0.000_244_140_624_999_999_97,
            ],
        ),
        (
            27,
            0.0625,
            0x3e40_1010_1010_1010,
            1.0,
            [4.674_874_100_030_637e-10, -2.921_796_312_519_11e-11, 0.0625],
        ),
        (
            27,
            0.000_244_140_625,
            0x3e40_0000_1000_0010,
            1.0,
            [
                1.818_989_511_966_08e-12,
                -4.440_892_360_441_153e-16,
                0.000_244_140_625,
            ],
        ),
    ] {
        short_apsis_reference(power, transverse, time, [1.0, y, vx, vy], side, true);
    }
}

#[test]
fn short_outer_ellipse_preserves_both_four_ulp_apoapsis_neighbors() {
    for (power, transverse, time, side, [y, vx, vy]) in [
        (
            26,
            0.0625,
            0x3e50_1010_1010_100d,
            1.0,
            [
                9.349_748_200_061_268e-10,
                -5.843_592_625_037_061e-11,
                0.062_499_999_999_999_99,
            ],
        ),
        (
            26,
            0.0625,
            0x3e50_1010_1010_1015,
            -1.0,
            [
                9.349_748_200_061_285e-10,
                -5.843_592_625_039_708e-11,
                0.062_499_999_999_999_99,
            ],
        ),
        (
            26,
            0.000_244_140_625,
            0x3e50_0000_1000_000d,
            1.0,
            [
                3.637_979_023_932_158e-12,
                -8.881_784_605_077_019e-16,
                0.000_244_140_624_999_999_97,
            ],
        ),
        (
            26,
            0.000_244_140_625,
            0x3e50_0000_1000_0015,
            -1.0,
            [
                3.637_979_023_932_164_4e-12,
                -8.881_784_869_774_815e-16,
                0.000_244_140_624_999_999_97,
            ],
        ),
        (
            27,
            0.0625,
            0x3e40_1010_1010_100c,
            1.0,
            [
                4.674_874_100_030_633e-10,
                -2.921_796_312_518_448_4e-11,
                0.0625,
            ],
        ),
        (
            27,
            0.0625,
            0x3e40_1010_1010_1014,
            -1.0,
            [
                4.674_874_100_030_641e-10,
                -2.921_796_312_519_772e-11,
                0.0625,
            ],
        ),
        (
            27,
            0.000_244_140_625,
            0x3e40_0000_1000_000c,
            1.0,
            [
                1.818_989_511_966_078_6e-12,
                -4.440_892_294_266_704e-16,
                0.000_244_140_625,
            ],
        ),
        (
            27,
            0.000_244_140_625,
            0x3e40_0000_1000_0014,
            -1.0,
            [
                1.818_989_511_966_082e-12,
                -4.440_892_426_615_602e-16,
                0.000_244_140_625,
            ],
        ),
    ] {
        short_apsis_reference(power, transverse, time, [1.0, y, vx, vy], side, false);
    }
}

#[test]
fn short_outer_ellipse_preserves_resolved_offsets_despite_very_small_growth() {
    for (transverse, time, side, reference) in [
        (
            0.000_244_140_625,
            0x3e70_0000_0d50_ce36,
            1.0,
            [
                1.000_000_000_000_001_8,
                1.455_191_595_020_948_7e-11,
                -2.956_667_331_724_891_4e-15,
                0.000_244_140_624_999_999_57,
            ],
        ),
        (
            0.000_244_140_625,
            0x3e70_0000_0ff9_20dd,
            1.0,
            [
                1.000_000_000_000_001_8,
                1.455_191_609_427_345_6e-11,
                -3.546_753_350_590_3e-15,
                0.000_244_140_624_999_999_57,
            ],
        ),
        (
            0.000_244_140_625,
            0x3e70_0000_1006_df4d,
            -1.0,
            [
                1.000_000_000_000_001_8,
                1.455_191_609_718_384e-11,
                -3.558_674_280_531_72e-15,
                0.000_244_140_624_999_999_57,
            ],
        ),
        (
            0.000_244_140_625,
            0x3e70_0000_12af_31f4,
            -1.0,
            [
                1.000_000_000_000_001_8,
                1.455_191_624_124_781e-11,
                -4.148_760_299_397_129e-15,
                0.000_244_140_624_999_999_57,
            ],
        ),
        (
            0.5,
            0x3e75_5555_554c_2bbc,
            1.0,
            [
                1.000_000_000_000_001_6,
                3.973_642_984_628_678e-8,
                -1.986_821_491_718_274e-8,
                0.499_999_999_999_998_45,
            ],
        ),
    ] {
        short_apsis_reference(24, transverse, time, reference, side, false);
    }
}

#[test]
fn short_tangential_outer_departure_remains_resolved_towards_the_center() {
    // Decimal perifocal endpoints immediately after an exactly
    // tangential departure from apoapsis, from moderate eccentricity
    // down to the near-circular limit. All four move inward.
    for (speed, time, [x, y, vx, vy]) in [
        (
            0.95,
            0x3fc9_9999_9999_999a,
            [
                0.980_047_247_666_732,
                0.188_733_648_804_795_54,
                -0.199_054_237_532_371_23,
                0.931_007_938_252_722_1,
            ],
        ),
        (
            0.99,
            0x3fb9_9999_9999_999a,
            [
                0.995_003_917_166_136_8,
                0.098_835_067_723_958_9,
                -0.099_843_328_369_597_6,
                0.985_053_386_191_998,
            ],
        ),
        (
            0.999_999,
            0x3f84_7ae1_47ae_147b,
            [
                0.999_950_000_416_662_8,
                0.009_999_823_334_333_316,
                -0.009_999_833_335_166_625,
                0.999_949_000_466_657_4,
            ],
        ),
        (
            0.999_999_999_9,
            0x3f50_624d_d2f1_a9fc,
            [
                0.999_999_500_000_041_7,
                0.000_999_999_833_233_341_6,
                -0.000_999_999_833_333_341_7,
                0.999_999_499_900_041_7,
            ],
        ),
    ] {
        signed_ellipse_case(
            tangential(speed),
            1.0,
            time,
            orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0)),
            -1.0,
            false,
        );
    }
}

fn short_outer_return_reference(time: u64, [x, y, vx, vy]: [f64; 4]) {
    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(f64::from_bits(0x3fb7_ced9_1687_2b02), 0.5, 0.0),
    );
    let expected = orbit(Vector3::new(x, y, 0.0), Vector3::new(vx, vy, 0.0));
    for length in [1.0, 65_536.0] {
        for mirror in [1.0, -1.0] {
            let initial = transformed(initial, length, mirror, false);
            let expected = transformed(expected, length, mirror, false);
            let actual = propagate(initial, length, f64::from_bits(time) * length * mirror)
                .unwrap_or_else(|error| panic!("short outer return {time:x}: {error:?}"));
            assert_plane_reference(initial, actual, expected);
            let radial = signed_dot_of_returned_bits(actual);
            assert!(
                radial * mirror < 0.0,
                "short outer return {time:x}: signed dot {radial:e}, expected sign {}",
                -mirror
            );
        }
    }
}

#[test]
fn short_outer_ellipse_can_return_to_its_initial_radius_after_apoapsis() {
    // At this exact represented instant the radius is just below the
    // initial radius and the pre-rounding radial direction is inward.
    short_outer_return_reference(
        0x3fcf_f2d7_8313_0561,
        [
            0.992_341_437_966_033_5,
            0.123_525_174_096_234_06,
            -0.154_050_348_422_224_95,
            0.484_682_877_777_822_04,
        ],
    );
}

#[test]
fn short_outer_ellipse_preserves_resolved_neighbors_of_the_radius_return() {
    for (time, reference) in [
        (
            0x3fcf_b14e_4bc7_3eb9,
            [
                0.992_647_554_142_909,
                0.122_555_561_982_233_8,
                -0.152_065_909_490_574_6,
                0.484_928_890_415_361_3,
            ],
        ),
        (
            0x3fcf_f2cf_1f97_3506,
            [
                0.992_341_592_015_885_7,
                0.123_524_689_413_294_52,
                -0.154_049_356_080_845_63,
                0.484_683_001_302_736_9,
            ],
        ),
        (
            0x3fcf_f2d7_6d99_767f,
            [
                0.992_341_439_506_536_9,
                0.123_525_169_249_405_28,
                -0.154_050_338_498_810_56,
                0.484_682_879_013_073_7,
            ],
        ),
        (
            0x3fcf_f2d7_988c_9443,
            [
                0.992_341_436_425_529_9,
                0.123_525_178_943_062_84,
                -0.154_050_358_345_639_38,
                0.484_682_876_542_570_25,
            ],
        ),
        (
            0x3fcf_f2df_e68e_d5bc,
            [
                0.992_341_283_915_188_8,
                0.123_525_658_779_050_08,
                -0.154_051_340_763_727_1,
                0.484_682_754_252_388,
            ],
        ),
        (
            0x3fcf_f61e_5f70_68e9,
            [
                0.992_326_027_969_463_6,
                0.123_573_641_766_299_44,
                -0.154_149_583_180_572_67,
                0.484_670_522_664_572_94,
            ],
        ),
        (
            0x3fd0_1a30_5d2f_6604,
            [
                0.992_031_352_421_718_4,
                0.124_494_292_108_952_98,
                -0.156_035_278_606_744_13,
                0.484_434_788_550_448,
            ],
        ),
        (
            0x3fd0_0000_0000_0000,
            [
                0.992_279_498_261_986_2,
                0.123_719_790_993_829_64,
                -0.154_448_838_064_413_34,
                0.484_633_233_758_966_3,
            ],
        ),
    ] {
        short_outer_return_reference(time, reference);
    }
}

#[test]
fn a_bound_outer_arc_uses_the_represented_energy_for_the_signed_limit() {
    // The exact represented inputs give α = 0.0039062499999999665…,
    // below 2⁻⁸. The left-associated binary64 squared speed puts α above it.
    let initial = orbit(
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.607_178_120_764_328_4, 0.061_395_660_079_110_35, 0.2),
    );
    let mu = 0.206_620_905_161_118_33;
    // Independent Decimal solution of E − e sin(E) at this exact time.
    // Apoapsis is at 28307.69105588639142037644… s and r·v is +5.29046e-15.
    let expected = orbit(
        Vector3::new(
            403.624_290_598_985_45,
            92.393_065_471_624_13,
            300.975_884_460_147_8,
        ),
        Vector3::new(
            -0.000_251_369_385_862_253,
            9.457_030_422_260_025e-5,
            0.000_308_068_368_678_643_65,
        ),
    );
    signed_ellipse_case(initial, mu, 0x40db_a4ec_3a42_77ed, expected, 1.0, true);
}
