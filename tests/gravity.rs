use astra_math::geometry::Vector3;
use astra_math::gravity::{point_mass, uniform_sphere};

fn assert_acceleration(actual: Vector3, expected: Vector3) {
    assert!(actual.is_finite(), "non-finite acceleration: {actual:?}");
    for (a, e) in [
        (actual.x, expected.x),
        (actual.y, expected.y),
        (actual.z, expected.z),
    ] {
        assert!((a - e).abs() <= 1e-12, "{actual:?} vs {expected:?} m/s²");
    }
}

#[test]
fn point_mass_is_inward_and_inverse_square() {
    let offset = Vector3::new(3.0, 4.0, 0.0);
    assert_acceleration(
        point_mass(125.0, offset).unwrap(),
        Vector3::new(-3.0, -4.0, 0.0),
    );
    assert_acceleration(
        point_mass(125.0, offset * 2.0).unwrap(),
        Vector3::new(-0.75, -1.0, 0.0),
    );
}

#[test]
fn uniform_sphere_joins_linear_interior_to_inverse_square_exterior() {
    assert_acceleration(
        uniform_sphere(125.0, 10.0, Vector3::new(3.0, 4.0, 0.0)).unwrap(),
        Vector3::new(-0.375, -0.5, 0.0),
    );
    let epsilon = 1e-9;
    for (fraction, relative_acceleration) in [
        (0.0, 0.0),
        (0.5, 0.5),
        (1.0 - epsilon, 1.0 - epsilon),
        (1.0, 1.0),
        (1.0 + epsilon, 1.0 / ((1.0 + epsilon) * (1.0 + epsilon))),
        (3.0, 1.0 / 9.0),
    ] {
        let offset = Vector3::new(-10.0 * fraction, 0.0, 0.0);
        assert_acceleration(
            uniform_sphere(125.0, 10.0, offset).unwrap(),
            Vector3::new(1.25 * relative_acceleration, 0.0, 0.0),
        );
    }
}

#[test]
fn gravity_checks_parameters_before_the_center() {
    use astra_math::Error;

    let invalid = Vector3::new(f64::NAN, 0.0, 0.0);
    for value in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        assert_eq!(point_mass(value, invalid), Err(Error::InvalidMu));
        assert_eq!(uniform_sphere(value, value, invalid), Err(Error::InvalidMu));
        assert_eq!(
            uniform_sphere(1.0, value, invalid),
            Err(Error::InvalidRadius)
        );
    }
    for value in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        let invalid = Vector3::new(0.0, 0.0, value);
        assert_eq!(point_mass(1.0, invalid), Err(Error::NonFinite));
        assert_eq!(uniform_sphere(1.0, 1.0, invalid), Err(Error::NonFinite));
    }
    assert_eq!(point_mass(1.0, Vector3::ZERO), Err(Error::SingularOrigin));
    assert_eq!(uniform_sphere(1.0, 1.0, Vector3::ZERO), Ok(Vector3::ZERO));
}

#[test]
fn gravity_preserves_representable_components_at_extreme_scales() {
    let max = f64::MAX;
    let acceleration = point_mass(max, Vector3::new(0.5, 0.5, 0.5)).unwrap();
    assert!(acceleration.is_finite());
    let component = -4.0 / (3.0 * 3.0_f64.sqrt());
    for value in [acceleration.x, acceleration.y, acceleration.z] {
        assert!((value / max - component).abs() <= 1e-12);
    }

    let acceleration = point_mass(max, Vector3::new(max, max, max)).unwrap();
    let component = -1.0 / (3.0 * 3.0_f64.sqrt());
    assert_acceleration(
        acceleration * max,
        Vector3::new(component, component, component),
    );

    let acceleration = point_mass(1e308, Vector3::new(1e100, 1e-250, 0.0)).unwrap();
    assert_acceleration(
        Vector3::new(
            acceleration.x / 1e108,
            acceleration.y / 1e-242,
            acceleration.z,
        ),
        Vector3::new(-1.0, -1.0, 0.0),
    );
    let acceleration = uniform_sphere(1e300, 0.5, Vector3::new(1e-310, 0.0, 0.0)).unwrap();
    assert_acceleration(acceleration, Vector3::new(-8e-10, 0.0, 0.0));
}

#[test]
fn gravity_rejects_component_overflow_and_total_underflow() {
    use astra_math::Error;

    assert_eq!(
        point_mass(f64::MAX, Vector3::new(0.5, 0.0, 0.0)),
        Err(Error::OutOfRange)
    );
    assert_eq!(
        point_mass(1.0, Vector3::new(f64::MAX, 0.0, 0.0)),
        Err(Error::OutOfRange)
    );
    assert_eq!(
        uniform_sphere(f64::MAX, 0.5, Vector3::new(0.25, 0.0, 0.0)),
        Err(Error::OutOfRange)
    );
    assert_eq!(
        uniform_sphere(1.0, f64::MAX, Vector3::new(1.0, 0.0, 0.0)),
        Err(Error::OutOfRange)
    );
}
