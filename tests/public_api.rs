use astra_math::frames::{Epoch, FrameId, State, Transform};
use astra_math::geometry::{AngularVelocity, Point3, Rotation, Vector3, Velocity};
use astra_math::{gravity, kepler};
use std::f64::consts::{FRAC_PI_2, PI};

fn check(actual: Vector3, expected: Vector3) {
    assert!(actual.is_finite());
    assert!(
        (actual - expected).norm() < 1e-12,
        "{actual:?} vs {expected:?}"
    );
}

#[test]
fn release_from_a_rotating_arm_into_a_circular_orbit() {
    // At release the support center coincides with the source at rest.
    // Its inertial parent axes and the instant are chosen by the caller.
    let arm = FrameId(8);
    let inertial = FrameId(3);
    let epoch = Epoch(42);
    let transform = Transform {
        from: arm,
        to: inertial,
        epoch,
        rotation: Rotation::from_axis_angle(Vector3::new(0.0, 0.0, 1.0), FRAC_PI_2).unwrap(),
        origin: Point3(Vector3::ZERO),
        origin_velocity: Velocity(Vector3::ZERO),
        angular_velocity: AngularVelocity(Vector3::new(0.0, 0.0, 0.5)),
    };
    let release = transform
        .apply(State {
            frame: arm,
            epoch,
            position: Point3(Vector3::new(2.0, 0.0, 0.0)),
            velocity: Velocity(Vector3::ZERO),
        })
        .unwrap();
    assert_eq!((release.frame, release.epoch), (inertial, epoch));
    check(release.position.0, Vector3::new(0.0, 2.0, 0.0));
    check(release.velocity.0, Vector3::new(-1.0, 0.0, 0.0));

    // At radius 2 m, speed 1 m/s needs 0.5 m/s². A quarter turn takes π s.
    let mu = 2.0;
    check(
        gravity::point_mass(mu, release.position.0).unwrap(),
        Vector3::new(0.0, -0.5, 0.0),
    );
    let initial = kepler::InertialState {
        position: release.position,
        velocity: release.velocity,
    };
    let coast = kepler::propagate(initial, mu, PI).unwrap();
    check(coast.position.0, Vector3::new(-2.0, 0.0, 0.0));
    check(coast.velocity.0, Vector3::new(0.0, -1.0, 0.0));
}
