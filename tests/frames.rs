use astra_math::Error;
use astra_math::frames::{Epoch, FrameId, State, Transform};
use astra_math::geometry::{AngularVelocity, Direction, Point3, Rotation, Vector3, Velocity};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

const LOCAL: FrameId = FrameId(1);
const PARENT: FrameId = FrameId(2);
const NOW: Epoch = Epoch(5);

fn matches_vector(actual: Vector3, expected: Vector3) -> bool {
    actual.is_finite()
        && expected.is_finite()
        && (actual.x - expected.x).abs() <= 1e-12
        && (actual.y - expected.y).abs() <= 1e-12
        && (actual.z - expected.z).abs() <= 1e-12
}

fn assert_vector(actual: Vector3, expected: Vector3) {
    assert!(
        matches_vector(actual, expected),
        "got {actual:?}, expected {expected:?}"
    );
}

#[test]
fn fixed_offset_inherits_angular_velocity() {
    let source = State {
        frame: LOCAL,
        epoch: NOW,
        position: Point3(Vector3::new(20.0, 0.0, 0.0)),
        velocity: Velocity(Vector3::ZERO),
    };
    let platform = Transform {
        from: LOCAL,
        to: PARENT,
        epoch: NOW,
        rotation: Rotation::IDENTITY,
        origin: Point3(Vector3::ZERO),
        origin_velocity: Velocity(Vector3::new(3.0, 0.0, 0.0)),
        angular_velocity: AngularVelocity(Vector3::new(0.0, 0.0, 0.1)),
    };

    let expected = Vector3::new(3.0, 2.0, 0.0);
    assert!(!matches_vector(Vector3::new(3.0, 0.0, 0.0), expected));
    assert!(!matches_vector(Vector3::new(3.0, -2.0, 0.0), expected));
    let parent = platform.apply(source).unwrap();
    assert_eq!((parent.frame, parent.epoch), (PARENT, NOW));
    assert_vector(parent.position.0, Vector3::new(20.0, 0.0, 0.0));
    assert_vector(parent.velocity.0, expected);

    let recovered = platform.inverse().unwrap().apply(parent).unwrap();
    assert_eq!((recovered.frame, recovered.epoch), (LOCAL, NOW));
    assert_vector(recovered.position.0, source.position.0);
    assert_vector(recovered.velocity.0, source.velocity.0);

    let no_spin = Transform {
        angular_velocity: AngularVelocity(Vector3::ZERO),
        ..platform
    };
    let center = State {
        position: Point3(Vector3::ZERO),
        ..source
    };
    let stationary_origin = Transform {
        origin_velocity: Velocity(Vector3::ZERO),
        ..platform
    };
    assert_vector(
        no_spin.apply(source).unwrap().velocity.0,
        Vector3::new(3.0, 0.0, 0.0),
    );
    assert_vector(
        platform.apply(center).unwrap().velocity.0,
        Vector3::new(3.0, 0.0, 0.0),
    );
    assert_vector(
        stationary_origin.apply(source).unwrap().velocity.0,
        Vector3::new(0.0, 2.0, 0.0),
    );
}

fn offset_state(frame: FrameId) -> State {
    State {
        frame,
        epoch: NOW,
        position: Point3(Vector3::new(2.0, 3.0, 4.0)),
        velocity: Velocity(Vector3::new(5.0, 7.0, 11.0)),
    }
}

fn moving_parent() -> Transform {
    Transform {
        from: LOCAL,
        to: PARENT,
        epoch: NOW,
        rotation: Rotation::from_axis_angle(Vector3::new(0.0, 0.0, 1.0), FRAC_PI_2).unwrap(),
        origin: Point3(Vector3::new(100.0, -30.0, 5.0)),
        origin_velocity: Velocity(Vector3::new(13.0, 17.0, 19.0)),
        angular_velocity: AngularVelocity(Vector3::new(2.0, 0.0, 0.0)),
    }
}

#[test]
fn separates_point_motion_from_free_vector_and_direction() {
    let source = offset_state(LOCAL);
    let transform = moving_parent();
    let state = transform.apply(source).unwrap();

    let offset = Vector3::new(-3.0, 2.0, 4.0);
    let velocity = Vector3::new(6.0, 14.0, 34.0);
    assert!(!matches_vector(Vector3::new(6.0, 4.0, -26.0), velocity));
    assert_vector(state.position.0, Vector3::new(97.0, -28.0, 9.0));
    assert_vector(state.velocity.0, velocity);
    assert_vector(
        transform
            .transform_vector(LOCAL, NOW, source.position.0)
            .unwrap(),
        offset,
    );

    let direction = Direction::new(source.position.0).unwrap();
    let length = 29.0_f64.sqrt();
    assert_vector(direction.vector(), source.position.0 * (1.0 / length));
    assert_vector(
        transform
            .transform_direction(LOCAL, NOW, direction)
            .unwrap()
            .vector(),
        offset * (1.0 / length),
    );
}

#[test]
fn normalizes_extreme_scales_and_rotates_large_vectors() {
    let expected_axis = Vector3::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0);
    for component in [f64::from_bits(1), f64::MAX] {
        let axis = Vector3::new(component, component, 0.0);
        assert_vector(Direction::new(axis).unwrap().vector(), expected_axis);
        let turn = Rotation::from_axis_angle(axis, FRAC_PI_2).unwrap();
        assert_vector(
            turn.rotate(Vector3::new(0.0, 0.0, 1.0)).unwrap(),
            Vector3::new(FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0),
        );
    }

    let flip = Rotation::from_axis_angle(Vector3::new(1.0, 0.0, 0.0), PI).unwrap();
    let rotated = flip
        .rotate(Vector3::new(0.0, f64::MAX * 0.75, 0.0))
        .unwrap();
    assert!(rotated.is_finite());
    assert_vector(rotated * (1.0 / f64::MAX), Vector3::new(0.0, -0.75, 0.0));
}

const CHILD: FrameId = FrameId(3);

fn child_to_local() -> Transform {
    Transform {
        from: CHILD,
        to: LOCAL,
        epoch: NOW,
        rotation: Rotation::from_axis_angle(Vector3::new(1.0, 0.0, 0.0), FRAC_PI_2).unwrap(),
        origin: Point3(Vector3::new(3.0, 5.0, 7.0)),
        origin_velocity: Velocity(Vector3::new(2.0, 3.0, 5.0)),
        angular_velocity: AngularVelocity(Vector3::new(0.0, 1.0, 0.0)),
    }
}

fn stationary(from: FrameId, to: FrameId) -> Transform {
    Transform {
        from,
        to,
        epoch: NOW,
        rotation: Rotation::IDENTITY,
        origin: Point3(Vector3::ZERO),
        origin_velocity: Velocity(Vector3::ZERO),
        angular_velocity: AngularVelocity(Vector3::ZERO),
    }
}

#[test]
fn composes_two_noncommuting_moving_frames() {
    let source = offset_state(CHILD);
    let first = child_to_local();
    let second = moving_parent();

    let intermediate = first.apply(source).unwrap();
    assert_vector(intermediate.position.0, Vector3::new(5.0, 1.0, 10.0));
    assert_vector(intermediate.velocity.0, Vector3::new(10.0, -8.0, 10.0));

    let expected_position = Vector3::new(99.0, -25.0, 15.0);
    let expected_velocity = Vector3::new(21.0, 7.0, 39.0);
    let sequential = second.apply(intermediate).unwrap();
    assert_vector(sequential.position.0, expected_position);
    assert_vector(sequential.velocity.0, expected_velocity);

    let composed = first.then(second).unwrap();
    assert_eq!(
        (composed.from, composed.to, composed.epoch),
        (CHILD, PARENT, NOW)
    );
    let direct = composed.apply(source).unwrap();
    assert_vector(direct.position.0, expected_position);
    assert_vector(direct.velocity.0, expected_velocity);
    assert_vector(composed.origin.0, Vector3::new(95.0, -27.0, 12.0));
    assert_vector(composed.origin_velocity.0, Vector3::new(10.0, 5.0, 30.0));
    assert_vector(composed.angular_velocity.0, Vector3::new(1.0, 0.0, 0.0));

    let inverse = composed.inverse().unwrap();
    let at_parent_origin = inverse
        .apply(State {
            frame: PARENT,
            epoch: NOW,
            position: Point3(Vector3::ZERO),
            velocity: Velocity(Vector3::ZERO),
        })
        .unwrap();
    assert_vector(
        at_parent_origin.position.0,
        Vector3::new(27.0, -12.0, -95.0),
    );
    assert_vector(
        at_parent_origin.velocity.0,
        Vector3::new(-17.0, -57.0, -10.0),
    );

    let recovered = inverse.apply(direct).unwrap();
    assert_eq!((recovered.frame, recovered.epoch), (CHILD, NOW));
    assert_vector(recovered.position.0, source.position.0);
    assert_vector(recovered.velocity.0, source.velocity.0);

    assert_eq!(second.then(first), Err(Error::FrameMismatch));
}

#[test]
fn inverse_accounts_for_motion_at_a_translated_origin() {
    let inverse = moving_parent().inverse().unwrap();
    assert_eq!(
        (inverse.from, inverse.to, inverse.epoch),
        (PARENT, LOCAL, NOW)
    );
    let origin = inverse
        .apply(State {
            frame: PARENT,
            epoch: NOW,
            position: Point3(Vector3::ZERO),
            velocity: Velocity(Vector3::ZERO),
        })
        .unwrap();
    assert_vector(origin.position.0, Vector3::new(30.0, 100.0, -5.0));
    assert_vector(origin.velocity.0, Vector3::new(-27.0, 13.0, -79.0));
    assert_vector(inverse.angular_velocity.0, Vector3::new(0.0, 2.0, 0.0));
}

#[test]
fn rejects_inconsistent_frame_and_epoch_tokens() {
    let transform = moving_parent();
    let wrong_frame = offset_state(CHILD);
    let wrong_epoch = State {
        epoch: Epoch(6),
        ..offset_state(LOCAL)
    };
    let wrong_frame_and_epoch = State {
        frame: CHILD,
        ..wrong_epoch
    };
    assert_eq!(transform.apply(wrong_frame), Err(Error::FrameMismatch));
    assert_eq!(transform.apply(wrong_epoch), Err(Error::EpochMismatch));
    assert_eq!(
        transform.apply(wrong_frame_and_epoch),
        Err(Error::FrameMismatch)
    );

    let vector = Vector3::new(1.0, 2.0, 3.0);
    let direction = Direction::new(vector).unwrap();
    assert_eq!(
        transform.transform_vector(CHILD, NOW, vector),
        Err(Error::FrameMismatch)
    );
    assert_eq!(
        transform.transform_direction(LOCAL, Epoch(6), direction),
        Err(Error::EpochMismatch)
    );

    let future = Transform {
        epoch: Epoch(6),
        ..transform
    };
    assert_eq!(child_to_local().then(future), Err(Error::EpochMismatch));
    assert_eq!(future.then(child_to_local()), Err(Error::FrameMismatch));
}

#[test]
fn every_tagged_operation_checks_both_tokens() {
    let transform = moving_parent();
    let source = offset_state(LOCAL);
    let vector = source.position.0;
    let direction = Direction::new(vector).unwrap();
    // `then` compares the destination and epoch of the transform before it.
    let before = stationary(CHILD, LOCAL);
    assert!(transform.apply(source).is_ok());
    assert!(transform.transform_vector(LOCAL, NOW, vector).is_ok());
    assert!(transform.transform_direction(LOCAL, NOW, direction).is_ok());
    assert!(before.then(transform).is_ok());

    // One wrong token at a time, then both. The frame is checked first, and the
    // destination frame is not a valid source.
    let later = Epoch(6);
    for (frame, epoch, error) in [
        (CHILD, NOW, Error::FrameMismatch),
        (PARENT, NOW, Error::FrameMismatch),
        (LOCAL, later, Error::EpochMismatch),
        (CHILD, later, Error::FrameMismatch),
    ] {
        let state = State {
            frame,
            epoch,
            ..source
        };
        assert_eq!(
            transform.apply(state),
            Err(error),
            "state in {frame:?} at {epoch:?}"
        );
        assert_eq!(
            transform.transform_vector(frame, epoch, vector),
            Err(error),
            "vector in {frame:?} at {epoch:?}"
        );
        assert_eq!(
            transform.transform_direction(frame, epoch, direction),
            Err(error),
            "direction in {frame:?} at {epoch:?}"
        );
        let before = Transform {
            to: frame,
            epoch,
            ..before
        };
        assert_eq!(
            before.then(transform),
            Err(error),
            "composition through {frame:?} at {epoch:?}"
        );
    }
}

#[test]
fn rejects_invalid_directions_rotations_and_states() {
    let axis = Vector3::new(1.0, 0.0, 0.0);
    let non_finite = Vector3::new(f64::NAN, 1.0, 0.0);
    assert_eq!(Direction::new(Vector3::ZERO), Err(Error::ZeroDirection));
    assert_eq!(Direction::new(non_finite), Err(Error::NonFinite));
    assert_eq!(
        Rotation::from_axis_angle(Vector3::ZERO, 0.0),
        Err(Error::ZeroDirection)
    );
    assert_eq!(
        Rotation::from_axis_angle(non_finite, 0.0),
        Err(Error::NonFinite)
    );
    assert_eq!(
        Rotation::from_axis_angle(axis, f64::INFINITY),
        Err(Error::NonFinite)
    );
    assert_eq!(Rotation::IDENTITY.rotate(non_finite), Err(Error::NonFinite));
    assert_vector(
        Rotation::from_axis_angle(axis, 0.0)
            .unwrap()
            .rotate(axis)
            .unwrap(),
        axis,
    );

    let transform = stationary(LOCAL, PARENT);
    let source = offset_state(LOCAL);
    for invalid in [
        State {
            position: Point3(non_finite),
            ..source
        },
        State {
            velocity: Velocity(non_finite),
            ..source
        },
    ] {
        assert_eq!(transform.apply(invalid), Err(Error::NonFinite));
    }
    for invalid in [
        Transform {
            origin: Point3(non_finite),
            ..transform
        },
        Transform {
            origin_velocity: Velocity(non_finite),
            ..transform
        },
        Transform {
            angular_velocity: AngularVelocity(non_finite),
            ..transform
        },
    ] {
        assert_eq!(invalid.apply(source), Err(Error::NonFinite));
        assert_eq!(
            invalid.transform_vector(LOCAL, NOW, axis),
            Err(Error::NonFinite)
        );
        assert_eq!(invalid.inverse(), Err(Error::NonFinite));
        assert_eq!(child_to_local().then(invalid), Err(Error::NonFinite));
        assert_eq!(
            invalid.then(stationary(PARENT, CHILD)),
            Err(Error::NonFinite)
        );
    }
}

#[test]
fn directions_reject_every_non_finite_transform_field() {
    // Only the rotation affects a direction, and its private components are
    // always finite. The other three fields still have to be valid.
    let direction = Direction::new(Vector3::new(2.0, 3.0, 4.0)).unwrap();
    let transform = moving_parent();
    assert!(transform.transform_direction(LOCAL, NOW, direction).is_ok());
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for field in [
            Vector3::new(value, 1.0, 2.0),
            Vector3::new(1.0, value, 2.0),
            Vector3::new(1.0, 2.0, value),
        ] {
            for (name, invalid) in [
                (
                    "origin",
                    Transform {
                        origin: Point3(field),
                        ..transform
                    },
                ),
                (
                    "origin velocity",
                    Transform {
                        origin_velocity: Velocity(field),
                        ..transform
                    },
                ),
                (
                    "angular velocity",
                    Transform {
                        angular_velocity: AngularVelocity(field),
                        ..transform
                    },
                ),
            ] {
                assert_eq!(
                    invalid.transform_direction(LOCAL, NOW, direction),
                    Err(Error::NonFinite),
                    "{name} {field:?}"
                );
            }
        }
    }
}

#[test]
fn rejects_overflow_in_rotation_and_frame_arithmetic() {
    let enormous = Vector3::new(f64::MAX, 0.0, 0.0);
    let diagonal_turn =
        Rotation::from_axis_angle(Vector3::new(0.0, 0.0, 1.0), FRAC_PI_2 * 0.5).unwrap();
    assert_eq!(
        diagonal_turn.rotate(Vector3::new(f64::MAX, -f64::MAX, 0.0)),
        Err(Error::OutOfRange)
    );
    let distant = Transform {
        origin: Point3(enormous),
        ..stationary(LOCAL, PARENT)
    };
    let source = State {
        position: Point3(enormous),
        ..offset_state(LOCAL)
    };
    assert_eq!(distant.apply(source), Err(Error::OutOfRange));

    let spinning = Transform {
        origin: Point3(Vector3::new(2.0, 0.0, 0.0)),
        angular_velocity: AngularVelocity(Vector3::new(0.0, 0.0, f64::MAX)),
        ..stationary(LOCAL, PARENT)
    };
    assert_eq!(spinning.apply(offset_state(LOCAL)), Err(Error::OutOfRange));
    assert_eq!(spinning.inverse(), Err(Error::OutOfRange));

    let before = Transform {
        origin: Point3(enormous),
        ..stationary(CHILD, LOCAL)
    };
    assert_eq!(before.then(distant), Err(Error::OutOfRange));
}

#[test]
fn retains_centimetre_offset_at_astronomical_origin() {
    let origin = 149_597_870_700.0;
    let local_offset = 0.01;
    let transform = Transform {
        origin: Point3(Vector3::new(origin, 0.0, 0.0)),
        ..stationary(LOCAL, PARENT)
    };
    let parent = transform
        .apply(State {
            frame: LOCAL,
            epoch: NOW,
            position: Point3(Vector3::new(local_offset, 0.0, 0.0)),
            velocity: Velocity(Vector3::ZERO),
        })
        .unwrap();
    let recovered = transform.inverse().unwrap().apply(parent).unwrap();
    assert!(parent.position.0.is_finite() && recovered.position.0.is_finite());

    let offset = recovered.position.0.x;
    assert_eq!(offset, 0.010009765625);
    assert!((offset - local_offset).abs() <= 2.0_f64.powi(-16));
    assert_eq!(parent.position.0.x as f32 - origin as f32, 0.0);
    assert_eq!(f64::from(offset as f32), offset);
}
