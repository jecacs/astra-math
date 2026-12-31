use astra_math::Error;
use astra_math::frames::{Epoch, FrameId, State, Transform};
use astra_math::geometry::{AngularVelocity, Direction, Point3, Rotation, Vector3, Velocity};
use astra_math::{gravity, kepler};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::hint::black_box;
use std::time::Instant;

const INPUTS: usize = 32;
const ITERATIONS: usize = 128;
const WARMUP: usize = 4;
const SAMPLES: usize = 25;
const WORKLOADS: usize = 25;

fn batch<T, U>(inputs: &[T; INPUTS], operation: &impl Fn(&T) -> U) {
    for _ in 0..ITERATIONS {
        for input in inputs {
            black_box(operation(black_box(input)));
        }
    }
}

fn benchmark<T, U>(name: &str, inputs: &[T; INPUTS], operation: impl Fn(&T) -> U) {
    for _ in 0..WARMUP {
        batch(inputs, &operation);
    }
    let mut samples = [0.0; SAMPLES];
    for ns_per_op in &mut samples {
        let start = Instant::now();
        batch(inputs, &operation);
        *ns_per_op = start.elapsed().as_secs_f64() * 1e9 / (INPUTS * ITERATIONS) as f64;
    }
    samples.sort_by(f64::total_cmp);
    println!(
        "{name:20} median {:9.2} ns/op  q1 {:9.2}  q3 {:9.2}",
        samples[SAMPLES / 2],
        samples[SAMPLES / 4],
        samples[3 * SAMPLES / 4],
    );
}

// Counts the workloads whose references have passed and times them on request.
struct Bench {
    timed: bool,
    workloads: usize,
}

impl Bench {
    fn run<T, U>(&mut self, name: &str, inputs: &[T; INPUTS], operation: impl Fn(&T) -> U) {
        self.workloads += 1;
        if self.timed {
            benchmark(name, inputs, operation);
        }
    }
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn near(actual: Vector3, expected: Vector3, tolerance: f64) {
    for (actual, expected) in [actual.x, actual.y, actual.z]
        .into_iter()
        .zip([expected.x, expected.y, expected.z])
    {
        assert!(
            actual.is_finite() && (actual - expected).abs() <= tolerance,
            "expected {expected}, got {actual}, tolerance {tolerance}",
        );
    }
}

fn geometry(bench: &mut Bench) {
    let displacement = std::array::from_fn(|i| v(3.0, 4.0, i as f64 / 8.0));
    let rotations = std::array::from_fn(|i| {
        let angle = (i as f64 - 16.0) / 8.0;
        (v(0.0, 0.0, i as f64 + 1.0), angle)
    });
    let rotate = std::array::from_fn(|i| {
        let (axis, angle) = rotations[i];
        (
            Rotation::from_axis_angle(axis, angle).unwrap(),
            displacement[i],
        )
    });
    for i in 0..INPUTS {
        let vector = displacement[i];
        let length = 25.0_f64.sqrt().hypot(vector.z);
        let norm = vector.norm();
        assert!(norm.is_finite() && (norm - length).abs() <= 1e-12);
        near(
            Direction::new(vector).unwrap().vector(),
            v(vector.x / length, vector.y / length, vector.z / length),
            1e-12,
        );
        let (sin, cos) = rotations[i].1.sin_cos();
        near(
            rotate[i].0.rotate(vector).unwrap(),
            v(3.0 * cos - 4.0 * sin, 3.0 * sin + 4.0 * cos, vector.z),
            1e-12,
        );
    }

    bench.run("vector norm", &displacement, |input| input.norm());
    bench.run("normalize direction", &displacement, |input| {
        Direction::new(*input)
    });
    bench.run("build rotation", &rotations, |&(axis, angle)| {
        Rotation::from_axis_angle(axis, angle)
    });
    bench.run("rotate vector", &rotate, |&(rotation, input)| {
        rotation.rotate(input)
    });
}

fn frame_cases(bench: &mut Bench) {
    let frames = std::array::from_fn(|i| {
        let frame = Transform {
            from: FrameId(1),
            to: FrameId(2),
            epoch: Epoch(i as u64),
            rotation: Rotation::from_axis_angle(v(0.0, 0.0, 1.0), FRAC_PI_2).unwrap(),
            origin: Point3(v(100.0 + i as f64, -30.0, 5.0)),
            origin_velocity: Velocity(v(13.0, 17.0, 19.0)),
            angular_velocity: AngularVelocity(v(2.0, 0.0, 0.0)),
        };
        let local = State {
            frame: frame.from,
            epoch: frame.epoch,
            position: Point3(v(2.0, 3.0, 4.0 + i as f64)),
            velocity: Velocity(v(5.0, 7.0, 11.0)),
        };
        let child = Transform {
            from: FrameId(3),
            to: frame.from,
            epoch: frame.epoch,
            rotation: Rotation::from_axis_angle(v(1.0, 0.0, 0.0), FRAC_PI_2).unwrap(),
            origin: Point3(v(3.0, 5.0, 7.0)),
            origin_velocity: Velocity(v(2.0, 3.0, 5.0)),
            angular_velocity: AngularVelocity(v(0.0, 1.0, 0.0)),
        };
        (frame, local, child)
    });
    for (i, &(frame, local, child)) in frames.iter().enumerate() {
        let offset = i as f64;
        let out = frame.apply(local).unwrap();
        near(out.position.0, v(97.0 + offset, -28.0, 9.0 + offset), 1e-12);
        near(out.velocity.0, v(6.0, 14.0 - 2.0 * offset, 34.0), 1e-12);

        let inverse = frame.inverse().unwrap();
        near(inverse.origin.0, v(30.0, 100.0 + offset, -5.0), 1e-12);
        near(inverse.origin_velocity.0, v(-27.0, 13.0, -79.0), 1e-12);
        near(inverse.angular_velocity.0, v(0.0, 2.0, 0.0), 1e-12);

        let composed = child.then(frame).unwrap();
        near(composed.origin.0, v(95.0 + offset, -27.0, 12.0), 1e-12);
        near(composed.origin_velocity.0, v(10.0, 5.0, 30.0), 1e-12);
        near(composed.angular_velocity.0, v(1.0, 0.0, 0.0), 1e-12);
        let child_state = State {
            frame: child.from,
            ..local
        };
        let out = composed.apply(child_state).unwrap();
        near(out.position.0, v(99.0 + 2.0 * offset, -25.0, 15.0), 1e-12);
        near(out.velocity.0, v(21.0, 7.0, 39.0), 1e-12);
    }
    bench.run("frame apply", &frames, |&(frame, local, _)| {
        frame.apply(local)
    });
    bench.run("frame inverse", &frames, |&(frame, _, _)| frame.inverse());
    bench.run("frame composition", &frames, |&(frame, _, child)| {
        child.then(frame)
    });
}

fn field_cases(bench: &mut Bench) {
    let inputs = std::array::from_fn(|i| {
        let scale = 0.5 + i as f64 / 16.0;
        (125.0, 5.0, v(3.0 * scale, 4.0 * scale, 0.0), scale)
    });
    for &(mu, radius, displacement, scale) in &inputs {
        let point_factor = -1.0 / (scale * scale);
        let sphere_factor = if scale <= 1.0 { -scale } else { point_factor };
        near(
            gravity::point_mass(mu, displacement).unwrap(),
            v(3.0 * point_factor, 4.0 * point_factor, 0.0),
            1e-12,
        );
        near(
            gravity::uniform_sphere(mu, radius, displacement).unwrap(),
            v(3.0 * sphere_factor, 4.0 * sphere_factor, 0.0),
            1e-12,
        );
    }
    bench.run("point mass", &inputs, |&(mu, _, displacement, _)| {
        gravity::point_mass(mu, displacement)
    });
    bench.run(
        "uniform sphere",
        &inputs,
        |&(mu, radius, displacement, _)| gravity::uniform_sphere(mu, radius, displacement),
    );
}

fn inertial(position: Vector3, velocity: Vector3) -> kepler::InertialState {
    kepler::InertialState {
        position: Point3(position),
        velocity: Velocity(velocity),
    }
}

fn conic(
    bench: &mut Bench,
    name: &str,
    mu: f64,
    speed: f64,
    seconds: f64,
    position: Vector3,
    velocity: Vector3,
) {
    // Scale length, time and mu together so velocity is unchanged.
    // At periapsis, reversing elapsed time reflects y and reverses the x velocity.
    let inputs = std::array::from_fn(|i| {
        let scale = 1.0 + i as f64 / 16.0;
        let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
        let duration = 1.0 + (i / 2) as f64 / 64.0;
        (
            inertial(v(scale, 0.0, 0.0), v(0.0, speed, 0.0)),
            mu * scale,
            sign * seconds * scale * duration,
        )
    });
    let propagate = |&(state, mu, seconds): &(kepler::InertialState, f64, f64)| {
        kepler::propagate(state, mu, seconds)
    };
    for (i, input) in inputs.iter().enumerate() {
        let scale = 1.0 + i as f64 / 16.0;
        let sign = input.2.signum();
        let out = propagate(input).unwrap();
        let (p, u) = (out.position.0, out.velocity.0);
        assert!(p.is_finite() && u.is_finite());
        if i < 2 {
            near(
                p,
                v(
                    position.x * scale,
                    position.y * scale * sign,
                    position.z * scale,
                ),
                1e-8,
            );
            near(u, v(velocity.x * sign, velocity.y, velocity.z), 1e-8);
        }
        let energy = (u.x * u.x + u.y * u.y) / 2.0 - input.1 / p.x.hypot(p.y);
        let momentum = p.x * u.y - p.y * u.x;
        assert!((energy - (speed * speed / 2.0 - mu)).abs() <= 1e-10);
        assert!((momentum - scale * speed).abs() <= 1e-10 * scale * speed);
    }
    bench.run(name, &inputs, propagate);
}

struct HyperbolicReference {
    mu: f64,
    radius: f64,
    velocity: Vector3,
    seconds: f64,
    final_position: Vector3,
    final_velocity: Vector3,
}

fn length(vector: Vector3) -> f64 {
    vector.x.hypot(vector.y).hypot(vector.z)
}

fn signed_hyperbola(
    bench: &mut Bench,
    name: &str,
    reference: HyperbolicReference,
    limits: (f64, f64),
) {
    // Power-of-two similarity scaling and time reversal preserve a common
    // direct reference for checking all varied inputs outside the timer.
    let inputs = std::array::from_fn(|i| {
        let scale = f64::from(1u32 << (i / 2));
        let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
        (
            inertial(
                v(reference.radius * scale, 0.0, 0.0),
                reference.velocity * sign,
            ),
            reference.mu * scale,
            reference.seconds * scale * sign,
        )
    });
    let propagate = |&(state, mu, seconds): &(kepler::InertialState, f64, f64)| {
        kepler::propagate(state, mu, seconds)
    };
    for input in &inputs {
        let (initial, mu, seconds) = *input;
        let (p0, u0) = (initial.position.0, initial.velocity.0);
        let scale = p0.x / reference.radius;
        let out = propagate(input).unwrap();
        let (p, u) = (out.position.0, out.velocity.0);
        assert!(p.is_finite() && u.is_finite(), "{name}: {out:?}");
        let dp = length(p - reference.final_position * scale);
        let du = length(u - reference.final_velocity * seconds.signum());
        assert!(dp <= limits.0 * scale, "{name}: position error {dp}");
        assert!(du <= limits.1, "{name}: velocity error {du}");

        let h0 = p0.cross(u0);
        let h = p.cross(u);
        assert!(h.dot(h0) > 0.0, "{name}: angular momentum reversed");
        assert!(
            length(h - h0) <= 1e-6 * length(h0),
            "{name}: angular momentum changed"
        );
        let potential = mu / p0.x;
        let speed_squared = u0.dot(u0);
        let initial_energy = speed_squared / 2.0 - potential;
        let final_energy = u.dot(u) / 2.0 - mu / length(p);
        assert!(
            (final_energy - initial_energy).abs() <= 1e-10 * potential.max(speed_squared),
            "{name}: specific energy changed"
        );
    }
    bench.run(name, &inputs, propagate);
}

fn hyperbolic_stress_cases(bench: &mut Bench) {
    let incoming = HyperbolicReference {
        mu: 4.902_800_118e12,
        radius: 384_400_000.0,
        velocity: v(-11_000.0, 70.0, 0.0),
        seconds: 3.0 * 384_400_000.0 / 11_000.0,
        final_position: v(-768_912_703.268_019_1, -18_137_105.275_046_635, 0.0),
        final_velocity: v(-10_995.703_320_883_238, -294.361_411_564_746_5, 0.0),
    };
    signed_hyperbola(bench, "incoming flyby", incoming, (0.1, 1e-6));

    let delta = 1.0 / 65_536.0;
    let unbound = HyperbolicReference {
        mu: 1.0,
        radius: 1.0,
        velocity: v(0.0, 1.0 + delta, 1.0 - delta),
        seconds: 1e18,
        final_position: v(
            -21_598_319_154_602.87,
            466_127_606.856_246,
            466_113_381.987_641_8,
        ),
        final_velocity: v(
            -2.158_133_190_218_695_3e-5,
            4.657_146_931_239_021e-10,
            4.657_004_808_562_327e-10,
        ),
    };
    let limits = (
        1e-8 * length(unbound.final_position),
        1e-8 * length(unbound.final_velocity),
    );
    signed_hyperbola(bench, "long unbound", unbound, limits);
}

type OrbitInput = (kepler::InertialState, f64, f64);

fn propagate_sample(&(state, mu, seconds): &OrbitInput) -> Result<kepler::InertialState, Error> {
    kepler::propagate(state, mu, seconds)
}

fn scaled_arc(i: usize, initial: kepler::InertialState, seconds: f64) -> OrbitInput {
    // Scale length, time and mu together. Reverse velocity and time together.
    let scale = f64::from(1u32 << (i / 2));
    let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
    let state = inertial(initial.position.0 * scale, initial.velocity.0 * sign);
    (state, scale, seconds * scale * sign)
}

fn compensated_cross(a: Vector3, b: Vector3) -> Vector3 {
    fn determinant(a: f64, b: f64, c: f64, d: f64) -> f64 {
        let rounded = c * d;
        a.mul_add(b, -rounded) + (-c).mul_add(d, rounded)
    }
    v(
        determinant(a.y, b.z, a.z, b.y),
        determinant(a.z, b.x, a.x, b.z),
        determinant(a.x, b.y, a.y, b.x),
    )
}

fn benchmark_scaled_arc(
    bench: &mut Bench,
    name: &str,
    initial: kepler::InertialState,
    seconds: f64,
    expected: Result<kepler::InertialState, Error>,
) {
    let inputs = std::array::from_fn(|i| scaled_arc(i, initial, seconds));
    for (i, input) in inputs.iter().enumerate() {
        let actual = propagate_sample(input);
        match expected {
            Err(error) => assert_eq!(actual, Err(error), "{name}: input {i}"),
            Ok(reference) => {
                let (state, scale, elapsed) = *input;
                let sign = (elapsed / seconds).signum();
                let out = actual.unwrap_or_else(|error| panic!("{name}: input {i}: {error:?}"));
                let (p0, u0) = (state.position.0, state.velocity.0);
                let (p, u) = (out.position.0, out.velocity.0);
                let (expected_p, expected_u) =
                    (reference.position.0 * scale, reference.velocity.0 * sign);
                for (value, target, quantity) in
                    [(p, expected_p, "position"), (u, expected_u, "velocity")]
                {
                    let error = length(value - target) / length(target);
                    assert!(
                        error <= 1e-8,
                        "{name}: input {i}: relative {quantity} error {error}"
                    );
                }
                assert!(
                    p.dot(u).signum() == expected_p.dot(expected_u).signum(),
                    "{name}: radial direction"
                );
                let h0 = compensated_cross(p0, u0);
                let h = compensated_cross(p, u);
                let scale0 = length(p0) * length(u0);
                let scale1 = length(p) * length(u);
                assert!(
                    length(h) > 32.0 * f64::EPSILON * scale1,
                    "{name}: lost output plane"
                );
                assert!(h.dot(h0) > 0.0, "{name}: angular momentum reversed");
                assert!(
                    length(h - h0) <= 16.0 * f64::EPSILON * (scale0 + scale1),
                    "{name}: angular momentum changed"
                );
            }
        }
    }
    bench.run(name, &inputs, propagate_sample);
}

fn near_apoapsis_cases(bench: &mut Bench) {
    let initial = inertial(
        v(1.0, 2.0_f64.powi(-26) * (1.0 - 2.0_f64.powi(-20)), 0.0),
        v(1.0, 1.0 - f64::EPSILON / 2.0, 0.0),
    );
    // Classical elliptic-anomaly reference at about 0.875 half-periods.
    benchmark_scaled_arc(
        bench,
        "near apoapsis",
        initial,
        f64::from_bits(0x46af_19a6_e42b_933d),
        Ok(inertial(
            v(69_697_792_993_587.82, 4.676_705_922_373_141_4e21, 0.0),
            v(3.009_194_341_464_853_4e-20, 2.033_510_156_930_541e-12, 0.0),
        )),
    );
    // The true elapsed fraction exceeds 0.5 and the phase proxy exceeds its limit.
    benchmark_scaled_arc(
        bench,
        "apoapsis phase guard",
        initial,
        f64::from_bits(0x46b1_c583_f01b_1f1c),
        Err(Error::OutOfRange),
    );
}

fn exact_plane_cases(bench: &mut Bench) {
    let delta = 2.0_f64.powi(-47);
    let inputs = std::array::from_fn(|i| {
        let z = if (i / 2).is_multiple_of(2) {
            0.0
        } else {
            2.0 * delta * delta
        };
        scaled_arc(i, inertial(v(1.0, -0.0, 0.0), v(1.0, delta, z)), 0.0)
    });
    for (i, input) in inputs.iter().enumerate() {
        let out = propagate_sample(input);
        if (i / 2).is_multiple_of(2) {
            // delta^2 + z^2 < delta^2 * (1 + delta^2 + z^2) at z = 0.
            assert_eq!(out, Err(Error::DegenerateOrbit), "plane tie: input {i}");
        } else {
            // At z = 2 * delta^2 the exact comparison is strictly greater.
            let actual = out.unwrap_or_else(|error| panic!("plane tie: input {i}: {error:?}"));
            let expected = input.0;
            for (a, b) in [
                (actual.position.0, expected.position.0),
                (actual.velocity.0, expected.velocity.0),
            ] {
                assert_eq!(
                    [a.x.to_bits(), a.y.to_bits(), a.z.to_bits()],
                    [b.x.to_bits(), b.y.to_bits(), b.z.to_bits()]
                );
            }
        }
    }
    bench.run("exact plane tie", &inputs, propagate_sample);
}

fn oblique_plane_cases(bench: &mut Bench) {
    // Direct hyperbolic-anomaly references with narrowly resolved input or output planes.
    benchmark_scaled_arc(
        bench,
        "oblique input plane",
        inertial(
            v(6.0, 5.0, -6.0),
            v(
                -11.999_999_999_999_902,
                -10.000_000_000_000_103,
                12.000_000_000_000_01,
            ),
        ),
        0.05,
        Ok(inertial(
            v(
                5.399_991_583_327_111,
                4.499_992_986_105_917,
                -5.399_991_583_327_106,
            ),
            v(
                -12.000_348_916_573_603,
                -10.000_290_763_811_52,
                12.000_348_916_573_712,
            ),
        )),
    );
    let initial = inertial(v(6.0, -2.0, -3.0), v(-7.0, 10.0, -5.0));
    benchmark_scaled_arc(
        bench,
        "oblique output plane",
        initial,
        -32_711_475_171_083.02,
        Ok(inertial(
            v(
                228_654_412_513_513.5,
                -326_869_553_522_334.1,
                163_568_928_893_445.62,
            ),
            v(
                -6.990_036_717_012_327,
                9.992_504_214_890_468,
                -5.000_353_179_976_539,
            ),
        )),
    );
    // Doubling the duration moves the exact separation below 32 epsilon.
    benchmark_scaled_arc(
        bench,
        "output plane guard",
        initial,
        -65_422_950_342_166.04,
        Err(Error::OutOfRange),
    );
}

fn orbit_cases(bench: &mut Bench) {
    let ellipse_half_period = TAU * 2.0_f64.sqrt();
    let hyperbolic_speed = 3.0_f64.sqrt();
    let escape_step = 1.0 / 1_048_576.0;

    conic(
        bench,
        "circular",
        1.0,
        1.0,
        FRAC_PI_2,
        v(0.0, 1.0, 0.0),
        v(-1.0, 0.0, 0.0),
    );
    conic(
        bench,
        "elliptic",
        1.0,
        1.5_f64.sqrt(),
        ellipse_half_period,
        v(-3.0, 0.0, 0.0),
        v(0.0, -1.0 / 6.0_f64.sqrt(), 0.0),
    );
    conic(
        bench,
        "hyperbolic",
        1.0,
        hyperbolic_speed,
        2.0 * hyperbolic_speed - 2.0_f64.acosh(),
        v(0.0, 3.0, 0.0),
        v(-1.0 / hyperbolic_speed, 2.0 / hyperbolic_speed, 0.0),
    );
    conic(
        bench,
        "parabolic",
        2.0,
        2.0,
        4.0 / 3.0,
        v(0.0, 2.0, 0.0),
        v(-1.0, 1.0, 0.0),
    );
    conic(
        bench,
        "below escape",
        2.0,
        2.0 * (1.0 - escape_step),
        4.0 / 3.0,
        v(-0.000_000_762_940_076_779, 1.999_996_948_241_574, 0.0),
        v(-1.000_000_953_675_153, 0.999_996_757_505_157, 0.0),
    );
    conic(
        bench,
        "above escape",
        2.0,
        2.0 * (1.0 + escape_step),
        4.0 / 3.0,
        v(0.000_000_762_938_829_472, 2.000_003_051_757_199, 0.0),
        v(-0.999_999_046_326_520, 1.000_003_242_490_509, 0.0),
    );
    conic(
        bench,
        "long arc (10.5 T)",
        1.0,
        1.5_f64.sqrt(),
        21.0 * ellipse_half_period,
        v(-3.0, 0.0, 0.0),
        v(0.0, -1.0 / 6.0_f64.sqrt(), 0.0),
    );
}

const LUNAR_MU: f64 = 4.904_869_5e12;
const LUNAR_RADIUS: f64 = 1_737_400.0;

struct OrbitPrediction {
    frame: Transform,
    sample: State,
    seconds: f64,
}

fn predict(input: &OrbitPrediction) -> Result<(Vector3, kepler::InertialState), Error> {
    let state = input.frame.apply(input.sample)?;
    let acceleration = gravity::uniform_sphere(LUNAR_MU, LUNAR_RADIUS, state.position.0)?;
    // These samples lie outside the sphere, where the field is central and inverse-square.
    let predicted = kepler::propagate(
        kepler::InertialState {
            position: state.position,
            velocity: state.velocity,
        },
        LUNAR_MU,
        input.seconds,
    )?;
    Ok((acceleration, predicted))
}

fn mixed_workload(bench: &mut Bench) {
    // Convert observations in rotating axes to inertial state, sample gravity, then
    // predict the same vehicle's orbit. Each batch traverses different observations.
    let inputs = std::array::from_fn(|i| {
        let radius = 2_000_000.0 + i as f64 * 10_000.0;
        let speed = (LUNAR_MU / radius).sqrt();
        let angle = i as f64 / 8.0;
        let spin = 2.66e-6;
        let epoch = Epoch(i as u64);
        OrbitPrediction {
            frame: Transform {
                from: FrameId(1),
                to: FrameId(2),
                epoch,
                rotation: Rotation::from_axis_angle(v(0.0, 0.0, 1.0), angle).unwrap(),
                origin: Point3(Vector3::ZERO),
                origin_velocity: Velocity(Vector3::ZERO),
                angular_velocity: AngularVelocity(v(0.0, 0.0, spin)),
            },
            sample: State {
                frame: FrameId(1),
                epoch,
                position: Point3(v(radius, 0.0, 0.0)),
                velocity: Velocity(v(0.0, speed - spin * radius, 0.0)),
            },
            seconds: 10.0 + i as f64,
        }
    });
    for (i, input) in inputs.iter().enumerate() {
        let radius = input.sample.position.0.x;
        let speed = (LUNAR_MU / radius).sqrt();
        let angle = i as f64 / 8.0;
        let (sin, cos) = angle.sin_cos();
        let (new_sin, new_cos) = (angle + input.seconds * speed / radius).sin_cos();
        let gravity_scale = -LUNAR_MU / (radius * radius);
        let (acceleration, out) = predict(input).unwrap();
        near(
            acceleration,
            v(gravity_scale * cos, gravity_scale * sin, 0.0),
            1e-12,
        );
        near(
            out.position.0,
            v(radius * new_cos, radius * new_sin, 0.0),
            1e-3,
        );
        near(
            out.velocity.0,
            v(-speed * new_sin, speed * new_cos, 0.0),
            1e-6,
        );
    }
    bench.run("mixed prediction", &inputs, predict);
}

fn main() {
    // Cargo passes `--bench` only to time the workloads. As a test, which can
    // also receive filters and test options, this target checks every reference.
    let args: Vec<_> = std::env::args().skip(1).collect();
    let timed = args.iter().any(|arg| arg == "--bench");
    if timed {
        assert!(args.len() == 1, "expected --bench");
        println!(
            "{INPUTS} varied inputs per iteration, {ITERATIONS} iterations per batch, numerical preflight, {WARMUP} warm-up batches, {SAMPLES} measured batches"
        );
        println!("One operation is one public call or one complete mixed prediction");
    }
    let mut bench = Bench {
        timed,
        workloads: 0,
    };
    geometry(&mut bench);
    frame_cases(&mut bench);
    field_cases(&mut bench);
    orbit_cases(&mut bench);
    mixed_workload(&mut bench);
    hyperbolic_stress_cases(&mut bench);
    near_apoapsis_cases(&mut bench);
    oblique_plane_cases(&mut bench);
    exact_plane_cases(&mut bench);
    assert_eq!(bench.workloads, WORKLOADS, "benchmark workload missing");
    if !timed {
        println!("{WORKLOADS} workloads match their references, nothing timed");
    }
}
