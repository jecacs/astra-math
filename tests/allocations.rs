use astra_math::Error;
use astra_math::frames::{Epoch, FrameId, State, Transform};
use astra_math::geometry::{AngularVelocity, Direction, Point3, Rotation, Vector3, Velocity};
use astra_math::{gravity, kepler};
use std::alloc::{GlobalAlloc, Layout, System, alloc, alloc_zeroed, dealloc, realloc};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::hint::black_box;
use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

const REPEATS: usize = 16;
const EXPECTED_CASES: usize = 130;

struct CountingAllocator;

#[global_allocator]
static ALLOCATOR: CountingAllocator = CountingAllocator;

static COUNTS: [AtomicUsize; 4] = [const { AtomicUsize::new(0) }; 4];
static WINDOWS: AtomicUsize = AtomicUsize::new(0);
static MEASURED_COUNTS: [AtomicUsize; 4] = [const { AtomicUsize::new(0) }; 4];

// GlobalAlloc is needed to observe all four allocator entry points on stable Rust.
// SAFETY: Each method forwards the caller's unchanged arguments and return value
// to System. The observer only increments an atomic, so it cannot allocate or unwind.
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        COUNTS[0].fetch_add(1, Relaxed);
        // SAFETY: The caller guarantees a valid nonzero allocation layout.
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        COUNTS[1].fetch_add(1, Relaxed);
        // SAFETY: The caller guarantees a valid nonzero allocation layout.
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        COUNTS[2].fetch_add(1, Relaxed);
        // SAFETY: The caller supplies a live allocation and valid old and new sizes.
        unsafe { System.realloc(ptr, layout, size) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        COUNTS[3].fetch_add(1, Relaxed);
        // SAFETY: The caller supplies a live allocation and its matching layout.
        unsafe { System.dealloc(ptr, layout) }
    }
}

fn snapshot() -> [usize; 4] {
    COUNTS.each_ref().map(|count| count.load(Relaxed))
}

fn delta(before: [usize; 4], after: [usize; 4]) -> [usize; 4] {
    std::array::from_fn(|i| after[i] - before[i])
}

fn measure<T, U>(call: impl FnOnce() -> T, observe: impl FnOnce(&T) -> U) -> U {
    let before = snapshot();
    let result = black_box(call());
    let observed = black_box(observe(&result));
    drop(result);
    let changes = delta(before, snapshot());
    WINDOWS.fetch_add(1, Relaxed);
    for (count, change) in MEASURED_COUNTS.iter().zip(changes) {
        count.fetch_add(change, Relaxed);
    }
    assert_eq!(
        changes, [0; 4],
        "allocator calls [alloc, alloc_zeroed, realloc, dealloc]"
    );
    observed
}

fn value<T: Copy>(call: impl FnOnce() -> T) -> T {
    // Copy results carry no ownership. The original still ends inside the window.
    measure(call, |result| *result)
}

fn prove_observer() {
    let layout = black_box(Layout::new::<u64>());
    let grown = Layout::new::<[u64; 2]>();

    let before = snapshot();
    // SAFETY: The u64 layout has nonzero size.
    let ptr = black_box(unsafe { alloc(layout) });
    let after = snapshot();
    assert!(!ptr.is_null());
    assert_eq!(delta(before, after), [1, 0, 0, 0], "alloc control");

    let before = snapshot();
    // SAFETY: ptr is live with layout. The larger size is nonzero and fits isize.
    let ptr = black_box(unsafe { realloc(ptr, layout, black_box(grown.size())) });
    let after = snapshot();
    assert!(!ptr.is_null());
    assert_eq!(delta(before, after), [0, 0, 1, 0], "realloc control");

    let before = snapshot();
    // SAFETY: Reallocation retained the u64 alignment and grew to this layout.
    unsafe { dealloc(black_box(ptr), grown) };
    let after = snapshot();
    assert_eq!(delta(before, after), [0, 0, 0, 1], "dealloc control");

    let before = snapshot();
    // SAFETY: The u64 layout has nonzero size.
    let ptr = black_box(unsafe { alloc_zeroed(layout) });
    let after = snapshot();
    assert!(!ptr.is_null());
    // SAFETY: The allocation is live, aligned and initialized by alloc_zeroed.
    assert_eq!(black_box(unsafe { ptr.cast::<u64>().read() }), 0);
    // SAFETY: ptr is live with the original layout.
    unsafe { dealloc(ptr, layout) };
    assert_eq!(delta(before, after), [0, 1, 0, 0], "alloc_zeroed control");
}

const fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3 { x, y, z }
}

fn near(actual: Vector3, expected: Vector3, tolerance: f64) {
    for (actual, expected) in [actual.x, actual.y, actual.z]
        .into_iter()
        .zip([expected.x, expected.y, expected.z])
    {
        assert!(
            actual.is_finite() && (actual - expected).abs() <= tolerance,
            "expected {expected}, got {actual}, tolerance {tolerance}"
        );
    }
}

fn scale(i: usize) -> f64 {
    f64::from(1u32 << (i % 5))
}

fn vector_records(i: usize) {
    let x = scale(i);
    let (point, velocity, angular_velocity) = value(|| {
        let coords = Vector3::new(black_box(x), 2.0, -3.0);
        (Point3(coords), Velocity(coords), AngularVelocity(coords))
    });
    let expected = v(x, 2.0, -3.0);
    assert_eq!(point.0, expected);
    assert_eq!(velocity.0, expected);
    assert_eq!(angular_velocity.0, expected);
}

fn vector_math(i: usize) {
    let s = scale(i);
    let a = v(3.0 * s, 4.0 * s, 0.0);
    let b = v(0.0, 0.0, 2.0);
    assert_eq!(value(|| black_box(a).norm()), 5.0 * s);
    assert_eq!(value(|| black_box(a).dot(black_box(a))), 25.0 * s * s);
    assert_eq!(
        value(|| black_box(a).cross(black_box(b))),
        v(8.0 * s, -6.0 * s, 0.0)
    );
    assert_eq!(value(|| black_box(a) + black_box(b)), v(a.x, a.y, 2.0));
    assert_eq!(value(|| black_box(a) - black_box(b)), v(a.x, a.y, -2.0));
    assert_eq!(value(|| -black_box(a)), v(-a.x, -a.y, 0.0));
    assert_eq!(
        value(|| black_box(a) * black_box(2.0)),
        v(6.0 * s, 8.0 * s, 0.0)
    );
    assert!(value(|| black_box(a).is_finite()));
    assert!(!value(|| black_box(v(a.x, f64::INFINITY, 0.0)).is_finite()));
}

fn direction(scale: f64) {
    let result = value(|| Direction::new(black_box(v(3.0 * scale, 4.0 * scale, 0.0))));
    let direction = result.unwrap();
    near(
        value(|| black_box(direction).vector()),
        v(0.6, 0.8, 0.0),
        1e-12,
    );
}

fn rotation(i: usize) {
    let s = scale(i);
    let rotation =
        value(|| Rotation::from_axis_angle(black_box(v(0.0, 0.0, s)), black_box(FRAC_PI_2)))
            .unwrap();
    let vector = v(s, 0.0, 0.0);
    near(
        value(|| rotation.rotate(black_box(vector))).unwrap(),
        v(0.0, s, 0.0),
        1e-12,
    );
    let reverse = value(|| black_box(rotation).inverse());
    near(
        value(|| reverse.rotate(black_box(vector))).unwrap(),
        v(0.0, -s, 0.0),
        1e-12,
    );
    let twice = value(|| black_box(rotation).then(black_box(rotation)));
    near(
        value(|| twice.rotate(black_box(vector))).unwrap(),
        v(-s, 0.0, 0.0),
        1e-12,
    );
}

fn state(i: usize, position: Vector3, velocity: Vector3) -> State {
    State {
        frame: FrameId(1),
        epoch: Epoch(i as u64),
        position: Point3(position),
        velocity: Velocity(velocity),
    }
}

fn transform(i: usize) -> Transform {
    Transform {
        from: FrameId(1),
        to: FrameId(2),
        epoch: Epoch(i as u64),
        rotation: Rotation::IDENTITY,
        origin: Point3(v(0.0, 0.0, 0.0)),
        origin_velocity: Velocity(v(3.0, 0.0, 0.0)),
        angular_velocity: AngularVelocity(v(0.0, 0.0, 0.1)),
    }
}

fn rotating_platform(i: usize) {
    let x = 20.0 + i as f64;
    let input = state(i, v(x, 0.0, 0.0), v(0.0, 0.0, 0.0));
    let frame = transform(i);
    let out = value(|| black_box(frame).apply(black_box(input))).unwrap();
    assert_eq!(out.frame, frame.to);
    assert_eq!(out.epoch, input.epoch);
    near(out.position.0, input.position.0, 1e-12);
    near(out.velocity.0, v(3.0, 0.1 * x, 0.0), 1e-12);
}

fn rotated_frame(i: usize) -> Transform {
    let angle = black_box(FRAC_PI_2);
    let rotation = value(|| Rotation::from_axis_angle(black_box(v(0.0, 0.0, 1.0)), angle)).unwrap();
    Transform {
        rotation,
        origin: Point3(v(100.0 + i as f64, -30.0, 5.0)),
        origin_velocity: Velocity(v(13.0, 17.0, 19.0)),
        angular_velocity: AngularVelocity(v(2.0, 0.0, 0.0)),
        ..transform(i)
    }
}

fn frame_apply(i: usize) {
    let frame = rotated_frame(i);
    let input = state(i, v(2.0, 3.0, 4.0), v(5.0, 7.0, 11.0));
    let out = value(|| black_box(frame).apply(black_box(input))).unwrap();
    near(out.position.0, v(97.0 + i as f64, -28.0, 9.0), 1e-12);
    near(out.velocity.0, v(6.0, 14.0, 34.0), 1e-12);
}

fn frame_vector(i: usize) {
    let frame = rotated_frame(i);
    let z = 4.0 + i as f64;
    let input = v(2.0, 3.0, z);
    let free =
        value(|| black_box(frame).transform_vector(frame.from, frame.epoch, black_box(input)));
    near(free.unwrap(), v(-3.0, 2.0, z), 1e-12);
}

fn frame_direction(i: usize) {
    let frame = rotated_frame(i);
    let input = v(3.0 * scale(i), 4.0 * scale(i), 0.0);
    let direction = value(|| Direction::new(black_box(input))).unwrap();
    let out = value(|| {
        black_box(frame).transform_direction(frame.from, frame.epoch, black_box(direction))
    })
    .unwrap();
    near(value(|| black_box(out).vector()), v(-0.8, 0.6, 0.0), 1e-12);
}

fn frame_inverse(i: usize) {
    let frame = rotated_frame(i);
    let inverse = value(|| black_box(frame).inverse()).unwrap();
    assert_eq!(inverse.from, frame.to);
    assert_eq!(inverse.to, frame.from);
    assert_eq!(inverse.epoch, frame.epoch);
    near(inverse.origin.0, v(30.0, 100.0 + i as f64, -5.0), 1e-12);
    near(inverse.origin_velocity.0, v(-27.0, 13.0, -79.0), 1e-12);
    near(inverse.angular_velocity.0, v(0.0, 2.0, 0.0), 1e-12);
}

fn frame_compose(i: usize) {
    let mut parent = rotated_frame(i);
    parent.from = FrameId(2);
    parent.to = FrameId(3);
    let rotation =
        value(|| Rotation::from_axis_angle(black_box(v(1.0, 0.0, 0.0)), black_box(FRAC_PI_2)))
            .unwrap();
    let child = Transform {
        rotation,
        origin: Point3(v(3.0, 5.0, 7.0)),
        origin_velocity: Velocity(v(2.0, 3.0, 5.0)),
        angular_velocity: AngularVelocity(v(0.0, 1.0, 0.0)),
        ..transform(i)
    };
    let combined = value(|| black_box(child).then(black_box(parent))).unwrap();
    assert_eq!(combined.from, child.from);
    assert_eq!(combined.to, parent.to);
    assert_eq!(combined.epoch, child.epoch);
    near(combined.origin.0, v(95.0 + i as f64, -27.0, 12.0), 1e-12);
    near(combined.origin_velocity.0, v(10.0, 5.0, 30.0), 1e-12);
    near(combined.angular_velocity.0, v(1.0, 0.0, 0.0), 1e-12);

    let input = state(i, v(2.0, 3.0, 4.0), v(5.0, 7.0, 11.0));
    let out = value(|| black_box(combined).apply(black_box(input))).unwrap();
    near(out.position.0, v(99.0 + i as f64, -25.0, 15.0), 1e-12);
    near(out.velocity.0, v(21.0, 7.0, 39.0), 1e-12);
}

fn frame_error(i: usize, expected: Error) {
    let mut frame = transform(i);
    let mut input = state(i, v(20.0, 0.0, i as f64), v(0.0, 0.0, 0.0));
    match expected {
        Error::FrameMismatch => input.frame = FrameId(9),
        Error::EpochMismatch => input.epoch = Epoch(i as u64 + 1),
        Error::NonFinite => input.position.0.y = f64::NAN,
        Error::OutOfRange => {
            frame.origin.0.x = f64::MAX;
            input.position.0.x = f64::MAX;
        }
        _ => unreachable!(),
    }
    assert_eq!(
        value(|| black_box(frame).apply(black_box(input))),
        Err(expected)
    );
}

fn point_mass(i: usize) {
    let s = scale(i);
    let displacement = v(3.0 * s, 4.0 * s, 0.0);
    let acceleration =
        value(|| gravity::point_mass(black_box(125.0 * s * s), black_box(displacement)));
    near(acceleration.unwrap(), v(-3.0, -4.0, 0.0), 1e-12);
}

fn sphere(i: usize, distance_factor: f64, acceleration: f64) {
    let s = scale(i);
    let radius = 10.0 * s;
    let input = v(radius * distance_factor, 0.0, 0.0);
    let field = value(|| {
        gravity::uniform_sphere(
            black_box(125.0 * s * s),
            black_box(radius),
            black_box(input),
        )
    });
    near(field.unwrap(), v(acceleration, 0.0, 0.0), 1e-12);
}

fn orbit_state(position: Vector3, velocity: Vector3) -> kepler::InertialState {
    kepler::InertialState {
        position: Point3(position),
        velocity: Velocity(velocity),
    }
}

fn orbit(i: usize, mu: f64, speed: f64, seconds: f64, position: Vector3, velocity: Vector3) {
    let s = scale(i);
    let initial = orbit_state(v(s, 0.0, 0.0), v(0.0, speed, 0.0));
    let out = value(|| {
        kepler::propagate(
            black_box(initial),
            black_box(mu * s),
            black_box(seconds * s),
        )
    })
    .unwrap();
    near(
        out.position.0,
        v(position.x * s, position.y * s, position.z * s),
        1e-8,
    );
    near(out.velocity.0, velocity, 1e-8);
}

fn ellipse(i: usize, half_periods: f64) {
    orbit(
        i,
        1.0,
        1.5_f64.sqrt(),
        half_periods * TAU * 2.0_f64.sqrt(),
        v(-3.0, 0.0, 0.0),
        v(0.0, -1.0 / 6.0_f64.sqrt(), 0.0),
    );
}

fn orbit_error(i: usize, expected: Error) {
    let s = scale(i);
    let mut initial = orbit_state(v(s, 0.0, 0.0), v(0.0, 1.0, 1.0));
    let (mut mu, mut seconds) = (s, s);
    match expected {
        Error::InvalidMu => mu = -s,
        Error::NonFinite => seconds = f64::INFINITY,
        Error::SingularOrigin => initial.position.0 = v(0.0, 0.0, 0.0),
        Error::DegenerateOrbit => initial.velocity.0 = v(-1.0, 0.0, 0.0),
        Error::NoConvergence => seconds = 1e100 * s,
        Error::OutOfRange => {
            initial.velocity.0 = v(0.0, 1.0, 0.0);
            seconds = (1u32 << 21) as f64 * TAU * s;
        }
        _ => unreachable!(),
    }
    assert_eq!(
        value(|| kepler::propagate(black_box(initial), black_box(mu), black_box(seconds))),
        Err(expected),
    );
}

struct OrbitReference {
    mu: f64,
    radius: f64,
    velocity: Vector3,
    seconds: f64,
    final_position: Vector3,
    final_velocity: Vector3,
}

fn signed_scale(i: usize) -> (f64, f64) {
    let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
    (scale(i / 2), sign)
}

fn length(vector: Vector3) -> f64 {
    vector.x.hypot(vector.y).hypot(vector.z)
}

fn expect_vector(actual: Vector3, expected: Vector3, tolerance: f64, quantity: &str) {
    let error = length(actual - expected);
    assert!(
        error <= tolerance,
        "{quantity} error {error} exceeds {tolerance}, expected {expected:?}, got {actual:?}"
    );
}

impl OrbitReference {
    fn measure(&self, i: usize) -> kepler::InertialState {
        // Scaling radius, time and mu together preserves velocity. The negative
        // time partner reverses both velocities and reaches the same position.
        let (s, sign) = signed_scale(i);
        let initial = orbit_state(v(self.radius * s, 0.0, 0.0), self.velocity * sign);
        let mu = self.mu * s;
        let elapsed = self.seconds * s * sign;
        value(|| kepler::propagate(black_box(initial), black_box(mu), black_box(elapsed)))
            .expect("resolved reference arc")
    }

    fn check(
        &self,
        i: usize,
        out: kepler::InertialState,
        position_error: f64,
        velocity_error: f64,
    ) {
        let (s, sign) = signed_scale(i);
        let (p, u) = (out.position.0, out.velocity.0);
        assert!(p.is_finite() && u.is_finite());
        let r = self.radius * s;
        let incoming = self.velocity * sign;
        let h0 = v(0.0, -r * incoming.z, r * incoming.y);
        let h = v(
            p.y * u.z - p.z * u.y,
            p.z * u.x - p.x * u.z,
            p.x * u.y - p.y * u.x,
        );
        assert!(
            h.y * h0.y + h.z * h0.z > 0.0,
            "angular momentum reversed: {h0:?} -> {h:?}"
        );
        expect_vector(p, self.final_position * s, position_error * s, "position");
        expect_vector(u, self.final_velocity * sign, velocity_error, "velocity");
        expect_vector(h, h0, 1e-6 * length(h0), "angular momentum");

        let mu = self.mu * s;
        let potential = mu / r;
        let speed_squared = length(incoming).powi(2);
        let initial_energy = speed_squared / 2.0 - potential;
        let final_energy = length(u).powi(2) / 2.0 - mu / length(p);
        let tolerance = 1e-10 * potential.max(speed_squared);
        assert!(
            (final_energy - initial_energy).abs() <= tolerance,
            "specific energy {initial_energy} -> {final_energy}"
        );
    }

    fn check_stress(&self, i: usize, out: kepler::InertialState) {
        self.check(
            i,
            out,
            1e-8 * length(self.final_position),
            1e-8 * length(self.final_velocity),
        );
    }

    fn stress(&self, i: usize) {
        self.check_stress(i, self.measure(i));
    }
}

const FLYBY: OrbitReference = OrbitReference {
    mu: 1e5,
    radius: 1e9,
    velocity: v(-1e4, 0.1, 0.0),
    seconds: 3e5,
    final_position: v(-2_000_000_000.026_065_3, 29_600.000_000_233_536, 0.0),
    final_velocity: v(-10_000.000_000_014_8, 0.098_000_000_000_109_53, 0.0),
};

const SHORT_FLYBY: OrbitReference = OrbitReference {
    mu: 1e3,
    radius: 1e8,
    velocity: v(-1e4, 0.5, 0.0),
    seconds: 3e4,
    final_position: v(-200_000_000.000_228_85, 14_999.200_000_010_318, 0.0),
    final_velocity: v(-10_000.000_000_001_5, 0.499_960_000_000_056_25, 0.0),
};

const ORIENTATION_FLYBY: OrbitReference = OrbitReference {
    mu: 1.0,
    radius: 1.0,
    velocity: v(-2048.0, 0.0001, 0.0),
    seconds: 3.0 / 2048.0,
    final_position: v(1.838_987_500_417_765_6, -0.786_225_943_691_992_7, 0.0),
    final_velocity: v(1_883.116_813_987_195_2, -805.092_581_555_340_3, 0.0),
};

const ESCAPE_STEP: f64 = 1.0 / 134_217_728.0;
const ESCAPE_VELOCITY: Vector3 = v(0.0, 1.0 + ESCAPE_STEP, 1.0 - ESCAPE_STEP);
const ESCAPE_TAIL: OrbitReference = OrbitReference {
    mu: 1.0,
    radius: 1.0,
    velocity: ESCAPE_VELOCITY,
    seconds: 1e27,
    final_position: v(
        -1.059_764_388_486_691e19,
        111_759_189_647.920_1,
        111_759_187_982.578_41,
    ),
    final_velocity: v(
        -1.054_566_373_709_138_7e-8,
        1.111_166_638_870_436e-16,
        1.111_166_622_312_763e-16,
    ),
};

const ESCAPE_SHORT: OrbitReference = OrbitReference {
    mu: 1.0,
    radius: 1.0,
    velocity: ESCAPE_VELOCITY,
    seconds: 1.0,
    final_position: v(
        0.608_721_781_282_468_8,
        0.884_622_206_987_854_3,
        0.884_622_193_805_956_3,
    ),
    final_velocity: v(
        -0.635_834_147_689_268_6,
        0.718_763_503_947_019_6,
        0.718_763_493_236_608_8,
    ),
};

const RESOLVED_TRANSIT: OrbitReference = OrbitReference {
    mu: 1.0 / 4_194_304.0,
    radius: 1_073_741_824.0,
    velocity: v(-16_384.0, 1.0 / 67_108_864.0, 0.0),
    seconds: 65_536.062_5,
    final_position: v(-1024.0, 0.000_976_561_568_677_425_4, 0.0),
    final_velocity: v(-16_384.0, -1.490_116_119_384_088e-8, 0.0),
};

fn unresolved_transit(i: usize) {
    let (s, sign) = signed_scale(i);
    let initial = orbit_state(
        v(RESOLVED_TRANSIT.radius * s, 0.0, 0.0),
        RESOLVED_TRANSIT.velocity * sign,
    );
    let mu = RESOLVED_TRANSIT.mu * s;
    let elapsed = 65_536.0 * s * sign;
    assert_eq!(
        value(|| kepler::propagate(black_box(initial), black_box(mu), black_box(elapsed))),
        Err(Error::OutOfRange),
    );
}

fn resolved_transit(i: usize) {
    // Both endpoints are resolved, with independently evaluated hyperbolic states.
    let reference = if (i / 2).is_multiple_of(2) {
        RESOLVED_TRANSIT
    } else {
        OrbitReference {
            seconds: 65_536.125,
            final_position: v(-2048.0, 0.000_976_560_637_354_850_8, 0.0),
            final_velocity: v(-16_384.0, -1.490_116_119_384_596_2e-8, 0.0),
            ..RESOLVED_TRANSIT
        }
    };
    reference.stress(i);
}

fn barker_parameter(time: f64) -> f64 {
    let target = time.abs();
    let mut lower = 0.0;
    let mut upper = 2.0 * (3.0 * target).cbrt();
    for _ in 0..64 {
        let mid = f64::midpoint(lower, upper);
        if mid + mid.powi(3) / 3.0 < target {
            lower = mid;
        } else {
            upper = mid;
        }
    }
    f64::midpoint(lower, upper).copysign(time)
}

fn oblique_parabola(i: usize) {
    let (s, sign) = signed_scale(i);
    let m = if (i / 2).is_multiple_of(2) {
        20_000.0
    } else {
        20_001.0
    };
    let radius = (m * m + 1.0) * s;
    let position = v((m * m - 1.0) * s, 2.0 * m * s, 0.0);
    let velocity = v(0.0, 0.0, 1.0);
    let initial = orbit_state(position, velocity);
    let mu = radius / 2.0;
    let elapsed = sign * 1e34 * radius * std::f64::consts::SQRT_2;
    let out = value(|| kepler::propagate(black_box(initial), black_box(mu), black_box(elapsed)))
        .expect("resolved parabolic arc");
    let (p, u) = (out.position.0, out.velocity.0);
    assert!(p.is_finite() && u.is_finite());

    // The integer components yield an exact radius. At unit-speed periapsis,
    // Barker's equation is D + D^3/3 = elapsed / (2 radius).
    let d = barker_parameter(elapsed / (2.0 * radius));
    let expected_p = position * (1.0 - d * d) + velocity * (2.0 * radius * d);
    let expected_u = (velocity - position * (d / radius)) * (1.0 + d * d).recip();
    expect_vector(p, expected_p, 1e-8 * length(expected_p), "position");
    expect_vector(u, expected_u, 1e-8 * length(expected_u), "velocity");

    let h = p.cross(u);
    let h0 = position.cross(velocity);
    assert!(
        h.dot(h0) > 0.0,
        "angular momentum reversed: {h0:?} -> {h:?}"
    );
    expect_vector(h, h0, 1e-6 * length(h0), "angular momentum");
    let energy = length(u).powi(2) / 2.0 - mu / length(p);
    assert!(energy.abs() <= 1e-10, "parabolic specific energy {energy}");
}

fn long_escape_arc(i: usize, exponent: i32, final_position: Vector3, final_velocity: Vector3) {
    OrbitReference {
        mu: 1.0,
        radius: 1.0,
        velocity: v(2.0_f64.powi(-exponent), 1.0, 1.0),
        seconds: 1e35,
        final_position,
        final_velocity,
    }
    .stress(i);
}

fn tiny_escape_energy(i: usize, exponent: i32) {
    // Both positive energies are too small to separate the rounded reference states.
    long_escape_arc(
        i,
        exponent,
        v(
            -3.556_893_304_490_063e23,
            843_432_665_301.749_3,
            843_432_665_301.749_3,
        ),
        v(
            -2.371_262_202_993_375_4e-12,
            2.811_442_217_672_497_5e-24,
            2.811_442_217_672_497_5e-24,
        ),
    );
}

fn outbound_adjacent_anomalies(i: usize) {
    const TIME: u64 = 0x442f_cd46_69f1_b2f1;
    let (time_bits, expected_p) = [
        (
            TIME,
            v(
                1.061_699_474_259_987_4e17,
                5.308_497_371_299_937e16,
                2.796_737_884_440_814e17,
            ),
        ),
        (
            TIME - 1,
            v(
                1.061_699_474_259_987_2e17,
                5.308_497_371_299_936e16,
                2.796_737_884_440_813_8e17,
            ),
        ),
        (
            TIME + 1,
            v(
                1.061_699_474_259_987_5e17,
                5.308_497_371_299_938e16,
                2.796_737_884_440_814_4e17,
            ),
        ),
    ][(i / 2) % 3];
    let s = scale(i / 6);
    let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
    let p0 = v(6.0, 3.0, 2.0) * s;
    let u0 = v(2.0, 1.0, 2.0) * sign;
    let initial = orbit_state(p0, u0);
    let mu = f64::from_bits(0x403f_7fff_c100_0000) * s;
    let elapsed = f64::from_bits(time_bits) * s * sign;
    let out = value(|| kepler::propagate(black_box(initial), black_box(mu), black_box(elapsed)))
        .expect("resolved outbound arc");
    let (p, u) = (out.position.0, out.velocity.0);
    assert!(p.is_finite() && u.is_finite());

    let expected_p = expected_p * s;
    let expected_u = v(
        0.000_361_959_027_071_357_9,
        0.000_180_979_513_535_678_96,
        0.000_953_475_581_525_995_3,
    ) * sign;
    expect_vector(p, expected_p, 1e-8 * length(expected_p), "position");
    expect_vector(u, expected_u, 1e-8 * length(expected_u), "velocity");

    let h = p.cross(u);
    let h0 = v(4.0, -8.0, 0.0) * (s * sign);
    assert!(
        h.dot(h0) > 0.0,
        "angular momentum reversed: {h0:?} -> {h:?}"
    );
    // At the distant oblique endpoint, roundoff in the two cross products
    // is bounded at the scales of their positions and velocities.
    let momentum_tolerance =
        16.0 * f64::EPSILON * (length(p) * length(u) + length(p0) * length(u0));
    expect_vector(h, h0, momentum_tolerance, "angular momentum");
    let potential = mu / length(p0);
    let speed_squared = length(u0).powi(2);
    let initial_energy = speed_squared / 2.0 - potential;
    let final_energy = length(u).powi(2) / 2.0 - mu / length(p);
    assert!(
        (final_energy - initial_energy).abs() <= 1e-10 * potential.max(speed_squared),
        "specific energy {initial_energy} -> {final_energy}"
    );
}

// Length, time and mu share one power of two, and velocity reverses with time.
// Both changes are exact and keep the dimensionless arc.
fn measure_scaled(
    i: usize,
    initial: kepler::InertialState,
    mu: f64,
    seconds: f64,
) -> Result<kepler::InertialState, Error> {
    let (s, sign) = signed_scale(i);
    let scaled = orbit_state(initial.position.0 * s, initial.velocity.0 * sign);
    value(|| {
        kepler::propagate(
            black_box(scaled),
            black_box(mu * s),
            black_box(seconds * s * sign),
        )
    })
}

fn measure_arc(
    i: usize,
    initial: kepler::InertialState,
    seconds: f64,
) -> Result<kepler::InertialState, Error> {
    measure_scaled(i, initial, 1.0, seconds)
}

fn expect_state(actual: kepler::InertialState, position: Vector3, velocity: Vector3) {
    expect_vector(
        actual.position.0,
        position,
        1e-8 * length(position),
        "position",
    );
    expect_vector(
        actual.velocity.0,
        velocity,
        1e-8 * length(velocity),
        "velocity",
    );
}

// Evaluates a * b - c * d without losing the difference of close products.
fn determinant(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let rounded = c * d;
    a.mul_add(b, -rounded) + (-c).mul_add(d, rounded)
}

fn expect_oblique_plane(initial: kepler::InertialState, out: kepler::InertialState, i: usize) {
    fn momentum(p: Vector3, u: Vector3) -> Vector3 {
        v(
            determinant(p.y, u.z, p.z, u.y),
            determinant(p.z, u.x, p.x, u.z),
            determinant(p.x, u.y, p.y, u.x),
        )
    }
    let (s, sign) = signed_scale(i);
    let (p0, u0) = (initial.position.0 * s, initial.velocity.0 * sign);
    let (p, u) = (out.position.0, out.velocity.0);
    let h0 = momentum(p0, u0);
    let h = momentum(p, u);
    let initial_scale = length(p0) * length(u0);
    let final_scale = length(p) * length(u);
    assert!(
        length(h) > 32.0 * f64::EPSILON * final_scale,
        "lost output plane"
    );
    assert!(
        h.dot(h0) > 0.0,
        "angular momentum reversed: {h0:?} -> {h:?}"
    );
    expect_vector(
        h,
        h0,
        16.0 * f64::EPSILON * (initial_scale + final_scale),
        "angular momentum",
    );
}

fn phase_initial(exponent: i32) -> kepler::InertialState {
    let y = 2.0_f64.powi(-26) * (1.0 - 2.0_f64.powi(-exponent));
    orbit_state(v(1.0, y, 0.0), v(1.0, 1.0 - f64::EPSILON / 2.0, 0.0))
}

fn resolved_near_apoapsis(i: usize) {
    // Independent classical Kepler references at about 0.875 half-periods.
    let (exponent, time_bits, p, u) = if (i / 2).is_multiple_of(2) {
        (
            20,
            0x46af_19a6_e42b_933d,
            v(69_697_792_993_587.82, 4.676_705_922_373_141_4e21, 0.0),
            v(3.009_194_341_464_853_4e-20, 2.033_510_156_930_541e-12, 0.0),
        )
    } else {
        (
            24,
            0x470f_19a5_859c_0f54,
            v(1_115_051_063_819_031.8, 7.482_726_124_222_905e22, 0.0),
            v(7.562_311_295_589_008e-21, 5.083_776_530_858_477e-13, 0.0),
        )
    };
    let (s, sign) = signed_scale(i);
    let out = measure_arc(i, phase_initial(exponent), f64::from_bits(time_bits))
        .expect("resolved near-escape endpoint");
    expect_state(out, p * s, u * sign);
    assert!(out.position.0.dot(out.velocity.0) * sign > 0.0);
}

fn immediately_before_apoapsis(i: usize) {
    let result = measure_arc(i, phase_initial(20), f64::from_bits(0x46b1_c583_f018_e66b));
    // A conservative refusal is permitted when the velocity cannot be resolved.
    match result {
        Ok(out) => {
            let (s, sign) = signed_scale(i);
            expect_state(
                out,
                v(70_368_711_143_409.266, 4.722_368_734_395_656e21, 0.0) * s,
                v(-2.117_581_326_962_207e-22, 3.040_908_944_134_507_6e-27, 0.0) * sign,
            );
            assert!(out.position.0.dot(out.velocity.0) * sign > 0.0);
        }
        Err(error) => assert_eq!(error, Error::OutOfRange),
    }
}

fn unresolved_half_period(i: usize, time_bits: u64) {
    assert_eq!(
        measure_arc(i, phase_initial(20), f64::from_bits(time_bits)),
        Err(Error::OutOfRange),
    );
}

const OBLIQUE_START: kepler::InertialState = kepler::InertialState {
    position: Point3(v(6.0, 5.0, -6.0)),
    velocity: Velocity(v(
        -11.999_999_999_999_902,
        -10.000_000_000_000_103,
        12.000_000_000_000_01,
    )),
};

const OBLIQUE_ESCAPE: kepler::InertialState = kepler::InertialState {
    position: Point3(v(6.0, -2.0, -3.0)),
    velocity: Velocity(v(-7.0, 10.0, -5.0)),
};

fn check_identity(actual: kepler::InertialState, expected: kepler::InertialState) {
    for (actual, expected) in [
        (actual.position.0, expected.position.0),
        (actual.velocity.0, expected.velocity.0),
    ] {
        assert_eq!(
            [actual.x.to_bits(), actual.y.to_bits(), actual.z.to_bits()],
            [
                expected.x.to_bits(),
                expected.y.to_bits(),
                expected.z.to_bits()
            ],
        );
    }
}

fn oblique_plane_identity(i: usize) {
    let (s, sign) = signed_scale(i);
    let out = measure_arc(i, OBLIQUE_START, 0.0).expect("resolved initial plane");
    check_identity(
        out,
        orbit_state(
            OBLIQUE_START.position.0 * s,
            OBLIQUE_START.velocity.0 * sign,
        ),
    );
}

fn oblique_plane_arc(i: usize) {
    let (s, sign) = signed_scale(i);
    let out = measure_arc(i, OBLIQUE_START, 0.05).expect("resolved oblique arc");
    expect_state(
        out,
        v(
            5.399_991_583_327_111,
            4.499_992_986_105_917,
            -5.399_991_583_327_106,
        ) * s,
        v(
            -12.000_348_916_573_603,
            -10.000_290_763_811_52,
            12.000_348_916_573_712,
        ) * sign,
    );
    expect_oblique_plane(OBLIQUE_START, out, i);
}

fn oblique_output_arc(i: usize) {
    let (s, sign) = signed_scale(i);
    let out =
        measure_arc(i, OBLIQUE_ESCAPE, -32_711_475_171_083.02).expect("resolved output plane");
    expect_state(
        out,
        v(
            228_654_412_513_513.5,
            -326_869_553_522_334.1,
            163_568_928_893_445.62,
        ) * s,
        v(
            -6.990_036_717_012_327,
            9.992_504_214_890_468,
            -5.000_353_179_976_539,
        ) * sign,
    );
    expect_oblique_plane(OBLIQUE_ESCAPE, out, i);
}

fn unresolved_oblique_output(i: usize, seconds: f64) {
    assert_eq!(
        measure_arc(i, OBLIQUE_ESCAPE, seconds),
        Err(Error::OutOfRange)
    );
}

fn plane_threshold(i: usize, above: bool) {
    let (s, sign) = signed_scale(i);
    // With delta = 2^-47, the exact condition is
    // delta^2 + z^2 > delta^2 * (1 + delta^2 + z^2).
    let delta = 2.0_f64.powi(-47);
    let z = if above { 2.0 * delta * delta } else { 0.0 };
    let (p_scale, v_scale, z) = if (i / 2).is_multiple_of(2) {
        (s, 1.0, z)
    } else {
        // Start with one or two minimum subnormal steps, then scale exactly by s.
        let z_bits = if above { 2 } else { 1 };
        (
            2.0_f64.powi(1023),
            2.0_f64.powi(-980) * s,
            f64::from_bits(z_bits) * s,
        )
    };
    let initial = orbit_state(
        v(p_scale, -0.0, 0.0),
        v(v_scale * sign, delta * v_scale * sign, z * sign),
    );
    let out = value(|| kepler::propagate(black_box(initial), black_box(s), black_box(0.0 * sign)));
    if above {
        check_identity(out.expect("plane above exact threshold"), initial);
    } else {
        assert_eq!(out, Err(Error::DegenerateOrbit));
    }
}

// An arc and its final state for the exact binary64 inputs. The states come
// from the classical eccentric or hyperbolic anomaly with 150 decimal digits.
struct Arc {
    position: Vector3,
    velocity: Vector3,
    mu: f64,
    seconds: f64,
    final_position: Vector3,
    final_velocity: Vector3,
}

impl Arc {
    fn measure(&self, i: usize) -> Result<kepler::InertialState, Error> {
        measure_scaled(
            i,
            orbit_state(self.position, self.velocity),
            self.mu,
            self.seconds,
        )
    }

    fn check(&self, i: usize, relative: f64) {
        let out = self.measure(i).expect("resolved arc");
        self.check_state(i, relative, out);
    }

    fn check_state(&self, i: usize, relative: f64, out: kepler::InertialState) {
        let initial = orbit_state(self.position, self.velocity);
        let (s, sign) = signed_scale(i);
        let (p, u) = (out.position.0, out.velocity.0);
        for (actual, expected, quantity) in [
            (p, self.final_position * s, "position"),
            (u, self.final_velocity * sign, "velocity"),
        ] {
            expect_vector(actual, expected, relative * length(expected), quantity);
        }
        expect_oblique_plane(initial, out, i);
        let potential = self.mu / length(self.position);
        let speed_squared = length(self.velocity).powi(2);
        let initial_energy = speed_squared / 2.0 - potential;
        let final_energy = length(u).powi(2) / 2.0 - self.mu * s / length(p);
        assert!(
            (final_energy - initial_energy).abs() <= 1e-10 * potential.max(speed_squared),
            "specific energy {initial_energy:e} -> {final_energy:e}"
        );
    }
}

const fn unit_arc(
    velocity: Vector3,
    seconds: f64,
    final_position: Vector3,
    final_velocity: Vector3,
) -> Arc {
    Arc {
        position: v(1.0, 0.0, 0.0),
        velocity,
        mu: 1.0,
        seconds,
        final_position,
        final_velocity,
    }
}

fn expect_arc(i: usize, arc: &Arc, relative: f64) {
    arc.check(i, relative);
}

// Checks the arcs in turn. Every one runs with both signs of time.
fn expect_arcs(i: usize, arcs: &[Arc], relative: f64) {
    arcs[(i / 2) % arcs.len()].check(i, relative);
}

#[derive(Clone, Copy)]
enum RadialOutcome {
    Outward,
    Inward,
    OutwardOrUnresolved,
    InwardOrUnresolved,
}
use RadialOutcome::{Inward, InwardOrUnresolved, Outward, OutwardOrUnresolved};

// Each expectation comes from the requested orbit at the exact input bits.
// A vector tolerance alone can accept a state on the wrong side of an apsis.
fn expect_direction(i: usize, arc: &Arc, expected: RadialOutcome) {
    let out = match arc.measure(i) {
        Err(Error::OutOfRange) if matches!(expected, OutwardOrUnresolved | InwardOrUnresolved) => {
            return;
        }
        result => result.expect("resolved arc with a radial direction"),
    };
    arc.check_state(i, 1e-8, out);

    let (scale, sign) = signed_scale(i);
    let radial = returned_radial_product(out) * sign / scale;
    let outward = matches!(expected, Outward | OutwardOrUnresolved);
    assert!(
        if outward { radial > 0.0 } else { radial < 0.0 },
        "wrong radial direction: t={:016x}, product {radial:e}, expected outward {outward}",
        arc.seconds.to_bits()
    );
}

fn expect_directions<const N: usize>(i: usize, arcs: &[Arc; N], expected: [RadialOutcome; N]) {
    let index = (i / 2) % N;
    expect_direction(i, &arcs[index], expected[index]);
}

// Recover the cancellation residual of the products of the returned f64s.
fn returned_radial_product(out: kepler::InertialState) -> f64 {
    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let sum = a + b;
        let rounded_b = sum - a;
        (sum, (a - (sum - rounded_b)) + (b - rounded_b))
    }

    let (p, u) = (out.position.0, out.velocity.0);
    let (x, y, z) = (p.x * u.x, p.y * u.y, p.z * u.z);
    let (xy, xy_error) = two_sum(x, y);
    let (dot, dot_error) = two_sum(xy, z);
    dot + (xy_error
        + dot_error
        + p.x.mul_add(u.x, -x)
        + p.y.mul_add(u.y, -y)
        + p.z.mul_add(u.z, -z))
}

// A tangential start at the outer apsis returns after 10^4 and 10^6 periods.
const FOLDED_OUTER_APSIS: [Arc; 2] = [
    unit_arc(
        v(0.0, 1.0 / 4096.0, 0.0),
        f64::from_bits(0x40d5_b19a_9a90_7329),
        v(1.0, -3.635_437_928_099_861e-16, 0.0),
        v(1.489_075_375_349_703e-12, 1.0 / 4096.0, 0.0),
    ),
    unit_arc(
        v(0.0, 1.0 / 4096.0, 0.0),
        f64::from_bits(0x4140_f2c0_c8c0_d9f8),
        v(1.0, -3.990_709_295_979_911e-14, 0.0),
        v(1.634_594_527_633_371_5e-10, 1.0 / 4096.0, 0.0),
    ),
];

// A radial start reaches either side of apoapsis after 29999.5 periods.
const FOLDED_RADIAL_START: [Arc; 2] = [
    unit_arc(
        v(-1.0 / 512.0, 1.2, 0.0),
        f64::from_bits(0x411b_7412_e368_119a),
        v(-2.571_420_757_018_642_3, -0.013_696_753_586_931_107, 0.0),
        v(0.002_485_588_258_666_645, -0.466_654_845_277_584_05, 0.0),
    ),
    unit_arc(
        v(-1.0 / 512.0, 1.2, 0.0),
        f64::from_bits(0x411b_7412_e368_919a),
        v(-2.571_420_752_277_483_7, -0.013_697_643_660_410_777, 0.0),
        v(0.002_485_876_705_190_145_6, -0.466_654_843_741_114_6, 0.0),
    ),
];

// The last duration below 2^20 periods. The next one is above the limit.
const BELOW_TURN_CAP: Arc = unit_arc(
    v(0.0, 1.0 - 1.0 / 1024.0, 0.0),
    f64::from_bits(0x4159_0f2f_f117_af46),
    v(1.0, -8.896_124_966_294_19e-10, 0.0),
    v(8.904_821_080_630_743e-10, 1.0 - 1.0 / 1024.0, 0.0),
);

fn elapsed_turn_cap(i: usize) {
    if (i / 2).is_multiple_of(2) {
        expect_direction(i, &BELOW_TURN_CAP, Outward);
    } else {
        let initial = orbit_state(BELOW_TURN_CAP.position, BELOW_TURN_CAP.velocity);
        let above = BELOW_TURN_CAP.seconds.next_up();
        refuse(i, initial, 1.0, above, Error::OutOfRange);
    }
}

// Short arcs on elongated orbits from beyond the semi-major axis. The first
// pair is within one representable duration of apoapsis. The neighbor pair
// straddles the first arrival by four representable durations on each side.
// The radius does not grow visibly, and the radial motion cancels.
const SHORT_APSIS_ARRIVALS: [Arc; 2] = [
    unit_arc(
        v(1.0 / 67_108_864.0, 1.0 / 4096.0, 0.0),
        f64::from_bits(0x3e50_0000_1000_0011),
        v(1.0, 3.637_979_023_932_161e-12, 0.0),
        v(
            -8.881_784_737_425_917e-16,
            0.000_244_140_624_999_999_97,
            0.0,
        ),
    ),
    unit_arc(
        v(1.0 / 134_217_728.0, 0.0625, 0.0),
        f64::from_bits(0x3e40_1010_1010_1010),
        v(1.0, 4.674_874_100_030_637e-10, 0.0),
        v(-2.921_796_312_519_11e-11, 0.0625, 0.0),
    ),
];

const SHORT_APSIS_NEIGHBORS: [Arc; 2] = [
    unit_arc(
        v(1.0 / 67_108_864.0, 1.0 / 4096.0, 0.0),
        f64::from_bits(0x3e50_0000_1000_000d),
        v(1.0, 3.637_979_023_932_158e-12, 0.0),
        v(
            -8.881_784_605_077_019e-16,
            0.000_244_140_624_999_999_97,
            0.0,
        ),
    ),
    unit_arc(
        v(1.0 / 67_108_864.0, 1.0 / 4096.0, 0.0),
        f64::from_bits(0x3e50_0000_1000_0015),
        v(1.0, 3.637_979_023_932_164_4e-12, 0.0),
        v(
            -8.881_784_869_774_815e-16,
            0.000_244_140_624_999_999_97,
            0.0,
        ),
    ),
];

// Four representable durations on each side of a short apoapsis in an exact
// tilted basis. Independently rounding all endpoint components loses the
// outward sign, so reconstructing the returned radial product matters here.
const DIRECTED_SHORT_APSIS: [Arc; 2] = [
    Arc {
        position: v(2.0, 1.0, 2.0),
        velocity: v(
            -0.062_499_970_197_677_61,
            -0.124_999_985_098_838_8,
            0.125_000_029_802_322_4,
        ),
        mu: 27.0,
        seconds: f64::from_bits(0x3e50_1010_1010_100d),
        final_position: v(
            1.999_999_999_065_025_5,
            0.999_999_998_130_050_5,
            2.000_000_001_869_95,
        ),
        final_velocity: v(
            -0.062_500_000_116_871_85,
            -0.125_000_000_058_435_92,
            0.124_999_999_883_128_13,
        ),
    },
    Arc {
        position: v(2.0, 1.0, 2.0),
        velocity: v(
            -0.062_499_970_197_677_61,
            -0.124_999_985_098_838_8,
            0.125_000_029_802_322_4,
        ),
        mu: 27.0,
        seconds: f64::from_bits(0x3e50_1010_1010_1015),
        final_position: v(
            1.999_999_999_065_025_5,
            0.999_999_998_130_050_5,
            2.000_000_001_869_95,
        ),
        final_velocity: v(
            -0.062_500_000_116_871_85,
            -0.125_000_000_058_435_92,
            0.124_999_999_883_128_13,
        ),
    },
];

// The exact starting dot is 2^-52 despite cancellation between order-one
// products. Radial growth rounds away. The center and its adjacent durations
// share the same nearest vectors, even though the last one ends inward.
const CANCELLED_SHORT_CENTER: Arc = Arc {
    position: v(1.0, 2.0, 2.0),
    velocity: v(
        f64::from_bits(0x3fff_ae14_7ae1_47ae),
        f64::from_bits(0x3fef_ae14_7ae1_47af),
        f64::from_bits(0xbfff_ae14_7ae1_47ae),
    ),
    mu: 27.0,
    seconds: f64::from_bits(0x3cd6_5579_ecd8_b140),
    final_position: v(
        1.000_000_000_000_002_4,
        2.000_000_000_000_001_3,
        1.999_999_999_999_997_6,
    ),
    final_velocity: v(
        1.979_999_999_999_998_6,
        0.989_999_999_999_997_7,
        -1.980_000_000_000_002_4,
    ),
};

const CANCELLED_SHORT_APSIS: [Arc; 5] = [
    CANCELLED_SHORT_CENTER,
    Arc {
        seconds: CANCELLED_SHORT_CENTER.seconds.next_down(),
        ..CANCELLED_SHORT_CENTER
    },
    Arc {
        seconds: CANCELLED_SHORT_CENTER.seconds.next_up(),
        ..CANCELLED_SHORT_CENTER
    },
    Arc {
        seconds: CANCELLED_SHORT_CENTER.seconds / 8.0,
        final_position: v(1.000_000_000_000_000_2, 2.0, 1.999_999_999_999_999_8),
        final_velocity: v(
            1.979_999_999_999_999_8,
            0.989_999_999_999_999_8,
            -1.980_000_000_000_000_2,
        ),
        ..CANCELLED_SHORT_CENTER
    },
    Arc {
        seconds: CANCELLED_SHORT_CENTER.seconds * 32.0,
        final_position: v(
            1.000_000_000_000_078_6,
            2.000_000_000_000_039,
            1.999_999_999_999_921_4,
        ),
        final_velocity: v(
            1.979_999_999_999_960_2,
            0.989_999_999_999_920_7,
            -1.980_000_000_000_079_3,
        ),
        ..CANCELLED_SHORT_CENTER
    },
];

// The radius has grown visibly, first without a cancellation of the radial
// motion and then with one, close to the longest short arc.
const SHORT_OUTWARD_ARC: Arc = unit_arc(
    v(1.0 / 16_777_216.0, 1.0 / 4096.0, 0.0),
    f64::from_bits(0x3e70_0000_0d50_ce36),
    v(1.000_000_000_000_001_8, 1.455_191_595_020_948_7e-11, 0.0),
    v(
        -2.956_667_331_724_891_4e-15,
        0.000_244_140_624_999_999_57,
        0.0,
    ),
);

const SHORT_OUTWARD_CANCELLATION: Arc = unit_arc(
    v(0.23, 1.0 / 1_048_576.0, 0.0),
    0.235_2,
    v(1.027_163_827_080_348, 2.223_538_460_723_746e-7, 0.0),
    v(0.003_010_983_883_739_64, 9.291_057_522_595_27e-7, 0.0),
);

// A tangential start moves inward, and nothing cancels.
const SHORT_TANGENTIAL_ARC: Arc = unit_arc(
    v(0.0, 1.0 / 1_048_576.0, 0.0),
    1e-6,
    v(0.999_999_999_999_5, 9.536_743_164_060_91e-13, 0.0),
    v(-1.000_000_000_000_333_3e-6, 9.536_743_164_057_731e-7, 0.0),
);

// The two arcs turn while the change in radius is invisible. The ordinary
// dimensionless durations are normal, but the power-of-two clock used to
// certify the radial sign is subnormal in both cases.
fn short_subnormal_clock(i: usize) {
    let (length, velocity, mu, seconds) = [
        (
            1024.0,
            v(4.172_013_236_029_621e-308, 1.5 / 4096.0, 0.0),
            2304.0,
            f64::from_bits(0x00aa_aaaa_aaaa_aaab),
        ),
        (
            1.0,
            v(3.270_858_377_047_223e-306, 112.0 / 4096.0, 0.0),
            12_544.0,
            f64::from_bits(0x0000_3000_0000_0000),
        ),
    ][(i / 2) % 2];
    let initial = orbit_state(v(length, 0.0, 0.0), velocity);
    refuse(i, initial, mu, seconds, Error::OutOfRange);
}

// A short, nearly circular arc with radius growth just above rounding. The
// rounded endpoint vectors do not need a certified radial direction.
const NEAR_CIRCULAR_SHORT_ARC: Arc = Arc {
    position: v(
        38_949_253.127_105_854,
        -52_104_814.339_087_27,
        7_572_810.420_681_618,
    ),
    velocity: v(
        1_443.018_681_490_501_4,
        812.947_841_597_220_8,
        -1_828.383_753_132_785_2,
    ),
    mu: EARTH,
    seconds: f64::from_bits(0x40b2_c2bb_c3b4_c463),
    final_position: v(
        45_206_293.294_190_906,
        -47_371_355.719_695_754,
        -1_284_195.473_965_532,
    ),
    final_velocity: v(
        1_155.487_057_448_755_2,
        1_152.824_961_368_574_8,
        -1_849.869_867_185_808_5,
    ),
};

// The same kind of start beyond a quarter of the time scale. The first arc falls
// inward, the second one ends on its apoapsis.
const LONG_OUTER_ARCS: [Arc; 2] = [
    unit_arc(
        v(-0.3, 1.0 / 1024.0, 0.0),
        0.5,
        v(0.702_432_674_472_522_6, 0.000_458_306_931_553_525_5, 0.0),
        v(-0.968_115_557_653_209_2, 0.000_758_604_274_470_680_3, 0.0),
    ),
    unit_arc(
        v(0.5, 1.0 / 1024.0, 0.0),
        f64::from_bits(0x3fe3_220d_5c1f_fcc4),
        v(1.142_857_152_588_401, 0.000_558_036_251_222_145_6, 0.0),
        v(-4.172_328_082_729_156_6e-7, 0.000_854_491_976_496_975, 0.0),
    ),
];

// An elongated ellipse, entered inside its semi-major axis but not near escape.
const ELONGATED_INNER_ARRIVAL: Arc = unit_arc(
    v(1.36, 0.22, 0.0),
    f64::from_bits(0x4057_fc4d_07d6_4266),
    v(18.681_937_867_857_428, 5.873_934_226_631_928_5, 0.0),
    v(-0.003_369_505_074_795_867, 0.010_716_647_824_785_201, 0.0),
);

// A bound start is near escape if alpha = 2 - r v^2 / mu is at most 2^-8. This
// one is a millionth above, and its represented duration ends on the apoapsis.
const ABOVE_SIGN_LIMIT: Arc = unit_arc(
    v(0.8, 1.164_514_382_089_697_5, 0.0),
    f64::from_bits(0x40c9_21a8_207f_3c81),
    v(-182.562_227_443_655_42, 477.618_810_926_258_3, 0.0),
    v(
        -0.002_127_354_177_631_651_3,
        -0.000_813_147_448_017_836_1,
        0.0,
    ),
);

fn near_escape_limit(i: usize) {
    if (i / 2).is_multiple_of(2) {
        ABOVE_SIGN_LIMIT.check(i, 1e-8);
    } else {
        // A millionth below the limit the same arrival needs a radial sign, which
        // the apoapsis does not have.
        let initial = unit_start(0.8, 1.164_514_385_444_1);
        let seconds = f64::from_bits(0x40c9_21ad_1178_2a16);
        refuse(i, initial, 1.0, seconds, Error::OutOfRange);
    }
}

// At the represented inputs alpha is below 2^-8, even though its raw
// binary64 estimate is above it. The center is just before the apoapsis.
const RADIAL_THRESHOLD: [Arc; 3] = [
    Arc {
        position: v(1.0, 0.0, 0.0),
        velocity: v(0.607_178_120_764_328_4, 0.061_395_660_079_110_35, 0.2),
        mu: 0.206_620_905_161_118_33,
        seconds: f64::from_bits(0x40db_a4ec_3a3e_462f),
        final_position: v(
            403.624_290_599_236_8,
            92.393_065_471_529_55,
            300.975_884_459_839_73,
        ),
        final_velocity: v(
            -0.000_251_369_385_240_509_24,
            0.000_094_570_304_364_922_72,
            0.000_308_068_369_142_267_6,
        ),
    },
    Arc {
        position: v(1.0, 0.0, 0.0),
        velocity: v(0.607_178_120_764_328_4, 0.061_395_660_079_110_35, 0.2),
        mu: 0.206_620_905_161_118_33,
        seconds: f64::from_bits(0x40db_a4ec_3a42_77ed),
        final_position: v(
            403.624_290_598_985_45,
            92.393_065_471_624_13,
            300.975_884_460_147_8,
        ),
        final_velocity: v(
            -0.000_251_369_385_862_253,
            0.000_094_570_304_222_600_25,
            0.000_308_068_368_678_643_65,
        ),
    },
    Arc {
        position: v(1.0, 0.0, 0.0),
        velocity: v(0.607_178_120_764_328_4, 0.061_395_660_079_110_35, 0.2),
        mu: 0.206_620_905_161_118_33,
        seconds: f64::from_bits(0x40db_a4ec_3a46_a9ab),
        final_position: v(
            403.624_290_598_734_1,
            92.393_065_471_718_7,
            300.975_884_460_455_9,
        ),
        final_velocity: v(
            -0.000_251_369_386_483_996_75,
            0.000_094_570_304_080_277_76,
            0.000_308_068_368_215_019_7,
        ),
    },
];

// A tangential start in a tilted basis, 1024 representable durations before and
// after half a turn.
const NEAR_ESCAPE_HALF_TURN: [Arc; 2] = [
    Arc {
        position: v(2.0, 1.0, 2.0),
        velocity: v(-1447.0 / 1024.0, -1447.0 / 512.0, 1447.0 / 512.0),
        mu: 27.0,
        seconds: f64::from_bits(0x40d1_0aff_ee7e_4fa4),
        final_position: v(
            -1_252.652_707_149_275_6,
            -626.326_353_574_650_4,
            -1_252.652_707_149_250_3,
        ),
        final_velocity: v(
            0.002_256_149_576_691_45,
            0.004_512_299_153_411_378,
            -0.004_512_299_153_439_856,
        ),
    },
    Arc {
        position: v(2.0, 1.0, 2.0),
        velocity: v(-1447.0 / 1024.0, -1447.0 / 512.0, 1447.0 / 512.0),
        mu: 27.0,
        seconds: f64::from_bits(0x40d1_0aff_ee7e_57a4),
        final_position: v(
            -1_252.652_707_149_258_7,
            -626.326_353_574_616_7,
            -1_252.652_707_149_284,
        ),
        final_velocity: v(
            0.002_256_149_576_729_435_3,
            0.004_512_299_153_430_371,
            -0.004_512_299_153_401_871,
        ),
    },
];

// An oblique start before and after its first and its second apoapsis.
const NEAR_ESCAPE_ARRIVALS: [Arc; 4] = [
    unit_arc(
        v(0.8, 1.165, 0.0),
        21_490.3,
        v(-257.702_550_603_735_9, 672.345_975_762_558, 0.0),
        v(
            -0.001_510_794_650_610_989_3,
            -0.000_579_052_462_261_264_6,
            0.0,
        ),
    ),
    unit_arc(
        v(0.8, 1.165, 0.0),
        21_490.31,
        v(-257.702_565_711_647_94, 672.345_969_971_943_4, 0.0),
        v(
            -0.001_510_787_747_478_579_2,
            -0.000_579_070_472_533_685_7,
            0.0,
        ),
    ),
    unit_arc(
        v(0.8, 1.165, 0.0),
        64_472.18,
        v(-257.702_553_618_740_35, 672.345_974_606_972_8, 0.0),
        v(
            -0.001_510_793_272_992_672_8,
            -0.000_579_056_056_467_541_9,
            0.0,
        ),
    ),
    unit_arc(
        v(0.8, 1.165, 0.0),
        64_472.19,
        v(-257.702_568_726_638_56, 672.345_968_816_322_3, 0.0),
        v(
            -0.001_510_786_369_860_182,
            -0.000_579_074_066_739_932_1,
            0.0,
        ),
    ),
];

// The represented duration ends on the periapsis, which needs no sign.
const NEAR_ESCAPE_PERIAPSIS: Arc = unit_arc(
    v(-0.8, 1.165, 0.0),
    f64::from_bits(0x3fe4_2b8a_47e6_19be),
    v(0.243_104_268_838_462_92, 0.634_259_020_386_163_9, 0.0),
    v(-1.601_510_788_653_709_4, 0.613_840_870_683_284_9, 0.0),
);

const EARTH: f64 = 3.986_004_355_07e14;
const MOON: f64 = 4.902_800_118e12;

// The exact binary64 time of an ordinary apoapsis, along the axes and in the
// basis (2, 1, 2)/3 and (-1, -2, 2)/3, which leaves whole components.
const APSIS_ARRIVALS: [Arc; 2] = [
    Arc {
        position: v(6_771_000.0, 0.0, 0.0),
        velocity: v(100.0, 7_700.0, 0.0),
        mu: EARTH,
        seconds: f64::from_bits(0x409d_3dd3_f89a_ab41),
        final_position: v(-3_322_410.862_051_066_5, 6_073_287.362_820_959, 0.0),
        final_velocity: v(-6_607.257_884_378_332, -3_614.521_107_269_770_3, 0.0),
    },
    Arc {
        position: v(4_514_000.0, 2_257_000.0, 4_514_000.0),
        velocity: v(-2_500.0, -5_100.0, 5_200.0),
        mu: EARTH,
        seconds: f64::from_bits(0x409d_3dd3_f89a_ab41),
        final_position: v(
            -4_239_369.695_641_031,
            -5_156_328.529_230_995,
            1_833_917.667_179_928_6,
        ),
        final_velocity: v(
            -3_199.998_220_495_631,
            207.261_443_387_069_48,
            -6_814.519_327_765_402,
        ),
    },
];

// The first and the second apoapsis of a slow and steep start from the lunar
// surface, on an ellipse with an eccentricity of 0.9991.
const STEEP_LUNAR_ARRIVALS: [Arc; 2] = [
    Arc {
        position: v(1_737_400.0, 0.0, 0.0),
        velocity: v(50.0, 50.0, 0.0),
        mu: MOON,
        seconds: f64::from_bits(0x403e_d45c_bf1a_e36d),
        final_position: v(1_738_169.941_309_967, 1_541.248_954_280_285, 0.0),
        final_velocity: v(-0.044_315_719_463_971_9, 49.977_812_660_236_445, 0.0),
    },
    Arc {
        position: v(1_737_400.0, 0.0, 0.0),
        velocity: v(50.0, 50.0, 0.0),
        mu: MOON,
        seconds: f64::from_bits(0x40a2_36d8_994b_4f07),
        final_position: v(1_738_169.941_309_967, 1_541.248_954_280_291_9, 0.0),
        final_velocity: v(-0.044_315_719_464_191_65, 49.977_812_660_236_445, 0.0),
    },
];

// More than half a period ahead, so a turn is removed before the periapsis.
const PERIAPSIS_ARRIVAL: Arc = Arc {
    position: v(7e6, 0.0, 0.0),
    velocity: v(200.0, 7_500.0, 0.0),
    mu: EARTH,
    seconds: 3_951.123_044_738_137_7,
    final_position: v(-2_818_050.318_348_855_2, -6_100_385.893_176_042, 0.0),
    final_velocity: v(7_092.511_276_389_941, -3_276.358_907_504_729, 0.0),
};

// The time equation cancels 15-fold, and no representable anomaly meets the
// ordinary root tolerance.
const SLOW_LUNAR_FLYBY: Arc = Arc {
    position: v(2e7, 0.0, 0.0),
    velocity: v(-755.0, 235.0, 0.0),
    mu: MOON,
    seconds: 39_915.0,
    final_position: v(1_272_635.533_260_343_1, -19_731_851.080_166_265, 0.0),
    final_velocity: v(285.986_061_434_304_64, -741.008_993_210_362_6, 0.0),
};

// The squares of the speeds are subnormal.
const SUBNORMAL_SQUARES: Arc = Arc {
    position: v(1e10, 0.0, 0.0),
    velocity: v(0.0, 1e-155, 0.0),
    mu: 1e-300,
    seconds: 1e165,
    final_position: v(5_403_023_058.681_398, 8_414_709_848.078_964, 0.0),
    final_velocity: v(-8.414_709_848_078_965e-156, 5.403_023_058_681_398e-156, 0.0),
};

// The circular angular rate is subnormal.
const SUBNORMAL_RATE: Arc = Arc {
    position: v(1e200, 0.0, 0.0),
    velocity: v(0.0, 1e-110, 0.0),
    mu: 1e-20,
    seconds: 6.25e306,
    final_position: v(9.999_998_046_875_063e199, 6.249_999_593_098_966_5e196, 0.0),
    final_velocity: v(-6.249_999_593_098_966e-114, 9.999_998_046_875_063e-111, 0.0),
};

const OUTER_APSIS_NEXT_PERIOD: Arc = unit_arc(
    v(0.0, 0.9, 0.0),
    5.340_156_745_917_032,
    v(0.876_162_564_143_748_5, 0.431_085_321_853_375_56, 0.0),
    v(-0.490_525_316_456_581_3, 0.785_860_711_534_714, 0.0),
);

const TINY_ENERGY_TAIL: Arc = unit_arc(
    v(1.0 / 274_877_906_944.0, 1.0, 1.0),
    1e13,
    v(
        -766_309_429.393_553_6,
        39_148.679_148_418_92,
        39_148.679_148_418_92,
    ),
    v(
        -5.108_729_549_290_363e-5,
        1.304_956_067_947_041_2e-9,
        1.304_956_067_947_041_2e-9,
    ),
);

// A radial speed of 1e-14 moves the apoapsis of this near circle by 1e-6 s.
const SHIFTED_APOAPSIS: Arc = unit_arc(
    v(1e-14, 1.000_000_005, 0.0),
    3.141_591_9,
    v(-1.000_000_019_999_679_5, 8.007_137_115_702_404e-7, 0.0),
    v(-8.007_136_815_523_979e-7, -0.999_999_984_999_679_6, 0.0),
);

const UNRESOLVED_ECCENTRICITY: Arc = unit_arc(
    v(0.0, 1.0 + 4.0 * f64::EPSILON, 0.0),
    2.0,
    v(-0.416_146_836_547_141_5, 0.909_297_426_825_684_8, 0.0),
    v(-0.909_297_426_825_681_7, -0.416_146_836_547_138_35, 0.0),
);

fn whole_period_identity(i: usize) {
    let (s, sign) = signed_scale(i);
    let circle = orbit_state(v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let out = measure_arc(i, circle, TAU).expect("resolved whole period");
    check_identity(
        out,
        orbit_state(circle.position.0 * s, circle.velocity.0 * sign),
    );
}

fn circular_chain(i: usize) {
    // A circle in the basis of the tilted apsis arrival. Every result starts
    // the next step, so rounding makes the orbit pass turning points.
    const STEPS: usize = 2_400;
    const THIRD_OF_SPEED: f64 = 2_557.532_862_606_173;
    let (s, sign) = signed_scale(i);
    let radius = 6_771_000.0 * s;
    let initial = orbit_state(
        v(4_514_000.0, 2_257_000.0, 4_514_000.0) * s,
        v(-1.0, -2.0, 2.0) * (THIRD_OF_SPEED * sign),
    );
    let (mu, step) = (EARTH * s, sign * s / 60.0);
    let out = value(|| {
        let mut state = black_box(initial);
        for _ in 0..STEPS {
            state = kepler::propagate(state, black_box(mu), black_box(step))?;
        }
        Ok::<_, Error>(state)
    })
    .expect("every step of a circular chain");
    let (p, u) = (out.position.0, out.velocity.0);
    // One arc over the exact sum of the represented steps.
    for (actual, expected, quantity) in [
        (
            p,
            v(
                4_407_097.571_318_559,
                2_050_149.352_191_366_3,
                4_713_896.438_254_385,
            ) * s,
            "position",
        ),
        (
            u,
            v(
                -2_786.673_425_200_913_2,
                -5_225.695_904_722_29,
                4_878.044_959_042_753,
            ) * sign,
            "velocity",
        ),
    ] {
        expect_vector(actual, expected, 1e-10 * length(expected), quantity);
    }
    // The drift of each invariant stays within four roundings per step.
    let limit = 4.0 * f64::EPSILON * (STEPS + 2) as f64;
    let energy = |p: Vector3, u: Vector3| u.dot(u) / 2.0 - mu / length(p);
    let before = energy(initial.position.0, initial.velocity.0);
    let h0 = initial.position.0.cross(initial.velocity.0);
    expect_vector(p.cross(u), h0, limit * length(h0), "angular momentum");
    assert!((length(p) / radius - 1.0).abs() <= limit, "radius drift");
    assert!((energy(p, u) / before - 1.0).abs() <= limit, "energy drift");
}

fn unit_start(radial: f64, transverse: f64) -> kepler::InertialState {
    orbit_state(v(1.0, 0.0, 0.0), v(radial, transverse, 0.0))
}

fn refuse(i: usize, initial: kepler::InertialState, mu: f64, seconds: f64, error: Error) {
    assert_eq!(measure_scaled(i, initial, mu, seconds), Err(error));
}

// Refuses the first or second arc in turn, from unit radius with unit mu.
fn refuse_either(i: usize, arcs: [([f64; 2], f64); 2], error: Error) {
    let ([radial, transverse], seconds) = arcs[(i / 2) % 2];
    refuse(i, unit_start(radial, transverse), 1.0, seconds, error);
}

type Case = (&'static str, fn(usize));

const CASES: &[Case] = &[
    ("vector-records", vector_records),
    ("vector-math", vector_math),
    ("direction", |i| direction(scale(i))),
    ("direction-tiny", |i| direction(1e-300 * scale(i))),
    ("direction-zero", |_| {
        assert_eq!(
            value(|| Direction::new(black_box(v(0.0, 0.0, 0.0)))),
            Err(Error::ZeroDirection)
        );
    }),
    ("direction-nonfinite", |i| {
        assert_eq!(
            value(|| Direction::new(black_box(v(scale(i), f64::NAN, 0.0)))),
            Err(Error::NonFinite)
        );
    }),
    ("rotation", rotation),
    ("rotation-zero-axis", |i| {
        assert_eq!(
            value(|| Rotation::from_axis_angle(black_box(v(0.0, 0.0, 0.0)), black_box(i as f64))),
            Err(Error::ZeroDirection)
        );
    }),
    ("rotation-nonfinite", |i| {
        let axis = v(scale(i), 0.0, 0.0);
        assert_eq!(
            value(|| Rotation::from_axis_angle(black_box(axis), black_box(f64::NAN))),
            Err(Error::NonFinite)
        );
    }),
    ("rotate-nonfinite", |i| {
        let input = v(scale(i), f64::INFINITY, 0.0);
        assert_eq!(
            value(|| black_box(Rotation::IDENTITY).rotate(black_box(input))),
            Err(Error::NonFinite)
        );
    }),
    ("rotating-platform", rotating_platform),
    ("frame-apply", frame_apply),
    ("frame-vector", frame_vector),
    ("frame-direction", frame_direction),
    ("frame-inverse", frame_inverse),
    ("frame-compose", frame_compose),
    ("frame-mismatch", |i| frame_error(i, Error::FrameMismatch)),
    ("epoch-mismatch", |i| frame_error(i, Error::EpochMismatch)),
    ("frame-nonfinite", |i| frame_error(i, Error::NonFinite)),
    ("frame-range", |i| frame_error(i, Error::OutOfRange)),
    ("inverse-nonfinite", |i| {
        let mut frame = transform(i);
        frame.origin.0.z = f64::INFINITY;
        assert_eq!(value(|| black_box(frame).inverse()), Err(Error::NonFinite));
    }),
    ("compose-mismatch", |i| {
        let frame = transform(i);
        assert_eq!(
            value(|| black_box(frame).then(black_box(frame))),
            Err(Error::FrameMismatch)
        );
    }),
    ("point-mass", point_mass),
    ("point-mass-scaled", |i| {
        let s = scale(i);
        let distance = 0.5 / s;
        let mu = f64::MAX / (s * s);
        let input = v(distance, distance, distance);
        let out = value(|| gravity::point_mass(black_box(mu), black_box(input))).unwrap();
        let component = -4.0 / (3.0 * 3.0_f64.sqrt());
        near(
            v(out.x / f64::MAX, out.y / f64::MAX, out.z / f64::MAX),
            v(component, component, component),
            1e-12,
        );
    }),
    ("point-mass-invalid-mu", |i| {
        assert_eq!(
            value(|| gravity::point_mass(black_box(-scale(i)), black_box(v(3.0, 4.0, 0.0)))),
            Err(Error::InvalidMu)
        );
    }),
    ("point-mass-singular", |i| {
        assert_eq!(
            value(|| gravity::point_mass(black_box(scale(i)), black_box(v(0.0, 0.0, 0.0)))),
            Err(Error::SingularOrigin)
        );
    }),
    ("point-mass-nonfinite", |i| {
        let input = v(f64::NAN, scale(i), 0.0);
        assert_eq!(
            value(|| gravity::point_mass(black_box(125.0), black_box(input))),
            Err(Error::NonFinite)
        );
    }),
    ("point-mass-range", |i| {
        let input = v(0.5 / scale(i), 0.0, 0.0);
        assert_eq!(
            value(|| gravity::point_mass(black_box(f64::MAX), black_box(input))),
            Err(Error::OutOfRange)
        );
    }),
    ("sphere-center", |i| sphere(i, 0.0, 0.0)),
    ("sphere-inside", |i| sphere(i, 0.5, -0.625)),
    ("sphere-outside", |i| sphere(i, 3.0, -1.25 / 9.0)),
    ("sphere-invalid-radius", |i| {
        assert_eq!(
            value(|| gravity::uniform_sphere(
                black_box(125.0),
                black_box(-scale(i)),
                black_box(v(3.0, 4.0, 0.0))
            )),
            Err(Error::InvalidRadius)
        );
    }),
    ("sphere-nonfinite", |i| {
        assert_eq!(
            value(|| gravity::uniform_sphere(
                black_box(125.0),
                black_box(scale(i)),
                black_box(v(3.0, f64::NAN, 0.0))
            )),
            Err(Error::NonFinite)
        );
    }),
    ("sphere-range", |i| {
        let radius = 0.5 / scale(i);
        let input = v(radius * 0.5, 0.0, 0.0);
        assert_eq!(
            value(|| gravity::uniform_sphere(
                black_box(f64::MAX),
                black_box(radius),
                black_box(input)
            )),
            Err(Error::OutOfRange)
        );
    }),
    ("circular", |i| {
        orbit(i, 1.0, 1.0, FRAC_PI_2, v(0.0, 1.0, 0.0), v(-1.0, 0.0, 0.0))
    }),
    ("elliptic", |i| ellipse(i, 1.0)),
    ("hyperbolic", |i| {
        let root = 3.0_f64.sqrt();
        orbit(
            i,
            1.0,
            root,
            2.0 * root - 2.0_f64.acosh(),
            v(0.0, 3.0, 0.0),
            v(-1.0 / root, 2.0 / root, 0.0),
        );
    }),
    ("parabolic", |i| {
        let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
        orbit(
            i,
            2.0,
            2.0,
            sign * 4.0 / 3.0,
            v(0.0, sign * 2.0, 0.0),
            v(-sign, 1.0, 0.0),
        );
    }),
    ("below-escape", |i| {
        orbit(
            i,
            2.0,
            2.0 * (1.0 - 1.0 / 1_048_576.0),
            4.0 / 3.0,
            v(-0.000_000_762_940_076_779, 1.999_996_948_241_574, 0.0),
            v(-1.000_000_953_675_153, 0.999_996_757_505_157, 0.0),
        );
    }),
    ("above-escape", |i| {
        orbit(
            i,
            2.0,
            2.0 * (1.0 + 1.0 / 1_048_576.0),
            4.0 / 3.0,
            v(0.000_000_762_938_829_472, 2.000_003_051_757_199, 0.0),
            v(-0.999_999_046_326_520, 1.000_003_242_490_509, 0.0),
        );
    }),
    ("long-arc", |i| ellipse(i, 21.0)),
    ("zero-time", |i| {
        orbit(i, 1.0, 1.0, 0.0, v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0))
    }),
    ("orbit-invalid-mu", |i| orbit_error(i, Error::InvalidMu)),
    ("orbit-nonfinite", |i| orbit_error(i, Error::NonFinite)),
    ("orbit-singular", |i| orbit_error(i, Error::SingularOrigin)),
    ("orbit-degenerate", |i| {
        orbit_error(i, Error::DegenerateOrbit)
    }),
    ("orbit-range", |i| orbit_error(i, Error::OutOfRange)),
    ("unresolved-period-return", |i| {
        let initial = orbit_state(v(1.0, 0.0, 0.0), v(0.0, 1.414_213_505_804_552, 0.0));
        let period = 98_174_771_728.397_13;
        let near_period = period + 0.001;
        let elapsed = [period, -period, near_period, -near_period][i % 4];
        assert_eq!(
            value(|| kepler::propagate(black_box(initial), black_box(1.0), black_box(elapsed))),
            Err(Error::OutOfRange),
        );
    }),
    ("elliptic-periapsis-phase-loss", |i| {
        let initial = orbit_state(v(1.0, 0.0, 0.0), v(0.0, 1.0 / 65_536.0, 0.0));
        let seconds = 1.110_720_734_733_548_8;
        let elapsed = if i.is_multiple_of(2) {
            seconds
        } else {
            -seconds
        };
        assert_eq!(
            value(|| kepler::propagate(black_box(initial), black_box(1.0), black_box(elapsed))),
            Err(Error::OutOfRange),
        );
    }),
    ("orbit-subnormal-scale-loss", |i| {
        let initial = orbit_state(v(1e200, 0.0, 0.0), v(0.0, 3e-270, 0.0));
        let seconds = 8e-178;
        let elapsed = if i.is_multiple_of(2) {
            seconds
        } else {
            -seconds
        };
        assert_eq!(
            value(|| kepler::propagate(black_box(initial), black_box(1e308), black_box(elapsed))),
            Err(Error::OutOfRange),
        );
    }),
    ("long-hyperbola-plane-loss", |i| {
        let s = scale(i);
        let initial = orbit_state(v(s, 0.0, 0.0), v(0.0, 3.0_f64.sqrt(), 0.0));
        assert_eq!(
            value(|| kepler::propagate(black_box(initial), black_box(s), black_box(1e18 * s))),
            Err(Error::OutOfRange),
        );
    }),
    ("incoming-flyby", |i| FLYBY.stress(i)),
    ("short-incoming-flyby", |i| SHORT_FLYBY.stress(i)),
    ("flyby-orientation", |i| ORIENTATION_FLYBY.stress(i)),
    ("mirror-flyby-orientation", |i| {
        ORIENTATION_FLYBY.stress(i + 1)
    }),
    ("near-escape-tail", |i| {
        let out = ESCAPE_TAIL.measure(i);
        let speed = length(out.velocity.0);
        let minimum = std::f64::consts::SQRT_2 * ESCAPE_STEP;
        assert!(
            speed >= minimum,
            "speed {speed} below escape-at-infinity limit {minimum}"
        );
        ESCAPE_TAIL.check_stress(i, out);
    }),
    ("short-near-escape", |i| {
        ESCAPE_SHORT.check(i, ESCAPE_SHORT.measure(i), 1e-8, 1e-8)
    }),
    ("fast-transit-unresolved", unresolved_transit),
    ("fast-transit-resolved", resolved_transit),
    ("oblique-exact-parabola", oblique_parabola),
    ("tiny-escape-energy-600", |i| tiny_escape_energy(i, 600)),
    ("tiny-escape-energy-100", |i| tiny_escape_energy(i, 100)),
    ("material-escape-energy-39", |i| {
        long_escape_arc(
            i,
            39,
            v(
                -3.956_265_713_787_918_5e23,
                1_863_815_200_472.119_4,
                1_863_815_200_472.119_4,
            ),
            v(
                -2.892_057_162_352_300_3e-12,
                1.109_697_987_303_040_8e-23,
                1.109_697_987_303_040_8e-23,
            ),
        );
    }),
    ("outbound-adjacent-anomalies", outbound_adjacent_anomalies),
    ("orbit-exhaustion", |i| orbit_error(i, Error::NoConvergence)),
    ("near-apoapsis-resolved", resolved_near_apoapsis),
    ("near-apoapsis-before", immediately_before_apoapsis),
    ("near-apoapsis-after", |i| {
        unresolved_half_period(i, 0x46b1_c583_f01b_1f1c)
    }),
    ("near-apoapsis-later", |i| {
        unresolved_half_period(i, 0x46b3_fe34_6e1c_033a)
    }),
    ("oblique-plane-identity", oblique_plane_identity),
    ("oblique-plane-arc", oblique_plane_arc),
    ("oblique-output-resolved", oblique_output_arc),
    ("oblique-output-lost", |i| {
        unresolved_oblique_output(i, -65_422_950_342_166.04)
    }),
    ("oblique-output-later", |i| {
        unresolved_oblique_output(i, -71_965_245_376_382.66)
    }),
    ("plane-threshold-below", |i| plane_threshold(i, false)),
    ("plane-threshold-above", |i| plane_threshold(i, true)),
    ("folded-outer-apsis", |i| {
        expect_directions(i, &FOLDED_OUTER_APSIS, [Outward, Outward])
    }),
    ("folded-radial-start", |i| {
        expect_directions(i, &FOLDED_RADIAL_START, [Outward, Inward])
    }),
    ("elapsed-turn-cap", elapsed_turn_cap),
    ("short-apsis-neighbors", |i| {
        expect_directions(i, &SHORT_APSIS_NEIGHBORS, [Outward, Inward])
    }),
    ("short-apsis-oblique", |i| {
        expect_directions(i, &DIRECTED_SHORT_APSIS, [Outward, Inward])
    }),
    ("short-apsis-cancelled-start", |i| {
        expect_directions(
            i,
            &CANCELLED_SHORT_APSIS,
            [
                OutwardOrUnresolved,
                OutwardOrUnresolved,
                InwardOrUnresolved,
                Outward,
                Inward,
            ],
        )
    }),
    ("short-apsis-arrival", |i| {
        expect_directions(
            i,
            &SHORT_APSIS_ARRIVALS,
            [InwardOrUnresolved, OutwardOrUnresolved],
        )
    }),
    ("ordinary-apsis-arrival", |i| {
        expect_arcs(i, &APSIS_ARRIVALS, 1e-10)
    }),
    ("steep-lunar-arrival", |i| {
        expect_arcs(i, &STEEP_LUNAR_ARRIVALS, 1e-10)
    }),
    ("elongated-inner-arrival", |i| {
        expect_arc(i, &ELONGATED_INNER_ARRIVAL, 1e-10)
    }),
    ("periapsis-after-half-period", |i| {
        expect_arc(i, &PERIAPSIS_ARRIVAL, 1e-10)
    }),
    ("rounding-limited-root", |i| {
        expect_arc(i, &SLOW_LUNAR_FLYBY, 1e-10)
    }),
    ("circular-chain", circular_chain),
    ("whole-period-identity", whole_period_identity),
    ("subnormal-squares", |i| {
        expect_arc(i, &SUBNORMAL_SQUARES, 1e-8)
    }),
    ("subnormal-rate", |i| expect_arc(i, &SUBNORMAL_RATE, 1e-8)),
    ("outer-apsis-next-period", |i| {
        expect_arc(i, &OUTER_APSIS_NEXT_PERIOD, 1e-8)
    }),
    ("tiny-energy-tail", |i| {
        expect_arc(i, &TINY_ENERGY_TAIL, 1e-8)
    }),
    ("shifted-apoapsis", |i| {
        expect_arc(i, &SHIFTED_APOAPSIS, 1e-8)
    }),
    ("unresolved-eccentricity", |i| {
        expect_arc(i, &UNRESOLVED_ECCENTRICITY, 1e-8)
    }),
    ("short-tangential-arc", |i| {
        expect_arc(i, &SHORT_TANGENTIAL_ARC, 1e-8)
    }),
    ("short-outward-arc", |i| {
        expect_arc(i, &SHORT_OUTWARD_ARC, 1e-8)
    }),
    ("short-outward-cancellation", |i| {
        expect_arc(i, &SHORT_OUTWARD_CANCELLATION, 1e-8)
    }),
    ("short-subnormal-clock", short_subnormal_clock),
    ("short-near-circular", |i| {
        expect_arc(i, &NEAR_CIRCULAR_SHORT_ARC, 1e-10)
    }),
    ("long-outer-arc", |i| {
        expect_arcs(i, &LONG_OUTER_ARCS, 1e-10)
    }),
    ("near-escape-limit", near_escape_limit),
    ("radial-threshold", |i| {
        expect_directions(i, &RADIAL_THRESHOLD, [Outward, OutwardOrUnresolved, Inward])
    }),
    ("near-escape-half-turn", |i| {
        expect_directions(i, &NEAR_ESCAPE_HALF_TURN, [Outward, Inward])
    }),
    ("near-escape-arrival", |i| {
        expect_directions(i, &NEAR_ESCAPE_ARRIVALS, [Outward, Inward, Outward, Inward])
    }),
    ("near-escape-periapsis", |i| {
        expect_arc(i, &NEAR_ESCAPE_PERIAPSIS, 1e-10)
    }),
    // The exact orbit of each refusal below exceeds a documented limit. First
    // the scales: speed, one component, energy and duration.
    ("refuse-speed-scale", |i| {
        let initial = orbit_state(v(1e300, 0.0, 0.0), v(0.0, 1e-10, 0.0));
        refuse(i, initial, 1e-320, 1.0, Error::OutOfRange);
    }),
    ("refuse-velocity-component", |i| {
        refuse(i, unit_start(1e-310, 1.0), 1.0, 1.0, Error::OutOfRange)
    }),
    ("refuse-energy", |i| {
        refuse(i, unit_start(0.0, 1e155), 1.0, 1.0, Error::OutOfRange)
    }),
    ("refuse-duration", |i| {
        let initial = orbit_state(v(1e172, 0.0, 0.0), v(0.0, 1e-140, 0.0));
        refuse(i, initial, 1e-108, 1e-150, Error::OutOfRange);
    }),
    ("refuse-rest", |i| {
        refuse(i, unit_start(0.0, 0.0), 1.0, 1.0, Error::DegenerateOrbit)
    }),
    // 5e-15 turns before half a turn, inside the allowance for the energy.
    ("refuse-elapsed-half-turn", |i| {
        unresolved_half_period(i, 0x46b1_c583_f018_e639)
    }),
    // The energy is -1e-47, below what the paired arithmetic resolves.
    ("refuse-energy-sign", |i| {
        let transverse = f64::EPSILON / 2.0_f64.sqrt();
        let initial = orbit_state(
            v(1.0, 2.0_f64.powi(-26), 0.0),
            v(1.0, 1.0 - f64::EPSILON / 2.0, transverse),
        );
        refuse(i, initial, 1.0, 1e55, Error::OutOfRange);
    }),
    // The next arrivals start near escape and need a radial sign. A tiny radial
    // speed moves the turning point onto the represented duration.
    ("refuse-apoapsis-direction", |i| {
        let [radial, transverse] = [0x3cda_4fc6_3550_49e1, 0x3ff6_9b97_f29e_d60d];
        let initial = unit_start(f64::from_bits(radial), f64::from_bits(transverse));
        let seconds = f64::from_bits(0x40ce_096e_3bf4_b866);
        refuse(i, initial, 1.0, seconds, Error::OutOfRange);
    }),
    // After one period, and from a start whose energy needs refinement.
    ("refuse-near-escape-arrival", |i| {
        let arcs = [
            ([0.8, 1.165], f64::from_bits(0x40ef_7b05_f960_9c70)),
            ([0.0, 1.414_04], f64::from_bits(0x4111_a174_35a3_a4af)),
        ];
        refuse_either(i, arcs, Error::OutOfRange);
    }),
    // The sign is resolved here, but the nearest representable final vectors are
    // exactly perpendicular.
    ("refuse-output-direction", |i| {
        let (speed, time_bits) = if (i / 2).is_multiple_of(2) {
            (370_391.0 / 262_144.0, 0x40cc_0ddb_42c6_8cea)
        } else {
            (370_395.0 / 262_144.0, 0x40cc_8fbe_94a9_9df0)
        };
        let initial = orbit_state(v(2.0, 1.0, 2.0), v(-1.0, -2.0, 2.0) * speed);
        let seconds = f64::from_bits(time_bits);
        refuse(i, initial, 27.0, seconds, Error::OutOfRange);
    }),
    ("refuse-apoapsis-velocity", |i| {
        refuse(i, phase_initial(36), 1.0, 6.047_3e39, Error::OutOfRange)
    }),
    // Rounding any one input moves the exact final velocity by 4e-5.
    ("refuse-folded-velocity", |i| {
        let [radial, transverse] = [0x3ff6_a075_9c13_0163, 0x3e52_9e39_140e_8ffe];
        let initial = unit_start(f64::from_bits(radial), f64::from_bits(transverse));
        let seconds = f64::from_bits(0x415f_26d0_a930_da72);
        refuse(i, initial, 1.0, seconds, Error::OutOfRange);
    }),
    // The radial motion of two short arcs cancels. Rounding one input moves the
    // exact final velocity by more than 1%.
    ("refuse-short-velocity", |i| {
        let (tiny, small) = (2.0_f64.powi(-27), 2.0_f64.powi(-3));
        let transverse = 2.0_f64.powi(-45);
        let arcs = [
            ([tiny, tiny * transverse], tiny),
            (
                [small, small * transverse],
                f64::from_bits(0x3fc0_2b11_fd2c_4af0),
            ),
        ];
        refuse_either(i, arcs, Error::OutOfRange);
    }),
    // One computed period at alpha = 0.002, uncertain by 5e-7.
    ("refuse-whole-period", |i| {
        let initial = unit_start(0.0, f64::from_bits(0x3ff6_9db8_c27d_2778));
        refuse(i, initial, 1.0, 70_248.147_310_407_16, Error::OutOfRange);
    }),
    // Four periods above the limit of 2^20.
    ("refuse-turn-count", |i| {
        let seconds = 1_048_580.0 * TAU * 8.0_f64.sqrt();
        refuse(
            i,
            unit_start(0.0, 1.5_f64.sqrt()),
            1.0,
            seconds,
            Error::OutOfRange,
        );
    }),
    // The search overflows on the way to a root that loses its plane.
    ("refuse-overflowed-trial", |i| {
        let arcs = [([0.0, 3.0_f64.sqrt()], 1e250), ([-2.0, 1.0], 1e250)];
        refuse_either(i, arcs, Error::OutOfRange);
    }),
    ("refuse-inbound-energy", |i| {
        refuse(i, unit_start(-100.0, 0.001), 1.0, 1e301, Error::OutOfRange)
    }),
    // The search cannot represent these three roots. The exponential overflows,
    // then the radius ratio, and the squared anomaly keeps only 11 digits.
    ("refuse-exponential-range", |i| {
        refuse(i, unit_start(-2.0, 1.0), 1.0, 1e307, Error::NoConvergence)
    }),
    ("refuse-radius-range", |i| {
        let initial = orbit_state(v(0.0625, 0.0, 0.0), v(0.0, 1.8, 0.0));
        refuse(i, initial, 0.0625, 1.062_5e307, Error::NoConvergence);
    }),
    ("refuse-underflowing-root", |i| {
        refuse(
            i,
            unit_start(1e154, 1e140),
            1.0,
            5e-157,
            Error::NoConvergence,
        )
    }),
    // The clock is uncertain by five times the limit at a radius of 4.5e-6.
    ("refuse-rounding-limited-root", |i| {
        let arcs = [
            (
                [0xc000_abac_589b_b932, 0x3f68_a4c8_cd19_cd7d].map(f64::from_bits),
                f64::from_bits(0x3fd7_6ef7_f846_7206),
            ),
            (
                [0xc001_669a_3e1f_ed02, 0x3f68_9c62_272a_a429].map(f64::from_bits),
                f64::from_bits(0x3fd6_bbc7_eeaf_9e4d),
            ),
        ];
        refuse_either(i, arcs, Error::OutOfRange);
    }),
    // Plunges that end at a periapsis below 1e-9 of the starting radius.
    ("refuse-vanishing-radius", |i| {
        let arcs = [
            ([-2.2, 1e-9], f64::from_bits(0x3fd6_8ca3_7a93_f6ef)),
            ([-0.55, 1e-9], f64::from_bits(0x3fe7_872f_dc2d_ae79)),
        ];
        refuse_either(i, arcs, Error::OutOfRange);
    }),
    ("refuse-bound-plunge", |i| {
        let seconds = f64::from_bits(0x3fde_5a55_edb9_c3ad);
        refuse(i, unit_start(-1.4, 1e-9), 1.0, seconds, Error::OutOfRange);
    }),
];

// The parent starts a measured child with this option and one exact case name.
// Filters are positional arguments, so no filter can start a child.
const MEASURE: &str = "--measure-case";

// Adds two cases that allocate on purpose, one only in the first window and one
// only in the last. Nothing but the checks of the runner uses this option.
const WITH_CONTROLS: &str = "--with-allocating-controls";
const CONTROLS: [Case; 2] = [
    ("control-first-window", |i| allocate_if(i == 0)),
    ("control-last-window", |i| allocate_if(i == REPEATS)),
];

fn allocate_if(condition: bool) {
    value(|| black_box(condition).then(|| *black_box(Box::new(black_box(1_u64)))));
}

// Marks a run started by `check_runner`, which must not check itself again.
const NESTED: &str = "ALLOCATIONS_NESTED_RUN";

fn run_child(name: &str) {
    let (_, run) = CASES
        .iter()
        .chain(&CONTROLS)
        .find(|(case, _)| *case == name)
        .expect("unknown case");
    for i in 0..=REPEATS {
        let before = WINDOWS.load(Relaxed);
        run(i);
        assert!(
            WINDOWS.load(Relaxed) > before,
            "no measured window for {name} input {i}"
        );
    }
    prove_observer();
    let windows = WINDOWS.load(Relaxed);
    let counts = MEASURED_COUNTS.each_ref().map(|count| count.load(Relaxed));
    println!(
        "{name} windows={windows} first=1 repeats={REPEATS} [alloc, alloc_zeroed, realloc, dealloc]={counts:?}"
    );
}

fn measure_in_child(executable: &Path, name: &str) -> String {
    let output = Command::new(executable)
        .args([MEASURE, name])
        .output()
        .expect("spawn allocation test");
    assert!(
        output.status.success(),
        "{name} failed: {}\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    let report = String::from_utf8_lossy(&output.stdout);
    let report = report.trim_end();
    assert!(
        report.starts_with(&format!("{name} windows=")),
        "missing measurement report for {name}"
    );
    report.to_owned()
}

// Cargo forwards the same arguments to every test target, so they follow
// libtest here. Cases run one at a time, stop at the first failure and always
// print their reports. The options for threads, color and output change nothing.
#[derive(Default)]
struct Options {
    filters: Vec<String>,
    skips: Vec<String>,
    exact: bool,
    ignored: bool,
    list: bool,
    quiet: bool,
    controls: bool,
}

impl Options {
    fn parse(mut args: impl Iterator<Item = String>) -> Result<Self, String> {
        let mut options = Self::default();
        while let Some(arg) = args.next() {
            let (name, inline) = match arg.split_once('=') {
                Some((name, value)) => (name, Some(value.to_owned())),
                None => (arg.as_str(), None),
            };
            match (name, &inline) {
                ("--", None) => options.filters.extend(args.by_ref()),
                ("--exact", None) => options.exact = true,
                ("--ignored", None) => options.ignored = true,
                ("--list", None) => options.list = true,
                ("-q" | "--quiet", None) => options.quiet = true,
                (WITH_CONTROLS, None) => options.controls = true,
                (
                    "--nocapture" | "--no-capture" | "--show-output" | "--include-ignored"
                    | "--fail-fast",
                    None,
                ) => {}
                ("--color" | "--test-threads" | "--skip", _) => {
                    let value = inline
                        .or_else(|| args.next())
                        .ok_or_else(|| format!("missing value for {name}"))?;
                    if name == "--skip" {
                        options.skips.push(value);
                    }
                }
                _ if arg.starts_with('-') => return Err(format!("unsupported option {arg}")),
                _ => options.filters.push(arg),
            }
        }
        Ok(options)
    }

    fn selects(&self, name: &str) -> bool {
        let matches = |pattern: &String| {
            if self.exact {
                name == pattern
            } else {
                name.contains(pattern.as_str())
            }
        };
        // No case is marked as ignored, so `--ignored` selects none.
        !self.ignored
            && (self.filters.is_empty() || self.filters.iter().any(matches))
            && !self.skips.iter().any(matches)
    }
}

fn count(number: usize, noun: &str) -> String {
    let plural = if number == 1 { "" } else { "s" };
    format!("{number} {noun}{plural}")
}

fn summary(selected: usize, filtered_out: usize) -> String {
    let mut line = if selected == 0 {
        "0 cases selected".to_owned()
    } else {
        format!(
            "{} passed, all four counters proved in each child",
            count(selected, "case")
        )
    };
    if filtered_out > 0 {
        line += &format!(", {filtered_out} filtered out");
    }
    line
}

// Starts this executable with the arguments that Cargo would forward and checks
// the exit code, the measured cases and the output of every run.
fn check_runner(executable: &Path) {
    let invoke = |args: &[&str]| {
        let output = Command::new(executable)
            .args(args)
            .env(NESTED, "1")
            .output()
            .expect("spawn allocation runner");
        let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
        (
            output.status.code(),
            text(&output.stdout),
            text(&output.stderr),
        )
    };
    let mut checks = 0;

    // The wording of the last line is part of the output.
    assert_eq!(
        summary(2, 0),
        "2 cases passed, all four counters proved in each child"
    );
    assert_eq!(summary(0, 3), "0 cases selected, 3 filtered out");

    let all: Vec<_> = CASES.iter().map(|(name, _)| *name).collect();
    let both = ["plane-threshold-below", "plane-threshold-above"];
    let above = &both[1..];
    let selections: &[(&[&str], &[&str])] = &[
        (&[], &all),
        // Read as a filter, this option alone would skip every measurement.
        (&["--nocapture"], &all),
        (&["plane-threshold"], &both),
        (&["threshold-above", "threshold-below"], &both),
        (&["plane-threshold", "--skip", "below"], above),
        (&["--exact", "plane-threshold-above"], above),
        (&["--exact", "plane-threshold"], &[]),
        (&["no-such-case"], &[]),
        (&["--ignored"], &[]),
        // Neither the controls nor the child option are reachable by a filter.
        (&["control-"], &[]),
        (&["--", MEASURE], &[]),
    ];
    for &(args, expected) in selections {
        let (code, stdout, stderr) = invoke(args);
        assert_eq!(code, Some(0), "{args:?}\n{stderr}");
        let lines: Vec<_> = stdout.lines().collect();
        let (last, reports) = lines.split_last().expect("runner summary");
        assert_eq!(
            *last,
            summary(expected.len(), all.len() - expected.len()),
            "{args:?}"
        );
        assert_eq!(reports.len(), expected.len(), "{args:?}\n{stdout}");
        for (report, name) in reports.iter().zip(expected) {
            assert!(
                report.starts_with(&format!("{name} windows="))
                    && report.ends_with("=[0, 0, 0, 0]"),
                "{args:?}: expected {name}, got {report}"
            );
        }
        checks += 1;
    }

    let list = |names: &[&str]| {
        let lines: String = names.iter().map(|name| format!("{name}: test\n")).collect();
        format!("{lines}\n{} tests, 0 benchmarks\n", names.len())
    };
    let outputs: &[(&[&str], String)] = &[
        (&["--list", "plane-threshold"], list(&both)),
        // These options neither select cases nor leave their values as filters.
        (
            &[
                "--list",
                "--no-capture",
                "--show-output",
                "--include-ignored",
                "--fail-fast",
                "--color",
                "never",
                "--test-threads=1",
            ],
            list(&all),
        ),
        (
            &["--quiet", "plane-threshold"],
            summary(both.len(), all.len() - both.len()) + "\n",
        ),
    ];
    for (args, expected) in outputs {
        let (code, stdout, stderr) = invoke(args);
        assert_eq!(code, Some(0), "{args:?}\n{stderr}");
        assert_eq!(stdout, *expected, "{args:?}");
        checks += 1;
    }

    let failures: &[(&[&str], &str)] = &[
        // A child needs one exact, known name and nothing else.
        (&[MEASURE, "plane-threshold"], "unknown case"),
        (&[MEASURE], "unsupported option"),
        (&[MEASURE, both[0], "--nocapture"], "unsupported option"),
        // One allocation and its release fail the run, also after a passing
        // case. The first and the last window are each enough on their own.
        (&[WITH_CONTROLS, both[0], "control-first"], "[1, 0, 0, 1]"),
        (&[WITH_CONTROLS, both[0], "control-last"], "[1, 0, 0, 1]"),
        (
            &[WITH_CONTROLS, "--nocapture", "control-first"],
            "[1, 0, 0, 1]",
        ),
        (
            &[WITH_CONTROLS, "--nocapture", "control-last"],
            "[1, 0, 0, 1]",
        ),
    ];
    for &(args, message) in failures {
        let (code, stdout, stderr) = invoke(args);
        assert_eq!(code, Some(101), "{args:?}\n{stdout}{stderr}");
        assert!(
            stderr.contains(message) && !stdout.contains(" passed"),
            "{args:?}: expected {message}\n{stdout}{stderr}"
        );
        checks += 1;
    }
    eprintln!("{checks} runner checks passed");
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if let [option, name] = args.as_slice()
        && option == MEASURE
    {
        return run_child(name);
    }

    assert_eq!(CASES.len(), EXPECTED_CASES, "allocation case missing");
    for (i, (name, _)) in CASES.iter().enumerate() {
        assert!(
            CASES[..i]
                .iter()
                .chain(&CONTROLS)
                .all(|(other, _)| other != name),
            "duplicate allocation case {name}"
        );
    }
    let check_itself = args.is_empty() && std::env::var_os(NESTED).is_none();
    let options = Options::parse(args.into_iter()).unwrap_or_else(|error| panic!("{error}"));
    let (selected, filtered_out): (Vec<_>, Vec<_>) = CASES
        .iter()
        .chain(CONTROLS.iter().filter(|_| options.controls))
        .map(|(name, _)| *name)
        .partition(|name| options.selects(name));

    if options.list {
        for name in &selected {
            println!("{name}: test");
        }
        if !options.quiet {
            let gap = if selected.is_empty() { "" } else { "\n" };
            println!("{gap}{}, 0 benchmarks", count(selected.len(), "test"));
        }
        return;
    }

    let executable = std::env::current_exe().expect("resolve test executable");
    for name in &selected {
        let report = measure_in_child(&executable, name);
        if !options.quiet {
            println!("{report}");
        }
    }
    if check_itself {
        check_runner(&executable);
    }
    println!("{}", summary(selected.len(), filtered_out.len()));
}
