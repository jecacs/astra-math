use astra_math::Error;
use astra_math::frames::{Epoch, FrameId, State, Transform};
use astra_math::geometry::{AngularVelocity, Direction, Point3, Rotation, Vector3, Velocity};
use astra_math::{gravity, kepler};
use std::alloc::{GlobalAlloc, Layout, System, alloc, alloc_zeroed, dealloc, realloc};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::hint::black_box;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

const REPEATS: usize = 16;
const EXPECTED_CASES: usize = 76;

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

fn measure_arc(
    i: usize,
    initial: kepler::InertialState,
    seconds: f64,
) -> Result<kepler::InertialState, Error> {
    let (s, sign) = signed_scale(i);
    let scaled = orbit_state(initial.position.0 * s, initial.velocity.0 * sign);
    value(|| {
        kepler::propagate(
            black_box(scaled),
            black_box(s),
            black_box(seconds * s * sign),
        )
    })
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

fn expect_oblique_plane(initial: kepler::InertialState, out: kepler::InertialState, i: usize) {
    fn determinant(a: f64, b: f64, c: f64, d: f64) -> f64 {
        let rounded = c * d;
        a.mul_add(b, -rounded) + (-c).mul_add(d, rounded)
    }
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
];

fn main() {
    let mut args = std::env::args().skip(1);
    if let Some(name) = args.next() {
        assert!(args.next().is_none(), "expected one case name");
        let (_, run) = CASES
            .iter()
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
        return;
    }

    assert_eq!(CASES.len(), EXPECTED_CASES, "allocation case missing");
    for (i, (name, _)) in CASES.iter().enumerate() {
        assert!(
            CASES[..i].iter().all(|(other, _)| other != name),
            "duplicate allocation case {name}"
        );
    }
    let executable = std::env::current_exe().expect("resolve test executable");
    for (name, _) in CASES {
        let output = Command::new(&executable)
            .arg(name)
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
        println!("{report}");
    }
    println!(
        "{} cases passed, all four counters proved in each child",
        CASES.len()
    );
}
