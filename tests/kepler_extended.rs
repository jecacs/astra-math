//! Extended qualification of two-body propagation. Not part of the default run.
//!
//! ```sh
//! cargo test --locked --release --test kepler_extended -- --ignored --nocapture
//! ```
//!
//! Every population is fixed by a printed seed and is independent of the
//! number of threads. Accuracy is judged against the separate classical
//! solution of `kepler_oracle.rs` and scaled by the sensitivity of the exact
//! endpoint to one rounding of each input. A refusal must follow from a
//! documented limit that this file evaluates from the reference orbit.

#[path = "kepler_oracle.rs"]
mod oracle;

use astra_math::Error;
use astra_math::geometry::Vector3;
use astra_math::kepler::{InertialState, propagate};
use oracle::{Conic, Random, Reference, conditioning, reference, returned_radial_product, state};
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use std::sync::atomic::{AtomicUsize, Ordering};

const EARTH: f64 = 3.986_004_355_07e14;
const MOON: f64 = 4.902_800_118e12;
const SUN: f64 = 1.327_124_400_412_794_2e20;
const AU: f64 = 149_597_870_700.0;

/// Allowed error in units of the change from one rounding of each input.
const CONDITIONED: f64 = 32.0;
/// The library's allowance for time and energy rounding.
const GUARD: f64 = 64.0 * f64::EPSILON;
/// The library's limit on an estimated phase or time uncertainty.
const PHASE_LIMIT: f64 = 1e-7;
/// Largest ratio of the starting radius to the semi-major axis for which a
/// distant apoapsis needs a certified radial sign.
const NEAR_ESCAPE: f64 = 1.0 / 256.0;

/// Runs fixed chunks of work on all cores and returns them in order.
fn parallel<T: Send>(chunks: usize, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    let next = AtomicUsize::new(0);
    let mut results: Vec<(usize, T)> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads.min(chunks))
            .map(|_| {
                scope.spawn(|| {
                    let mut done = Vec::new();
                    loop {
                        let chunk = next.fetch_add(1, Ordering::Relaxed);
                        if chunk >= chunks {
                            return done;
                        }
                        done.push((chunk, work(chunk)));
                    }
                })
            })
            .collect();
        workers
            .into_iter()
            .flat_map(|worker| worker.join().expect("worker finished"))
            .collect()
    });
    results.sort_by_key(|(chunk, _)| *chunk);
    results.into_iter().map(|(_, result)| result).collect()
}

fn case(initial: InertialState, mu: f64, seconds: f64) -> String {
    let (p, v) = (initial.position.0, initial.velocity.0);
    format!(
        "mu {mu:e} r ({:e}, {:e}, {:e}) v ({:e}, {:e}, {:e}) t {seconds:e} ({:016x})",
        p.x,
        p.y,
        p.z,
        v.x,
        v.y,
        v.z,
        seconds.to_bits()
    )
}

/// The accuracy that the documented limits imply for one endpoint.
struct Budget {
    /// The limit behind the bound. Empty for a fixed budget.
    class: &'static str,
    position: f64,
    velocity: f64,
    /// Allowed error in units of the change from one rounding of each input.
    conditioned: f64,
}

fn fixed(position: f64, velocity: f64) -> Budget {
    Budget {
        class: "",
        position,
        velocity,
        conditioned: CONDITIONED,
    }
}

/// Endpoints that share one bound.
#[derive(Clone, Copy, Default)]
struct Class {
    count: usize,
    /// Largest velocity error, relative, over conditioning and over its bound.
    worst: [f64; 3],
}

/// Outcomes of one population.
#[derive(Default)]
struct Summary {
    computed: usize,
    classes: BTreeMap<&'static str, Class>,
    refused: BTreeMap<&'static str, usize>,
    /// Absolute and relative errors, position and velocity separately.
    worst: [f64; 4],
    /// Largest ratios of the errors to the conditioning of the endpoint.
    ratios: [f64; 2],
    /// Smallest and largest relative conditioning, position and velocity.
    conditioning: [[f64; 2]; 2],
    first_failure: Option<String>,
}

impl Summary {
    fn new() -> Self {
        Self {
            conditioning: [[f64::INFINITY, 0.0]; 2],
            ..Self::default()
        }
    }

    fn fail(&mut self, reason: impl Into<String>) {
        self.first_failure.get_or_insert(reason.into());
    }

    /// Compares one call with the reference. `explain` names the documented
    /// limit behind a refusal, or returns `None` if there is none.
    fn check(
        &mut self,
        initial: InertialState,
        mu: f64,
        seconds: f64,
        budget: impl Fn(&Reference) -> Budget,
        explain: impl Fn(&Reference) -> Option<&'static str>,
    ) {
        let expected = reference(initial, mu, seconds);
        let actual = match propagate(initial, mu, seconds) {
            Ok(actual) => actual,
            Err(error) => {
                match (error, explain(&expected)) {
                    (Error::OutOfRange, Some(limit)) => {
                        *self.refused.entry(limit).or_default() += 1
                    }
                    _ => self.fail(format!(
                        "unexplained {error:?}: {}",
                        case(initial, mu, seconds)
                    )),
                }
                return;
            }
        };
        self.computed += 1;
        let (position, velocity) = expected.errors(actual);
        let sizes = (expected.radius(), expected.speed());
        for (worst, value) in
            self.worst
                .iter_mut()
                .zip([position, velocity, position / sizes.0, velocity / sizes.1])
        {
            *worst = worst.max(value);
        }
        let scales = conditioning(initial, mu, seconds);
        let relative = [scales.0 / sizes.0, scales.1 / sizes.1];
        for (range, value) in self.conditioning.iter_mut().zip(relative) {
            *range = [range[0].min(value), range[1].max(value)];
        }
        self.ratios[0] = self.ratios[0].max(position / scales.0);
        self.ratios[1] = self.ratios[1].max(velocity / scales.1);
        let budget = budget(&expected);
        if !budget.class.is_empty() {
            let class = self.classes.entry(budget.class).or_default();
            class.count += 1;
            let shares = [
                velocity / sizes.1,
                velocity / scales.1,
                velocity / budget.velocity,
            ];
            for (worst, value) in class.worst.iter_mut().zip(shares) {
                *worst = worst.max(value);
            }
        }
        if position > budget.position
            || velocity > budget.velocity
            || position > budget.conditioned * scales.0
            || velocity > budget.conditioned * scales.1
        {
            self.fail(format!(
                "errors {position:e} m, {velocity:e} m/s, bounds {:e} m, {:e} m/s, conditioning {:e} m, {:e} m/s: {}",
                budget.position,
                budget.velocity,
                scales.0,
                scales.1,
                case(initial, mu, seconds)
            ));
        }
        let momentum = |s: InertialState| s.position.0.cross(s.velocity.0);
        if momentum(initial).dot(momentum(actual)) <= 0.0 {
            self.fail(format!("plane reversed: {}", case(initial, mu, seconds)));
        }
    }

    fn merge(parts: Vec<Self>) -> Self {
        let mut total = Self::new();
        for part in parts {
            total.computed += part.computed;
            for (limit, count) in part.refused {
                *total.refused.entry(limit).or_default() += count;
            }
            for (name, class) in part.classes {
                let sum = total.classes.entry(name).or_default();
                sum.count += class.count;
                for (a, b) in sum.worst.iter_mut().zip(class.worst) {
                    *a = a.max(b);
                }
            }
            for (a, b) in total.worst.iter_mut().zip(part.worst) {
                *a = a.max(b);
            }
            for (a, b) in total.ratios.iter_mut().zip(part.ratios) {
                *a = a.max(b);
            }
            for (a, b) in total.conditioning.iter_mut().zip(part.conditioning) {
                *a = [a[0].min(b[0]), a[1].max(b[1])];
            }
            if total.first_failure.is_none() {
                total.first_failure = part.first_failure;
            }
        }
        total
    }

    fn report(&self, name: &str, seed: u64) {
        let refused: usize = self.refused.values().sum();
        println!("{name}");
        println!(
            "  seed {seed}, calls {}, computed {}, refused {refused}",
            self.computed + refused,
            self.computed
        );
        for (limit, count) in &self.refused {
            println!("    {count} by {limit}");
        }
        println!(
            "  worst position error {:.2e} m ({:.1e} relative, {:.2} x conditioning)",
            self.worst[0], self.worst[2], self.ratios[0]
        );
        println!(
            "  worst velocity error {:.2e} m/s ({:.1e} relative, {:.2} x conditioning)",
            self.worst[1], self.worst[3], self.ratios[1]
        );
        for (name, class) in &self.classes {
            println!(
                "    {} bounded by {name}: worst velocity error {:.1e} relative, {:.2} x conditioning, {:.2} of the bound",
                class.count, class.worst[0], class.worst[1], class.worst[2]
            );
        }
        println!(
            "  relative conditioning, position {:.1e} to {:.1e}, velocity {:.1e} to {:.1e}",
            self.conditioning[0][0],
            self.conditioning[0][1],
            self.conditioning[1][0],
            self.conditioning[1][1]
        );
        println!(
            "  first failure: {}",
            self.first_failure.as_deref().unwrap_or("none")
        );
    }

    fn assert_clean(&self) {
        if let Some(failure) = &self.first_failure {
            panic!("{failure}");
        }
    }
}

fn resolved(expected: &Reference) -> Budget {
    fixed(1e-8 * expected.radius(), 1e-8 * expected.speed())
}

fn never(_: &Reference) -> Option<&'static str> {
    None
}

struct Drift {
    radius: f64,
    energy: f64,
    phase: f64,
    direction: f64,
}

/// One million steps, each starting from the previous result.
fn chain(mu: f64, radius: f64, step: f64, (a, b): (Vector3, Vector3)) -> Result<Drift, String> {
    const STEPS: u32 = 1_000_000;
    let speed = (mu / radius).sqrt();
    let initial = state(a * radius, b * speed);
    let energy = |s: InertialState| 0.5 * s.velocity.0.dot(s.velocity.0) - mu / s.position.0.norm();
    let normal = |s: InertialState| {
        let h = s.position.0.cross(s.velocity.0);
        h * h.norm().recip()
    };
    let (r0, e0, h0) = (initial.position.0.norm(), energy(initial), normal(initial));
    let mut drift = Drift {
        radius: 0.0,
        energy: 0.0,
        phase: 0.0,
        direction: 0.0,
    };
    let mut current = initial;
    for index in 1..=STEPS {
        current = propagate(current, mu, step)
            .map_err(|error| format!("step {index}: {error:?} at {}", case(current, mu, step)))?;
        let p = current.position.0;
        drift.radius = drift.radius.max((p.norm() / r0 - 1.0).abs());
        drift.energy = drift.energy.max((energy(current) / e0 - 1.0).abs());
        drift.direction = drift.direction.max((normal(current) - h0).norm());
        if index % 100 == 0 {
            let expected = speed / radius * (step * f64::from(index));
            let difference = p.dot(b).atan2(p.dot(a)) - expected;
            let wrapped = difference - TAU * (difference / TAU).round();
            drift.phase = drift.phase.max(wrapped.abs());
        }
    }
    Ok(drift)
}

#[test]
#[ignore = "extended qualification"]
fn circular_chains_complete_one_million_steps() {
    let third = 1.0 / 3.0;
    let bases = [
        (
            "(2, 1, 2)/3",
            Vector3::new(2.0, 1.0, 2.0) * third,
            Vector3::new(-1.0, -2.0, 2.0) * third,
        ),
        (
            "(3, 4, 0)/5",
            Vector3::new(3.0, 4.0, 0.0) * 0.2,
            Vector3::new(-4.0, 3.0, 0.0) * 0.2,
        ),
        (
            "(3, 0, 4)/5",
            Vector3::new(0.6, 0.0, 0.8),
            Vector3::new(0.0, 1.0, 0.0),
        ),
        (
            "(1, 0, 0)",
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 0.0),
        ),
    ];
    let orbits = [
        ("Earth, 1/60 s", EARTH, 6_771_000.0, 1.0 / 60.0),
        ("Earth, 1 s", EARTH, 6_771_000.0, 1.0),
        ("Moon, 1/60 s", MOON, 1_937_400.0, 1.0 / 60.0),
        ("Moon, 1 s", MOON, 1_937_400.0, 1.0),
    ];
    let results = parallel(16, |index| {
        let (_, mu, radius, step) = orbits[index / 4];
        let (_, a, b) = bases[index % 4];
        chain(mu, radius, step, (a, b))
    });
    println!("circular chains, 1000000 steps each, every result fed back");
    let mut failures = Vec::new();
    for (index, result) in results.into_iter().enumerate() {
        let (orbit, mu, radius, step) = orbits[index / 4];
        let label = format!("{orbit}, along {}", bases[index % 4].0);
        let drift = match result {
            Ok(drift) => drift,
            Err(failure) => {
                println!("  {label}: {failure}");
                failures.push(failure);
                continue;
            }
        };
        let angle = (mu / radius).sqrt() / radius * step * 1e6;
        println!(
            "  {label}: {:.1} turns, relative drift of radius {:.1e}, energy {:.1e}, normal {:.1e} rad, phase {:.1e} rad ({:.1e} m)",
            angle / TAU,
            drift.radius,
            drift.energy,
            drift.direction,
            drift.phase,
            drift.phase * radius
        );
        // If every step added 8ε in the same direction, the invariants would
        // drift by 8ε per step. The mean motion follows the energy with a
        // factor 3/2, and the phase also takes one rounding per step. These
        // bounds are deliberately loose. They are not an accuracy guarantee.
        let steady = 8.0 * f64::EPSILON * 1e6;
        if drift.radius > steady
            || drift.energy > steady
            || drift.direction > steady
            || drift.phase > steady * (1.0 + 1.5 * angle)
        {
            failures.push(format!("{label}: drift beyond its bound"));
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// A bound state at an eccentric anomaly in the basis of its apsides.
fn ellipse_at(
    mu: f64,
    periapsis: f64,
    e: f64,
    anomaly: f64,
    (p, q): (Vector3, Vector3),
) -> InertialState {
    let a = periapsis / (1.0 - e);
    let minor = ((1.0 - e) * (1.0 + e)).sqrt();
    let (sine, cosine) = anomaly.sin_cos();
    let speed = (mu / a).sqrt() / (1.0 - e * cosine);
    state(
        p * (a * (cosine - e)) + q * (a * minor * sine),
        p * (-speed * sine) + q * (speed * minor * cosine),
    )
}

#[test]
#[ignore = "extended qualification"]
fn transfers_and_apsides_compute_in_every_sampled_basis() {
    const SEED: u64 = 2_026;
    const CHUNKS: usize = 64;
    const BASES: usize = 40;
    let transfers = [
        (
            "lunar 1837.4 to 1937.4 km",
            MOON,
            1_837_400.0,
            1_937_400.0,
            [1e-3, 1e-6],
        ),
        (
            "Earth 6771 to 384400 km",
            EARTH,
            6_771_000.0,
            384_400_000.0,
            [1e-2, 1e-5],
        ),
        ("solar 1 to 1.524 au", SUN, AU, 1.524 * AU, [1.0, 1e-5]),
    ];
    for (index, (name, mu, start, end, budget)) in transfers.into_iter().enumerate() {
        let a = 0.5 * (start + end);
        let speed = (mu * (2.0 / start - 1.0 / a)).sqrt();
        let half = PI * (a * a * a / mu).sqrt();
        let summary = Summary::merge(parallel(CHUNKS, |chunk| {
            let mut random = Random(SEED + (index * CHUNKS + chunk) as u64 * 1_000_003);
            let mut summary = Summary::new();
            for _ in 0..BASES {
                let (p, q) = random.basis();
                let initial = state(p * start, q * speed);
                for seconds in [half, -half, half.next_up(), half.next_down(), half + 1e-6] {
                    summary.check(initial, mu, seconds, |_| fixed(budget[0], budget[1]), never);
                }
            }
            summary
        }));
        summary.report(&format!("{name}, {} bases", CHUNKS * BASES), SEED);
        summary.assert_clean();
    }
    let summary = Summary::merge(parallel(CHUNKS, |chunk| {
        let mut random = Random(SEED ^ ((chunk as u64 + 1) << 32));
        let mut summary = Summary::new();
        for _ in 0..BASES {
            let basis = random.basis();
            for (mu, periapsis) in [(EARTH, 7e6), (MOON, 2e6), (SUN, 5e10)] {
                for e in [1e-9, 1e-3, 0.0167, 0.2, 0.7, 0.9, 0.97, 0.995] {
                    let initial = ellipse_at(mu, periapsis, e, random.uniform(-3.0, 3.0), basis);
                    let conic = Conic::new(initial, mu);
                    for half_turn in [-1, 0, 1, 2] {
                        let seconds = conic.time_to_half_turn(half_turn).value();
                        summary.check(initial, mu, seconds, resolved, never);
                    }
                }
                // These starts are outside the near-escape range although
                // their orbits are nearly parabolic.
                for e in [0.997, 0.999, 0.9999, 0.99999] {
                    let anomaly = random.sign() * random.uniform(0.1, 3.0);
                    let initial = ellipse_at(mu, periapsis, e, anomaly, basis);
                    let conic = Conic::new(initial, mu);
                    for half_turn in [-1, 1] {
                        let seconds = conic.time_to_half_turn(half_turn).value();
                        summary.check(initial, mu, seconds, resolved, never);
                    }
                }
            }
        }
        summary
    }));
    summary.report(
        &format!(
            "arrivals at both apsides, 12 eccentricities, 3 bodies, {} bases",
            CHUNKS * BASES
        ),
        SEED,
    );
    summary.assert_clean();
}

#[test]
#[ignore = "extended qualification"]
fn slow_and_steep_starts_compute_around_their_first_apoapsis() {
    const SEED: u64 = 83;
    for (index, (name, low, high)) in [
        ("starts at 1% to 6.25% of the circular speed", 0.01, 0.0625),
        ("starts at 6.25% to 30% of the circular speed", 0.0625, 0.3),
        ("starts at 30% to 140% of the circular speed", 0.3, 1.4),
    ]
    .into_iter()
    .enumerate()
    {
        let summary = Summary::merge(parallel(256, |chunk| {
            let mut random = Random(SEED ^ ((index as u64 * 1_000 + chunk as u64 + 1) << 32));
            let mut summary = Summary::new();
            for _ in 0..120 {
                let (mu, surface) =
                    [(EARTH, 6.371e6), (MOON, 1.737_4e6)][(random.bits() % 2) as usize];
                let radius = random.log_uniform(surface, 5e8);
                let speed = random.uniform(low, high) * (mu / radius).sqrt();
                let vertical = random.uniform(-1.0, 1.0);
                let (a, b) = random.basis();
                let velocity = (a * vertical + b * (1.0 - vertical * vertical).sqrt()) * speed;
                let initial = state(a * radius, velocity);
                let apoapsis = Conic::new(initial, mu).time_to_half_turn(1).value();
                let near = random.log_uniform(1e-12, 1e-6);
                for seconds in [
                    apoapsis,
                    apoapsis.next_up(),
                    apoapsis.next_down(),
                    apoapsis + near,
                    apoapsis - near,
                    apoapsis + 1e-6,
                    apoapsis - 1e-6,
                ] {
                    for sign in [1.0, -1.0] {
                        let initial = state(a * radius, velocity * sign);
                        summary.check(initial, mu, seconds * sign, |_| fixed(1e-3, 1e-6), never);
                    }
                }
            }
            summary
        }));
        summary.report(
            &format!("{name}, any direction, surface to 500000 km"),
            SEED,
        );
        summary.assert_clean();
        assert!(summary.computed >= 400_000 && summary.refused.is_empty());
    }
}

/// The limits that apply to an arc with no removed period, evaluated from the
/// reference orbit in units of the starting radius and circular speed.
fn unbound_limit(
    initial: InertialState,
    mu: f64,
    seconds: f64,
    end: &Reference,
) -> Option<&'static str> {
    let start = initial.position.0.norm();
    let circular = (mu / start).sqrt();
    let elapsed = seconds.abs() * circular / start;
    let radius = end.radius() / start;
    let crossing = radius / (end.speed() / circular);
    if radius < 1.0 && GUARD * elapsed > PHASE_LIMIT * radius * radius.sqrt() {
        Some("the local orbital time scale")
    } else if GUARD * elapsed > PHASE_LIMIT * crossing {
        Some("the local crossing time")
    } else if 14.0 * f64::EPSILON * 23.0 * elapsed > PHASE_LIMIT * crossing {
        // A root limited by the rounding of its time equation carries up to
        // 14ε of the summed terms. Near kx = 2 and below, where this happens,
        // they are at most 23 times the duration.
        Some("the local crossing time, with a rounding-limited root")
    } else {
        None
    }
}

struct Flybys {
    name: &'static str,
    chunks: usize,
    per_chunk: usize,
    /// Ranges of e - 1, starting over periapsis radius, and duration over the
    /// time to fall to periapsis.
    excess: (f64, f64),
    start: (f64, f64),
    duration: (f64, f64),
}

impl Flybys {
    fn run(&self, seed: u64) -> Summary {
        let summary = Summary::merge(parallel(self.chunks, |chunk| {
            let mut random = Random(seed ^ ((chunk as u64 + 1) << 40));
            let mut summary = Summary::new();
            for _ in 0..self.per_chunk {
                let (mu, body) =
                    [(EARTH, 6.5e6), (MOON, 1.75e6), (SUN, 7e9)][(random.bits() % 3) as usize];
                let periapsis = random.log_uniform(body, 30.0 * body);
                let excess = random.log_uniform(self.excess.0, self.excess.1);
                let e = 1.0 + excess;
                let a = periapsis / excess;
                let start = periapsis * random.log_uniform(self.start.0, self.start.1);
                let anomaly = ((start / a + 1.0) / e).acosh();
                let (sine, cosine) = (anomaly.sinh(), anomaly.cosh());
                let minor = (excess * (2.0 + excess)).sqrt();
                let speed = (mu / a).sqrt() / (e * cosine - 1.0);
                let (p, q) = random.basis();
                let sign = random.sign();
                let initial = state(
                    p * (a * (e - cosine)) - q * (a * minor * sine),
                    (p * (speed * sine) + q * (speed * minor * cosine)) * sign,
                );
                let fall = (e * sine - anomaly) * (a * a * a / mu).sqrt();
                let seconds = sign * fall * random.log_uniform(self.duration.0, self.duration.1);
                if !(seconds.is_normal() && initial.velocity.0.is_finite()) {
                    continue;
                }
                summary.check(initial, mu, seconds, resolved, |end| {
                    unbound_limit(initial, mu, seconds, end)
                });
            }
            summary
        }));
        summary.report(self.name, seed);
        summary.assert_clean();
        summary
    }
}

#[test]
#[ignore = "extended qualification"]
fn flybys_match_a_separate_hyperbolic_solution() {
    let symmetric = Flybys {
        name: "near-symmetric flybys, e 1.0001 to 1.1",
        chunks: 256,
        per_chunk: 5_000,
        excess: (1e-4, 0.1),
        start: (1.5, 300.0),
        duration: (1.9, 2.1),
    }
    .run(31);
    assert!(symmetric.computed >= 1_000_000);
    assert!(symmetric.refused.is_empty());
    let arbitrary = Flybys {
        name: "flybys of any duration, e 1.0001 to 30",
        chunks: 256,
        per_chunk: 2_000,
        excess: (1e-4, 29.0),
        start: (1.01, 1e3),
        duration: (1e-3, 1e3),
    }
    .run(37);
    assert!(arbitrary.computed >= 500_000);
    let plunges = Flybys {
        name: "deep plunges that end near periapsis, e 1.000001 to 1.01",
        chunks: 256,
        per_chunk: 1_000,
        excess: (1e-6, 1e-2),
        start: (1e2, 1e6),
        duration: (0.999, 1.001),
    }
    .run(41);
    // Both outcomes occur here, and each refusal has a named limit.
    assert!(plunges.computed > 0 && !plunges.refused.is_empty());
}

/// The bound on the error of a bound endpoint, by the limit that applies to it.
fn bound_budget(initial: InertialState, mu: f64, seconds: f64, end: &Reference) -> Budget {
    let (radius, speed) = (end.radius(), end.speed());
    let outer = radius >= end.conic.a.value();
    let removed = seconds.abs() > 0.5 * end.conic.period().value();
    // The radial speed of the start over the local circular speed.
    let radial = returned_radial_product(initial) / (initial.position.0.norm() * mu).sqrt();
    let tangential = radial.abs() <= GUARD;
    if outer && !(removed && tangential) {
        // The library estimates the velocity error here, or the arc is too
        // short to reach the limit. The position is at least as accurate.
        return Budget {
            class: "the velocity limit of 1e-8",
            ..resolved(end)
        };
    }
    // The time limit accepts an error of 1e-7 √(r³/μ). In that time the
    // velocity changes by 1e-7 √(μ/r), or 1e-7/√(2 - r/a) of its size.
    let time = PHASE_LIMIT * (radius * radius * radius / mu).sqrt();
    let bound = fixed(speed * time, mu / (radius * radius) * time);
    if outer {
        // No estimate protects these endpoints. Rounding of the inputs
        // explains their errors, which come from the energy alone.
        Budget {
            class: "the time limit alone, tangential start after removed periods",
            conditioned: 4.0,
            ..bound
        }
    } else {
        Budget {
            class: "the time limit inside the semi-major axis",
            ..bound
        }
    }
}

/// The limits that apply to a bound arc, evaluated from the reference orbit.
fn bound_limit(
    initial: InertialState,
    mu: f64,
    seconds: f64,
    end: &Reference,
) -> Option<&'static str> {
    let start = initial.position.0.norm();
    let elapsed = seconds.abs() * (mu / start).sqrt() / start;
    let alpha = start / end.conic.a.value();
    let turns = seconds.abs() / end.conic.period().value();
    let removed = if turns > 0.5 { turns.round() } else { 0.0 };
    let radius = end.radius() / start;
    // A few parts in 1e9 absorb the rounding of this evaluation.
    let near = 1.0 - 1e-6;
    if turns > 1_048_576.0 * near {
        return Some("the cap of 2^20 periods");
    }
    if turns >= 0.5 * near && turns * GUARD / alpha > PHASE_LIMIT * near {
        return Some("the phase uncertainty after many periods");
    }
    let mut uncertainty = GUARD * elapsed;
    if removed > 0.0 {
        uncertainty = uncertainty.max(GUARD * removed * TAU / (alpha * alpha * alpha.sqrt()));
    }
    if (removed > 0.0 || radius < 1.0) && uncertainty > PHASE_LIMIT * radius * radius.sqrt() * near
    {
        return Some("the local orbital time scale");
    }
    // The estimated velocity error of 1e-8 is reached only where one rounding
    // of the inputs already moves the velocity by a sizeable part of it.
    let (_, velocity) = conditioning(initial, mu, seconds);
    if removed > 0.0 && velocity > 1e-9 * end.speed() {
        return Some("the velocity limit, close to the input rounding");
    }
    None
}

#[test]
#[ignore = "extended qualification"]
fn ordinary_ellipses_are_refused_only_by_documented_limits() {
    const SEED: u64 = 53;
    for (index, (name, largest, turns)) in [
        ("ellipses, e up to 0.97, within two turns", 0.97, (0.0, 2.0)),
        (
            "ellipses, e up to 0.996, within two turns",
            0.996,
            (0.0, 2.0),
        ),
        (
            "ellipses, e up to 0.996, up to 1000 turns",
            0.996,
            (2.0, 1e3),
        ),
        (
            "ellipses, e up to 0.996, up to 2^21 turns",
            0.996,
            (1e3, 2.1e6),
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let summary = Summary::merge(parallel(256, |chunk| {
            let mut random = Random(SEED ^ ((index as u64 * 1_000 + chunk as u64 + 1) << 32));
            let mut summary = Summary::new();
            for _ in 0..800 {
                let (mu, body) =
                    [(EARTH, 6.5e6), (MOON, 1.75e6), (SUN, 7e9)][(random.bits() % 3) as usize];
                let periapsis = random.log_uniform(body, 30.0 * body);
                let e = match random.bits() % 4 {
                    0 => random.log_uniform(1e-16, 1e-3),
                    1 => random.uniform(0.95, largest),
                    _ => random.uniform(0.0, 0.97),
                };
                let anomaly = match random.bits() % 4 {
                    0 => 0.0,
                    1 => PI,
                    _ => random.uniform(-PI, PI),
                };
                let initial = ellipse_at(mu, periapsis, e, anomaly, random.basis());
                let conic = Conic::new(initial, mu);
                // Half of the arcs end at an apsis or a few clock steps from
                // it. The others end anywhere.
                let count = if turns.0 == 0.0 {
                    random.uniform(0.0, turns.1)
                } else {
                    random.log_uniform(turns.0, turns.1)
                };
                let seconds = if random.bits() % 2 == 0 {
                    count * conic.period().value()
                } else {
                    let apsis = conic.time_to_half_turn((2.0 * count) as i32 + 1).value();
                    let steps = (random.bits() % 4_001) as i64 - 2_000;
                    f64::from_bits((apsis.to_bits() as i64 + steps) as u64)
                };
                let seconds = seconds * random.sign();
                if !seconds.is_normal() {
                    continue;
                }
                summary.check(
                    initial,
                    mu,
                    seconds,
                    |end| bound_budget(initial, mu, seconds, end),
                    |end| bound_limit(initial, mu, seconds, end),
                );
            }
            summary
        }));
        summary.report(name, SEED);
        summary.assert_clean();
        // Near escape a removed period can exceed the local limit already on
        // the second return. Below that range nothing is refused.
        if index == 0 {
            assert!(summary.refused.is_empty());
        }
    }
}

#[test]
#[ignore = "extended qualification"]
fn tangential_departures_after_many_turns_stay_within_the_time_limit() {
    const SEED: u64 = 97;
    // At apoapsis the time limit allows n·2π·64ε/α <= 1e-7 (1+e)^(3/2) for n
    // removed turns. Most of these arcs use more than 70% of it. The smallest
    // α = 1 - e is just above 2⁻¹⁰, where the velocity estimate would begin.
    let summary = Summary::merge(parallel(256, |chunk| {
        let mut random = Random(SEED ^ ((chunk as u64 + 1) << 32));
        let mut summary = Summary::new();
        for _ in 0..1_000 {
            let (mu, body) =
                [(EARTH, 6.5e6), (MOON, 1.75e6), (SUN, 7e9)][(random.bits() % 3) as usize];
            let periapsis = random.log_uniform(body, 30.0 * body);
            let alpha = random.log_uniform(1.0 / 1_023.0, 0.05);
            let e = 1.0 - alpha;
            let initial = ellipse_at(mu, periapsis, e, 0.0, random.basis());
            let turns = PHASE_LIMIT * (1.0 + e).powf(1.5) * alpha / (TAU * GUARD);
            let count = (turns * random.uniform(0.7, 0.999)) as i32;
            let conic = Conic::new(initial, mu);
            let apoapsis = conic.time_to_half_turn(2 * count + 1).value();
            let period = conic.period().value();
            let offset = random.sign() * random.log_uniform(1e-7, 0.2) * period;
            let seconds = (apoapsis + offset) * random.sign();
            summary.check(
                initial,
                mu,
                seconds,
                |end| bound_budget(initial, mu, seconds, end),
                |end| bound_limit(initial, mu, seconds, end),
            );
        }
        summary
    }));
    summary.report(
        "tangential departures close to the time limit, e 0.95 to 0.99902",
        SEED,
    );
    summary.assert_clean();
    assert!(summary.computed >= 100_000);
}

/// A bound limit, the velocity limit or the certificate of the radial sign.
fn nearly_parabolic_limit(
    initial: InertialState,
    mu: f64,
    seconds: f64,
    end: &Reference,
    near_escape: bool,
) -> Option<&'static str> {
    if let Some(limit) = bound_limit(initial, mu, seconds, end) {
        return Some(limit);
    }
    // The estimate of the velocity error exceeds the input rounding by up to
    // two orders of magnitude.
    if conditioning(initial, mu, seconds).1 > 1e-10 * end.speed() {
        return Some("the velocity limit, within 100 x the input rounding");
    }
    let radial = end.radial_product() / (end.radius() * end.speed());
    let outer = end.radius() > end.conic.a.value() * (1.0 - 1e-9);
    (near_escape && outer && radial.abs() < 1e-6).then_some("the radial sign near escape")
}

#[test]
#[ignore = "extended qualification"]
fn nearly_parabolic_ellipses_are_refused_only_by_documented_limits() {
    const SEED: u64 = 71;
    // Every start near escape keeps the physical direction at a distant
    // endpoint. Other starts on the same orbits never need a radial sign.
    for (index, (name, near_escape, turns)) in [
        ("starts near escape around their first apoapsis", true, 0),
        ("starts near escape around later apoapses", true, 12),
        ("starts near escape, anywhere in the first turn", true, -1),
        ("other starts around their first apoapsis", false, 0),
        ("other starts around later apoapses", false, 12),
        ("other starts, anywhere in the first turn", false, -1),
    ]
    .into_iter()
    .enumerate()
    {
        let parts = parallel(256, |chunk| {
            let mut random = Random(SEED ^ ((index as u64 * 1_000 + chunk as u64 + 1) << 32));
            let mut summary = Summary::new();
            let mut directions = 0_usize;
            for _ in 0..500 {
                let (mu, body) =
                    [(EARTH, 6.5e6), (MOON, 1.75e6), (SUN, 7e9)][(random.bits() % 3) as usize];
                let shape = random.log_uniform(1e-9, 1.0 / 128.0);
                let e = (1.0 - shape).sqrt();
                let anomaly = match (near_escape, random.bits() % 3) {
                    (true, 0) => 0.0,
                    (true, _) => random.uniform(-0.09, 0.09),
                    (false, 0) => PI - random.log_uniform(1e-6, 1e-1),
                    (false, _) => random.sign() * random.uniform(0.08, 3.1),
                };
                let initial = ellipse_at(
                    mu,
                    random.log_uniform(body, 30.0 * body),
                    e,
                    anomaly,
                    random.basis(),
                );
                let conic = Conic::new(initial, mu);
                let alpha = initial.position.0.norm() / conic.a.value();
                // Leave out starts within rounding of the limit.
                if !conic.elliptic
                    || near_escape != (alpha <= NEAR_ESCAPE)
                    || (alpha / NEAR_ESCAPE - 1.0).abs() < 1e-9
                {
                    continue;
                }
                let seconds = if turns < 0 {
                    conic.period().value() * random.uniform(-1.0, 1.0)
                } else {
                    let count = (random.bits() % (turns + 1) as u64) as i32;
                    let apoapsis = conic.time_to_half_turn(2 * count + 1).value();
                    match random.bits() % 3 {
                        0 => apoapsis,
                        1 => apoapsis.next_up(),
                        _ => apoapsis * (1.0 + random.sign() * random.log_uniform(1e-15, 1e-2)),
                    }
                };
                if !seconds.is_normal() {
                    continue;
                }
                summary.check(
                    initial,
                    mu,
                    seconds,
                    |end| bound_budget(initial, mu, seconds, end),
                    |end| nearly_parabolic_limit(initial, mu, seconds, end, near_escape),
                );
                if !near_escape {
                    continue;
                }
                // Beyond the semi-major axis every computed state must move in
                // the physical direction, however small that motion is.
                if let Ok(actual) = propagate(initial, mu, seconds) {
                    let end = reference(initial, mu, seconds);
                    if end.radius() > conic.a.value() * (1.0 + 1e-9) {
                        directions += 1;
                        if returned_radial_product(actual) * end.radial_product() <= 0.0 {
                            summary.fail(format!("wrong way: {}", case(initial, mu, seconds)));
                        }
                    }
                }
            }
            (summary, directions)
        });
        let directions: usize = parts.iter().map(|(_, count)| count).sum();
        let summary = Summary::merge(parts.into_iter().map(|(summary, _)| summary).collect());
        summary.report(&format!("nearly parabolic ellipses, {name}"), SEED);
        summary.assert_clean();
        let signed = summary.refused.contains_key("the radial sign near escape");
        assert_eq!(signed, near_escape && turns >= 0);
        assert!(summary.computed > 10_000);
        if near_escape {
            println!("  directions confirmed on the outer half: {directions}");
            assert!(directions > 10_000);
        }
    }
}
