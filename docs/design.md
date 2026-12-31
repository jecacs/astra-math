# Geometry and motion in Astra Math

The `astra_math` library has four public modules in one Rust 2024 package. It uses `std` and `f64`, with no third-party dependencies, optional modules, background work or global state. Its numerical calls use fixed-size values and bounded stack storage. This includes validation and both variants of a returned `Result`. Formatting, logging, clocks, frame storage and the choice of physical model belong to the caller.

The modules share one geometric vocabulary. Only `geometry` defines vectors, points, directions, velocity wrappers and rotations. Each of `frames`, `gravity` and `kepler` depends on it. This keeps quantity distinctions and representation changes in one place. A separate target or a substantial dependency that most callers can omit would justify remeasuring package boundaries. A split would have to preserve type identity and account for rebuild cost as well as steady-state timing.

## Choosing the operation

| Input | Call | Output |
|---|---|---|
| A nonzero axis and a finite angle | `Rotation::from_axis_angle(axis, radians)` | An active right-handed rotation |
| A position and its derivative at one instant | `transform.apply(state)` | Both quantities in the destination frame |
| A displacement or a unit direction | `transform.transform_vector(frame, epoch, v)` or `transform.transform_direction(frame, epoch, d)` | Rotated components in destination axes |
| Two compatible transforms | `first.then(second)` | A single transform from the first source to the second destination |
| Displacement from a source | `gravity::point_mass(mu, displacement)` or `gravity::uniform_sphere(mu, radius, displacement)` | Acceleration in the supplied axes |
| Center-relative inertial position and velocity | `kepler::propagate(initial, mu, seconds)` | A new inertial state at the signed time offset |

These calls return a value or a typed [error](#failure-and-precision). The [public API test](../tests/public_api.rs) follows a point from a rotating arm into a circular orbit. At release, the 2 m arm points along +Y and turns about +Z at 0.5 rad/s. Its tip moves along −X at 1 m/s. For μ = 2 m³/s² the required acceleration is 0.5 m/s². After π seconds the point is at (−2, 0, 0) m, moving along −Y.

## Geometry

Use right-handed axes, metres, seconds and radians. In `geometry`, `Vector3::new(x, y, z)` stores raw components. A free vector has no origin. `Point3(v)` is a position in metres, `Velocity(v)` a coordinate derivative in m/s and `AngularVelocity(v)` a right-handed angular rate in rad/s. The wrappers keep these roles distinct at a call site. The values alone cannot verify units or the physical meaning of a basis.

`Direction::new(v)` normalizes a nonzero finite vector, including a very small one. Use `.vector()` for its components. A zero direction has no well-defined orientation. A free vector may be zero and keeps its magnitude under rotation. A `Rotation` has private unit quaternion components. Construct it from an axis and angle or use `Rotation::IDENTITY`. A positive quarter turn about +Z sends +X to +Y. Compose with `.then(next)` in application order. The representation excludes reflections and shear. Renormalization limits drift under composition. A zero axis is invalid even at zero angle.

## Motion at a common epoch

The caller assigns `frames::FrameId(u64)` and `Epoch(u64)`. Each token denotes one identity in the caller's namespace. Equal epochs must describe the same physical instant, including any fractional step. Reuse across unrelated histories can give a false match. A token contains no conversion to seconds. The API checks compatibility and never advances a clock.

For a transform **A from C to L**, write R_A for the active rotation C → L. The point o_A is C's origin, u_A its velocity and ω_A the angular velocity of C relative to L, all expressed in L. The input state contains a point p_C and its coordinate derivative v_C in C. Differentiating the rotated offset at this instant yields

```text
s    = R_A p_C
p_L  = o_A + s
v_L  = u_A + R_A v_C + ω_A × s
d_L  = R_A d_C
```

Only the offset from the moving origin enters the cross product. A point fixed in C has v_C = 0 and can still move in L. The vector d is free. Translating it, adding the origin velocity or normalizing its length would change its meaning.

For **A.inverse() from L to C**, let Q = R_Aᵀ. Its parameters in C are

```text
R = Q
o = −Q o_A
u = Q (ω_A × o_A − u_A)
ω = −Q ω_A
```

For a second transform **B from L to P**, `a.then(b)` maps C to P. Express each term in P before adding it.

```text
t = R_B o_A
R = R_B R_A
o = o_B + t
u = u_B + R_B u_A + ω_B × t
ω = ω_B + R_B ω_A
```

`apply` returns the destination ID with the same epoch. Direction and free-vector methods take explicit source tokens and return untagged components in destination axes. Keep the corresponding tokens with the result. A transform changes the description of a state. It supplies neither forces in rotating axes nor interpolation between instants.

## Gravity

The displacement r points from the source center to the sample. With d = |r| and μ in m³/s², the acceleration is inward. A point mass gives −μr/d³ for d > 0. For a sphere of uniform density and radius R in metres use −μr/max(d,R)³. The interior is linear, the field is continuous at the surface and the sphere center gives zero. At d = 0 the point field is singular. These are separate functions so the interior mass distribution is an explicit choice.

## Two-body propagation

Construct `kepler::InertialState { position, velocity }` only after expressing both quantities relative to the attracting center in nonrotating inertial axes. Subtract the center's velocity as well as its position and account for any rotating basis. The caller must establish these physical conditions before removing frame tags. There is no implicit conversion from `frames::State`. The caller also owns the start epoch and records the returned epoch as start + elapsed seconds. Negative time runs backward.

The propagator solves the point-source equation r″ = −μr/|r|³. It has no surface, impact events, thrust, additional sources, calendars or ephemerides. A uniform-sphere interior would need a different equation.

Scale distances by L = |r₀| and speeds by V = √(μ/L). Write q = r₀/L, u = v₀/V, τ = Δt V/L, σ = q·u and α = 2 − |v₀|²/(μ/L). Positive, zero and negative α correspond to ellipses, parabolas and hyperbolas. A single universal anomaly x covers all three. For z = αx² define

```text
C(z) = Σ (−z)ᵏ/(2k+2)!       S(z) = Σ (−z)ᵏ/(2k+3)!     k ≥ 0
G₂ = x² C(z)                 G₃ = x³ S(z)                 G₁ = x − αG₃
F  = x + σG₂ + (1−α)G₃ − τ
ρ  = dF/dx = 1 + σG₁ + (1−α)G₂
```

At the root, ρ is the ratio of final to initial radius. Recover the dimensional state with

```text
r = L [(1−G₂)q + (G₁ + σG₂)u]
v = V [−G₁ q/ρ + (1−G₂/ρ)u]
```

For velocity, evaluating the second coefficient as (1 + σG₁ − αG₂)/ρ avoids cancellation near escape. The series near zero avoids subtracting nearly equal trigonometric values. The equivalent trigonometric or hyperbolic functions handle larger arguments. The time equation uses a bracket and Newton steps with bisection fallback. The series uses at most 20 terms when |z| ≤ 4. Search takes at most 64 bracket doublings followed by at most 96 safeguarded iterations. With ε = f64::EPSILON, the time residual must be at most 8ε times the absolute scaled time. The anomaly correction must fit within 8ε times the anomaly magnitude. If two adjacent floats bracket the root, the signed bracket width can certify the correction bound. The selected endpoint must still pass a residual test, either this one or the [rounding bound](#roots-limited-by-rounding) below. Unresolved radii, non-finite arithmetic and budget exhaustion cannot silently return an iterate. The [test guide](tdd.md) gives independent direct states on both sides of escape.

### Roots limited by rounding

On a slow arc through periapsis the time equation cancels. Its terms add up to

```text
S = |τ| + |G₁| + |σ|G₂ + |G₃|           α ≤ 0
S = |τ| + x + |σ|G₂ + |1−α|G₃           α > 0
```

and S can be 23 times |τ| for kx ≤ 2, where k = √|α|. The first lunar flyby in the [test guide](tdd.md#flybys-at-the-limit-of-rounding), with eccentricity 1.06, reaches 15. Rounding of these terms can then exceed 8ε |τ| at the best representable anomaly. Two adjacent floats bracket the root, neither meets the tolerance, and most of the iteration budget is unused. This is a limit of the evaluation, so it is not reported as `NoConvergence`.

Let B bound the rounding of the evaluated equation. Counting operations gives B ≤ 3.25ε S for the series and for the trigonometric form over one turn, and less than 6ε S for the exponential form. Use 6ε S. With opposite signs at adjacent anomalies, the smaller residual is at most B plus half a step of the equation. Half a step reaches 0.85ε S for an unbound orbit at kx = 2, so the total stays below 6.85ε S. Once the bracket is closed, accept its better end if the residual is at most 8ε S. The grouped form of the [next section](#incoming-hyperbolas) can raise the sum of magnitudes by up to 19 percent near kx = 2. Its rounding still counts to less than 5.4ε S and is covered by the same allowance.

The equation returns the elapsed time that belongs to an anomaly. The state at that anomaly is therefore exact for a time within |F| + 6ε S ≤ 14ε S of the request. Require this error to be at most 10⁻⁷ of the crossing time ρ/√(2/ρ − α). If it is not, the endpoint is unresolved and the call returns `OutOfRange`. A sign change alone never accepts a root, and the search limits stay the same. The [error table](#failure-and-precision) lists what still gives `NoConvergence`.

### Incoming hyperbolas

On a fast, nearly radial approach, a small time residual alone cannot certify the returned state. In the conventional radius formula the linear and quadratic terms can be tens of trillions of times larger than their sum. Reconstruct the inbound branch in the initial radial direction and its transverse plane.

For this calculation incorporate the sign of Δt in u and σ and use the magnitude of the scaled duration. Let k = √(−α), y = kx, P = 1 + k² and h = q × u. Take the transverse vector w = h × q. Compute the normal with compensated differences of products before applying the length and speed scales. This preserves a small determinant even when the initial axes are oblique. With h² = w·w, the identity σ² + h² = 2 + k² gives two equivalent, better-conditioned coefficients.

```text
D = P + kσ = (1 + k²h²) / (P − kσ)
b = k + σ  = (h² − 2) / (k − σ)
E = exp(−y)
A = 1 − E
```

For kσ < −P/2 and y > 2, group the residual and derivative before evaluating them. At the endpoint the same coefficients determine both state vectors. The following expressions are dimensionless.

```text
F = (D/k)G₂ + (P/k³)A − x/k² − |τ|
ρ = E + (b/k)A + D G₂
p = q (ρ − h²G₂) + w (A/k + bG₂)
v = [q (σE + (D − h²)G₁) + w (ρ − G₂)] / ρ
```

Restore the dimensional scales and undo the velocity sign change. Evaluate the coefficients in grouped form and check the direction of the angular momentum. A reversal would imply a torque in a central field.

For long unbound arcs near escape, the initial probe can skip repeated doublings. For α < 0, k ≤ 1/2 and |τ| ≥ 8, start at min(∛|τ|, 1/k). The estimate follows the cubic time dependence near a parabola. Both bounds are then at least two and the initial hyperbolic argument is at most one. The solver still establishes a bracket and checks convergence.

A small radius and a high speed can make the position sensitive to absolute time error. For a strongly incoming hyperbola, use the local dimensionless speed √(2/ρ − α) from energy conservation. Require 64ε |τ| to be at most 10⁻⁷ times the crossing time ρ/√(2/ρ − α). This additional check applies even if the radius, energy and direction of the orbital plane appear consistent. An unresolved crossing returns `OutOfRange`.

### Terminal precision on hyperbolic arcs

On incoming and outgoing arcs at large kx, adjacent representable values of x can straddle the root without meeting the time residual budget. When kx > 2 throughout that final interval, switch to z = expm1(kx). With A = z/(1+z), evaluate G₁ = (z+A)/(2k), G₂ = zA/(2k²) and x = log1p(z)/k. Use the same physical time equation and derivative as on the original branch. Re-evaluate the transformed endpoints before bisection. Accept a resolved root under the existing residual and correction criteria. Endpoint probes and refinement consume the remaining root budget. This improves the resolution of the time calculation while retaining the iteration cap. Two more exits are defensive. If the bracket in z closes first, or if rounding of the changed variable leaves both of its ends on one side, the rounding bound above judges the better end. No public input is known to reach either of them. Only a test inside the module does.

### Energy near escape

The identity α = (2μ − |r₀| |v₀|²)/μ can lose the entire difference if the squared speed is rounded before subtraction. An error in α enters the universal functions through αx². Near a parabola, x grows roughly as |τ|^(1/3), so an energy difference invisible on a short arc can determine the speed far from the source.

For |τ| ≥ 2³⁰ and an initial |α| below 10⁻⁶, recompute α from the original dimensional components. At that time scale, x² can amplify an error by order 2²⁰. First rescale by powers of two to keep products in range. For each square, a fused multiply-add recovers the rounding residual. Compensated additions retain the lower parts of the sum. Recover the first-order error of the radius from the residual of its square and include it in the final subtraction. The correction applies to either sign, including an initially rounded zero.

A parabola can have exactly zero energy even when the squares of its Cartesian components round. When cancellation could make the long-time classification ambiguous, compare the sum of the three exact squares with the square of the proposed radius. Do the corresponding check for squared speed and verify that the product of the radius and squared speed is exactly twice the scaled gravitational parameter. Each comparison uses at most eight floating-point terms on the stack. Product residuals and sum residuals may cancel. A product whose low bits cannot be represented cannot certify equality. The scale changes must also be reversible.

An orbit may still be resolvable without proof of zero energy. The initial uncertainty estimate for compensated α is η = 64ε² + 4ε|α|. If η > 10⁻⁷ |α| and η |τ|^(2/3) > 10⁻⁷, use the actual residuals to check whether the uncertainty can be bounded more tightly. For scaled candidate radius R and squared speed W, form the signed remainders of |p₀|² − R² and |v₀|² − W. The leading nonoverlapping terms refine the estimate of α. The uncertainty allowance includes omitted low terms, residual underflow, the second-order radius term and the product of the radius and squared-speed corrections. For example, an unrepresentably small radial square may still have a negligible effect over the requested duration.

For a bound orbit the sharpest expansion, described [below](#elapsed-phase-and-velocity-near-apoapsis), is used only once the mean anomaly can reach one radian. For α below about 3 × 10⁻²³ this can leave a band of shorter durations that return `OutOfRange` although shorter and longer ones compute. With unit μ, r₀ = (1, 2⁻²⁶(1 − 2⁻²⁶), 0) and v₀ = (1, 1 − 2⁻⁵³, 0) the band covers about 5.6 × 10³³ to 5.9 × 10³⁴ s.

Apply the same two resolution inequalities with the tighter bound when available. Insufficient resolution gives `OutOfRange` after the bounded solve so a search that exhausts its bracket still reports `NoConvergence`. This is a conditioning estimate. It does not guarantee correct rounding for every input.

### Where the radial direction is certified

The product r·v is zero at an apsis. Inside a small time window around it no calculation in binary64 can certify its sign. In oblique axes even a certified sign can be lost when the components of r and v are rounded. This says nothing about the accuracy of the two vectors.

In units of √(μ/a) write D = 1 − e cos E for the radius over a. Then |dv/dE| = 1/D and |v|² = (2−D)/D, so the relative change of the velocity vector per radian of eccentric anomaly is

```text
|dv/dE| / |v| = 1/√(D(2−D)) ≤ 1/√(1−e²)
```

with equality at the apsides. On the outer half of the orbit, D ≥ 1, the position changes by at most its own length per radian. An anomaly error δ therefore changes the velocity by at most δ/√(1−e²) of its size, whichever side of the apsis the endpoint falls on. If the sign is unresolved, the radial speed itself is smaller than its error. Both signs then describe the same state within the error already accepted.

An unresolved sign is therefore no reason to refuse a state, and the bound gives no eccentricity beyond which it would become one. Slow and steep ballistic arcs show this. A start from the lunar surface at (50, 50) m/s has 1 − e² = 0.0018 and an amplification of 24, but δ is close to rounding. The state at its apoapsis is accurate to about 10⁻¹¹ m and 10⁻¹⁴ m/s.

**A bound start with α ≤ 2⁻⁸ requires a certified radial sign at endpoints with αρ ≥ 1.** Here α = |r₀|/a = 2 − |r₀||v₀|²/μ and ρ is the ratio of final to initial radius. Classify α with an interval. If the uncertainty of the raw estimate overlaps 2⁻⁸, use the norm and squared-speed remainders to expand (2−2⁻⁸)μ − |r₀||v₀|², carrying the low part of the target product. Its uncertainty scales with this difference instead of the rounding of α. An interval still touching zero retains the signed check, including exact equality. Include the estimated radius uncertainty when classifying the endpoint. Check the physical sign and the dot product of the returned components, even where only the signed estimate applies.

The limit 2⁻⁸ is a choice. It keeps the check for turning points so distant that the direction of motion is the main information about the state. The examples of the [test guide](tdd.md#where-the-signed-certificate-applies) that depend on the check reach α = 1/500, and 2⁻⁸ is the smallest power of two above them. The physical meaning follows from ρ ≥ 1/α and e ≥ 1 − α. The endpoint is at least 256 starting radii away and the apoapsis at least 2/α − 1 = 511. For a start at the surface of the Earth that is 3.3 million km or more, reached after about 120 days or more. For the Moon it is 0.89 million km and 154 days. The attraction of a single body no longer describes the motion there.

A start beyond the semi-major axis has α > 1, even for an orbit whose eccentricity approaches one. The [short outward arc](#short-motion-near-a-radial-turning-point) check requires α − 1 to exceed the energy uncertainty, a resolved outward start along the signed arc and a radius change that can round away. Ordinary apsis arrivals remain subject to the vector and phase limits. The radial product can be below the rounding uncertainty of the returned components in these cases. Near periapsis the [local time scale](#failure-and-precision) bounds the error.

One case meets the requirement without an estimate of its own. If a tangential departure from periapsis does not end near an odd half turn, its elapsed interval excludes the turning point.

A compensated phase can resolve the sign at a scale smaller than the rounding of the returned components. Every supplied radial certificate, including the general estimate's, is compared with a compensated dot product of the returned vectors. If that dot cannot express the certified sign, propagation returns `OutOfRange`.

### Elapsed phase and velocity near apoapsis

Two tests address different failure modes on nearly parabolic ellipses. The half-period policy depends on elapsed time. The sign of the final radial velocity also depends on the initial radial motion. For an outward start the first apoapsis occurs before half a period. A solver may predict the radius accurately while the computed velocity points the wrong way.

The elapsed mean anomaly is M = |τ|α√α. To detect when α could be positive (a bound orbit), form an upper estimate of α from the raw scaled speed and its rounding allowance. A small computed negative value can still have a positive upper endpoint. For |α| below 2⁻¹⁰ and possible M ≥ 1 radian, check the energy with extra precision even when the ordinary long-duration trigger would not apply. This branch covers the first apoapsis of orbits with very large radius growth. The thresholds select the arithmetic used for an arc. They impose no limit on seconds.

A tangential start at periapsis reaches apoapsis after an odd number of half periods. Even at moderate eccentricity, if the uncertainty interval for M includes an odd multiple of π, refine the energy before solving. This preserves well-resolved tangential transfers. For a start near escape with resolved radial motion, use the actual endpoint to check the turning point independently of the threshold used to select the energy calculation.

The initial radial motion matters even for nearly tangential input. Write C = 1 − α and B = √α |σ|, where σ is the initial radial velocity in circular-speed units. For C > 0, the absolute initial mean anomaly is atan(B/C) − B. It lies between zero and αB/C. A bound on this displacement, including uncertainty in the dot product, can therefore select the more precise phase even when the elapsed interval alone misses the turning point.

Even with an accurate α, rounding an angle close to π before taking its sine can reverse radial motion. For a nearly tangential start outside the small-α branch, refine the signed offset used in reconstruction if the raw elapsed uncertainty reaches an odd half turn and 1 − α is positive by more than the estimated error in α. At a tangential start this coefficient distinguishes periapsis from apoapsis. An unresolved eccentricity on a circular orbit does not define a preferred apsis. In consistent power-of-two units let L be the initial radius, W the squared speed, t the absolute duration, and N = 2μ − LW. Let m be the odd half-turn index chosen from the original absolute mean anomaly. Compute the gap by subtracting expanded products before division.

```text
g = mπ − M = (m²π² L³ μ² − t² N³) / (L³ μ² (mπ + M))
z = mπ − θ
g + 2b = z + (1−α) sin z + b(1−cos z)
```

Here θ advances along the original direction of time and b is the starting radial speed in circular-speed units multiplied by √α and the sign of the original duration. Use a compensated dot product and high and low parts of the factors, including π². The gap uncertainty includes 32768ε²(1 + M)/α for cancellation and 64ε|g| for relative rounding. When |g| + 2|b| ≤ 2⁻²⁴, use z ≈ (g + 2b)/(2−α) with a remainder allowance proportional to z²(|z|+|b|). In this narrow interval sin θ ≈ z and 1 − cos θ ≈ 2 − z²/2. Keep the original duration sign even if period reduction changed the direction of the residual arc. The ordinary bounded solve still has to pass. Near escape check both the sign margin of (1−α)z − b and the direction of radial motion from the returned components. Propagate the offset uncertainty using the actual coefficient 1−α and its uncertainty. A compensated dot product checks the represented output even if the two largest products nearly cancel. A failed sign check returns `OutOfRange`. Any other transfer uses the same offset for its accuracy and needs neither check.

When the estimated energy interval excludes zero, the exact-parabola certificate cannot change the result. For a resolved tangential departure the gap calculation forms its own low part of N. Once the first compensated estimate resolves the energy within 10⁻⁷ relatively, that path need not also expand the energy separately.

For sensitive energies use fixed expansions of product and sum residuals. Write the scaled radius and squared speed as R + r and W + w, where the lower-case terms are the first corrections. Recover the remaining errors from |p|² − (R + r)² and |u|² − (W + w), dividing the former by 2R. Include these remainders in 2μ − |p||u|² before dividing by μ. Sum the nonoverlapping terms from small to large. The absolute uncertainty estimate for this refinement accounts for cubic terms omitted in the expansion, subnormal residuals and final relative rounding. Retain the tighter usable estimate. An exact parabola and a bounded search that exhausts its bracket retain their separate outcomes.

With absolute uncertainty η, use α₊ = max(0, α + η) and an upward allowance for time scaling and rounding. Both the possible elapsed turns and n·64ε/α increase with positive α since they scale as α√α and √α respectively. If the upper endpoint can reach half a turn and violate the phase policy, return `OutOfRange` after accounting for the refinement.

For the large-radius portion of the ellipse, let θ be the change in eccentric anomaly along the solve direction and σ the starting radial velocity in that direction. Let Mᵣ = |τᵣ|α√α use the reduced time in the equation. Keep the full M for the uncertainty estimate.

```text
b = σ√α
F(θ) = θ − (1−α) sin θ + b(1−cos θ) − Mᵣ
D = F′(θ) = αρ
s = (1−α) sin θ + b cos θ
H = √α |q × u|
```

The sign of s gives the direction of radial motion in the signed solve. The speed in units of V√α is √(s² + H²)/D. The derivative of s is e cos E, so an angle uncertainty contributes at most the eccentricity times that uncertainty to the signed radial numerator. A conservative eccentricity bound is |1 − α| + |b| plus uncertainties of both coefficients. On the outer half of the ellipse (D ≥ 1, or e cos E ≤ 0), estimate the residual uncertainty Q from elapsed phase, initial coefficients, arithmetic and the root tolerance. This conditioning matters at later visits to apoapsis as well as the first. Establish a lower bound Dₘᵢₙ ≥ D/2 for the derivative over a displacement of 2Q/D, including coefficient and evaluation errors. Use that full interval to bound the derivative. The mean-value theorem then bounds the actual root displacement by Q/Dₘᵢₙ. Use this tighter bound with a 64ε rounding allowance for the angular contribution to radial uncertainty. Retain the separate coefficient and evaluation errors. The derivative of the velocity vector in units of V√α has norm 1/D per radian, so the velocity error from this displacement is at most Q/Dₘᵢₙ². Round the estimate upward with a 64ε allowance and account separately for the numerator, denominator and scale. Apply the relative velocity bound of 10⁻⁸ in the listed velocity-estimate cases. The signed rule can apply independently and also compares the certified direction with the returned components. A failed applicable bound gives `OutOfRange`. The global and local phase policies below apply independently.

Make this estimate at endpoints with D ≥ 1 in three cases.

* Periods were removed and the start is not tangential. After tens of thousands of turns this also refuses ordinary ellipses.
* No period was removed, the start is not tangential, the radius has grown and 1 − e² ≤ 2⁻⁷.
* |α| < 2⁻¹⁰ and the mean anomaly can reach one radian, for any start.

Two local estimates with the same limit take its place where they apply. One belongs to every [compensated time](#folded-returns-from-apoapsis), the other to [short arcs](#short-motion-near-a-radial-turning-point) from beyond the semi-major axis. A start is tangential if its radial speed is at most 64ε of the local circular speed.

No other arc has a velocity estimate. In particular, a tangential start after removed periods has none outside the third case, unless a compensated time replaces the reduced one. This includes a return to its own apoapsis after whole turns when the phase is unambiguous. The offset above keeps an arrival very close to an odd half turn accurate. Outside the velocity-estimate cases, the phase policies apply and velocity can miss 10⁻⁸ after many turns. The signed estimate remains applicable on the protected outer half.

The [local policy](#failure-and-precision) accepts a time error of 10⁻⁷ √(r³/μ). In that time the velocity changes by at most 10⁻⁷ √(μ/r). This is 10⁻⁷/√(2 − r/a) of its size, at most 3.2 × 10⁻⁶ for a departure from periapsis with α ≥ 2⁻¹⁰. Measured errors reach about 3 × 10⁻⁷ close to that limit, about as much as one rounding of each input causes. For unit μ and r₀ = (1, 0, 0) take the tangential speed with bits `3ff69f2bf3593898`, which gives e = 0.999. After 2,924.5 turns, at time bits `41c157100b78e8a2`, the velocity is wrong by 3.3 × 10⁻⁸ of its size. With an additional radial speed of 10⁻¹² the estimate applies and refuses the same request.

With 1 − e² > 2⁻⁷ an arc without a removed period cannot reach the limit, so the general velocity estimate is skipped. The local short-arc estimate has its own conditions. There α ≥ 1 − e > 2⁻⁸ and |u|² < 2. The energy uncertainty is at most 128ε and its relative size below 2¹⁵ε. With M ≤ π this gives

```text
Q < π(64 + 2¹⁶)ε + 2√2·2¹¹ε + 600ε < 2.2·10⁵ε < 4.9·10⁻¹¹
|δv|/|v| ≤ √128 Q + 2·10⁻¹¹ < 6·10⁻¹⁰.
```

### Checking the reduced phase

After several revolutions a bound derived from the entire elapsed time can be too pessimistic to classify a resolved state. If the first endpoint estimate fails, use a second estimate of the actual phase discrepancy. This uses the same root. Refine the energy from the original components. Bound the error of the value used by the solve by its difference from the refined estimate plus the refinement uncertainty, with an allowance for rounding.

Let K be the number of whole revolutions actually removed. The remainder can point against the requested time after folding. Write A = sign(τ) τᵣ α√α. To compare it to the signed physical phase, use the same paired products as in the half-turn calculation with m = 2K.

```text
g = mπ − M = (m²π² L³ μ² − t² N³) / (L³ μ² (mπ + M))
phase discrepancy = |A + g|
```

The period cap keeps the integer m² exactly representable. If no turn was removed, g is simply −M. Include uncertainty of the scaled products and the rounded reduced phase. Charge the solver residual against the time actually solved. A velocity too small to resolve under this estimate still gives `OutOfRange`.

### Folded returns from apoapsis

At a tangential departure from the outer apsis, α − 1 is positive. A small remainder after several revolutions can be inaccurate even when the global phase allowance is satisfied. Keep the nominal remainder for the original domain checks. Use its actual number of removed turns to compute the even-center gap above. Whenever phase uncertainty can materially affect this return, the signed solve time becomes −sign(τ) g/(α√α). The solver still establishes a single bracket and certifies a single root. The correction does not depend on crossing an absolute initial speed threshold.

When the initial radial velocity is nonzero, a possible return to apoapsis can be detected before solving. For C < 0 the distance of the starting mean anomaly from π is atan(B/|C|) + B, bounded by αB/|C|. Use this bound around zero reduced mean anomaly for an outer start and the corresponding bound around π for an inner start. Compare products with uncertainty allowances to avoid division by a small |C|. When the test admits a turning point, refine the signed folded time and the starting radial velocity. Use the same bounded solve and check the actual endpoint. This also covers a shifted inner start outside the narrow approximation for z.

For a tangential outer start the large-radius region D ≥ 1.5 lies within π/3 in eccentric anomaly of apoapsis. This follows from D = 1 + e cos θ and e < 1. The mean anomaly there is below π/3 + sin(π/3) relative to the center. A two-radian interval with a phase allowance covers it while leaving opposite-apsis transfers on the ordinary path. Within the first radian, the starting tangential speed is a lower estimate of the orbital speed. A small phase error compared with that scale and an unambiguous radial direction can avoid the extra calculation.

At a short corrected increment, the numerical uncertainty in the local solve scales with the reduced time and sine terms. Include the error in the compensated gap separately. Check velocity reconstruction at the actual endpoint speed. For a start near escape also check the physical radial sign on the final components. A remainder that rounds to zero is distinct from a requested zero duration. For a tangential start, the outer-phase refinement requires α − 1 to exceed the energy uncertainty. A nearly circular start can therefore retain a zero remainder even with α just above one. If the selected time is zero, returning the initial state still requires the crossing and local phase checks. On an unreduced arc a rounded radius alone cannot establish that the trajectory has stayed on one side of apoapsis. These numerical estimates do not establish a uniform error bound over all inputs.

### Short motion near a radial turning point

On a short outward arc the radius can grow by less than half the distance between two consecutive floating-point values, and the radial velocity can still change sign. A rounded radius alone cannot show on which side of apoapsis the arc ends. In dimensionless variables let h = r · v and ρ = |r|. The force law and energy relation give h′ = 1/ρ − α and h″ = −h/ρ³. From the initial epoch ρ = 1, with initial radial term σ and signed dimensionless time τ, the radial term starts as σ + (1 − α)τ. The two parts nearly cancel at a turn.

For a bound orbit, |d(ρ³ᐟ²)/dτ| ≤ 3√2/2. For |τ| ≤ 1/4 this implies ρ > 1/2 over the interval. Let B be the maximum of |h| over it. Twice integrating the equation for h″ bounds the deviation from linear motion by 4τ²B. Hence

```text
B ≤ (|σ| + |1 − α| |τ|) / (1 − 4τ²).
```

Apply the local estimate only on an unreduced short arc whose starting radius is resolvably beyond the semi-major axis. This requires α − 1 to exceed the estimated uncertainty in α. For 1 − e² ≤ 2⁻⁷, check a non-tangential outward displacement or possible radial cancellation. For any shape, when the whole-radius uncertainty overlaps the starting radius, check a resolved outward start or possible radial cancellation. If the ordinary radial dot is inconclusive, use the signed expansion of the represented input products in power-of-two units. Require its leading part to exceed the low part and the underflow allowance. An exactly tangential or inward start does not activate this outward check. Evaluate the small radius increment directly. If its bound overlaps the radius rounding interval at the initial epoch, recompute its energy and radial terms from the represented inputs with compensation before deciding that growth may be invisible.

When growth can round away, bound the deviation of h from σ + (1 − α)τ by (5/2)τ²B. The bound follows from ρ⁻³ < 5 on this interval. If that estimate does not resolve the sign, retain the low parts of the linear and cubic terms in binary-scaled units and bound the higher orders. Use the retained dot expansion to scale its second-order uncertainty even when the input products are large and nearly cancel. The centered phase estimate below is a fallback. For a nearly circular signed turn, form C = α−1 directly as a paired energy residual and include its absolute uncertainty separately when dividing B by C. A required sign must be present in the returned components or the call gives `OutOfRange`.

The local velocity estimate scales its phase allowance with the short elapsed mean anomaly. It includes the error of the initial radial term using the sum of absolute component products. This keeps small motions such as a slow drift of 0.1 mm/s from the lunar surface in range. The duration limit of 1/4 selects the short estimate. No additional universal-variable root search is needed.

### Compensated radial product near apoapsis

On the ordinary outer half, refine the radial product only when the solved value is small compared with its coefficient and phase errors. Use the actual signed input duration to form B = √α σ with the sign of travel, and C = |1 − α|. The mean offset ΔM from apoapsis is M − mπ − B + atan(B/C) for an inner start and M − mπ − B − atan(B/C) for an outer start, with odd or even m respectively. Form the clock and coefficients in binary-scaled high and low parts. Compare the candidate offset with an inexpensive interval for atan from its integral before evaluating the precise series. Use the complementary angle for large arguments, halve twice, and evaluate 20 alternating terms. Include the first omitted term and second-order arithmetic errors in the bound. Circular chains remain on the inexpensive path when their endpoint cannot lie close to the apex of an eccentric orbit.

At E = π + u, ΔM = u + e sin u. For the accepted small offset, approximate −e sin u by −e ΔM/(1+e), with error at most e |ΔM|³/[6(1+e)]. These give the radial product in binary-scaled physical units. Correct the velocity along the represented radius to preserve the angular momentum before rounding. If rounding loses the resolved sign, recover the component on the largest radius axis from the radial dot. Preserve the numerator’s low part through the dependent division. One directed rounding step is available for that component. Bound the total correction in circular-speed units and by 10⁻⁸ of the final speed, and check its effect on angular momentum and the represented orbital plane. Preserve a correct original direction when the correction cannot express it. The near-escape output sign test still uses the original velocity reconstruction and can refuse its sign loss independently.

## Failure and precision

Raw vectors, tuple construction and their arithmetic use ordinary floating-point semantics. The checked operations return `astra_math::Error` on invalid inputs or numerical failure.

| Error | Meaning |
|---|---|
| `FrameMismatch`, `EpochMismatch` | Incompatible source or instant. Frame identity is checked first. |
| `NonFinite`, `ZeroDirection` | Non-finite coordinate, angle or elapsed time, or a zero axis or direction |
| `InvalidMu`, `InvalidRadius` | A required gravitational parameter or sphere radius is nonpositive or non-finite |
| `SingularOrigin` | Zero displacement from a point source |
| `DegenerateOrbit` | Rest, radial motion or unresolved angular momentum |
| `OutOfRange` | An arithmetic scale, output or requested orbital phase is outside the numerical domain |
| `NoConvergence` | No root of the time equation was established. The three sources are listed below. |

Propagation returns `NoConvergence` in exactly these situations.

* A budget is exhausted. The search allows 64 bracket doublings and then 96 root steps, which include the refinement in expm1(kx). An exactly parabolic start needs more than 64 doublings beyond about 10⁵⁷ dimensionless time units.
* No finite sample brackets the root because the scales leave the exponent range. The hyperbolic functions overflow for kx above about 709.78, and the radius ratio can exceed the largest binary64 value at durations near 10³⁰⁸.
* The bracket cannot shrink any further and its better end leaves a residual above the [rounding bound](#roots-limited-by-rounding). This occurs at speeds near 10¹⁵³ times the local circular speed, where x² is subnormal and has lost its precision.

Validate μ and the sphere radius before evaluating a field, including at the center. The gravity implementation scales by powers of two when the ordinary formula would lose a representable component. A field whose components all underflow away from the center gives `OutOfRange`. Individual components can round to zero. A transform can also report `OutOfRange` if an intermediate cross product or sum overflows.

For propagation, validate μ, finite state and time, initial radius and orbital plane even when the duration is zero. After checking for a nonzero radius, require

```text
2⁹⁴ |r × v|² > |r|² |v|²
```

on the represented components. This gives a strict angular separation above 32ε, where ε is `f64::EPSILON`. The two-body model excludes radial collisions. Rest, a radial velocity and an unresolved input plane give `DegenerateOrbit`. A valid zero duration preserves the state bits, including signed zeros. Check the same inequality on the actual returned coordinates for nonzero durations. Loss of the output plane gives `OutOfRange`.

The fast comparison leaves a factor of two in angular separation for rounding. Near the cutoff even independently normalizing two vectors can change the decision. For ambiguous comparisons expand the squared determinants and norm product into terms of four binary64 factors. Integer significands and powers of two retain every bit including subnormal components. Each product needs at most 212 significant bits. The lowest possible bit is 2⁻⁴²⁹⁶. Including the largest shift of 95 bits and five carry bits, each unsigned sum is below 2⁴¹⁹⁶. Two fixed 133-word accumulators on the stack cover this range. Compare the positive and negative sums starting at the most significant word. Equality fails the strict test.

For nonzero durations the initial radius and circular speed must be normal binary64 values and the scaled duration must be normal before period reduction. Every nonzero component of the initial position and velocity must remain normal after nondimensionalization. Exact zero components are allowed. This conservative check can reject a negligible component. It prevents accepting trajectories after a physically significant velocity has rounded to a few subnormal steps or disappeared. The radius ratio must exceed 64ε times the sum of absolute terms in its formula. A very distant asymptote can trigger this guard even with finite coordinates.

For α > 0 the dimensionless period is 2π/(α√α). Eliminate complete turns before solving long elliptic arcs. Reject more than 2²⁰ periods. Starting at half a period also reject n·64ε/α > 10⁻⁷, where n is the absolute duration in periods. The estimate accounts for the sensitivity of the period to subtraction in α near escape. These cutoffs bound the accepted domain. They cannot recover precision already lost in the initial conditions.

The ceiling concerns the elapsed turns of the represented physical input. On either side of the ceiling a rounded division can give the wrong classification. Compare an interval for n with the cap, allowing for the uncertainties in α, the time scale and arithmetic. If the interval overlaps the boundary, form the compensated gap g = 2π·2²⁰ − M from the original components. A positive gap larger than its error estimate resolves a below-cap time. A negative or unresolved gap gives `OutOfRange`. At these scales the integer half-turn index and its square are exact. Use the sign of the physical time to interpret the gap as a signed remainder, keeping the global phase condition and original local checks.

A close passage can amplify a small timing error even on the first orbit. When the radius shrinks or a turn is removed, measure uncertainty against the local orbital time scale ρ^(3/2), in initial time units. The estimate starts at 64ε |τ| using the full scaled duration. When reducing elliptic time to a remainder τᵣ, also account for the sensitivity of the removed turns to α. Use the larger of 64ε |τ| and 64ε |τ − τᵣ| / α. Reject an estimate above 10⁻⁷ ρ^(3/2) with `OutOfRange`. At an exact return check with ρ = 1 before returning the original state. A physically requested zero duration has no removed turns. The estimate addresses time uncertainty at the endpoint. Other rounding errors can still accumulate.

Compute nearby differences in a common local frame before adding a distant origin. At 149597870700 m the binary64 spacing is 2⁻¹⁵ m. Adding 0.01 m and subtracting the origin recovers 0.010009765625 m. Converting both absolute positions to binary32 before subtracting recovers zero. An inverse cannot reconstruct these lost bits. An inverse velocity may suffer further cancellation between large translational and angular terms.

These are floating-point results. Errors depend on the scale, the resolution of the inputs and the conditioning of the orbit. Accuracy budgets in the tests belong to specific fixtures. The API does not guarantee bitwise identity across platforms, long-term integration accuracy or a stable binary layout.
