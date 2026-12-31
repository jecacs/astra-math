# Testing geometry and motion

Start in the package root with the toolchain named in the [README](../README.md). All four modules are always available. The integration tests use only the public library and inline fixtures. The historical research directory is optional.

## Adding a behavior

1. Write a physical prediction in a specified basis, at a specified instant, with units and an error budget. Derive a direct answer without calling the function under test. Choose at least one plausible wrong answer outside the budget.
2. Run the exact test, for example `cargo test --locked --test public_api release_from_a_rotating_arm_into_a_circular_orbit -- --exact`. Confirm that one numerical assertion fails for the anticipated reason. If a general implementation already passes, perturb a disposable copy to prove the assertion discriminates. Keep the unmodified passing implementation.
3. Implement a general solution. Run the focused case, the full suite and the heap checks. Refactor and run them again. Compare timing on the same host and inputs before retaining a performance change.

Reject non-finite quantities before computing an error or aggregating a maximum. An energy test alone accepts an unchanged orbit. A forward and inverse transform with mutually cancelling mistakes can also pass a round trip.

## Independent examples and budgets

[Moving frames](../tests/frames.rs) use a componentwise absolute tolerance of 10⁻¹² in metres, m/s, rad/s or dimensionless components as appropriate. These small examples combine a few operations on values of order 1 to 100. Verify the following directly.

* **Fixed offset.** An origin moving at (3, 0, 0) m/s and spin (0, 0, 0.1) rad/s give a fixed point at (20, 0, 0) m velocity (3, 2, 0) m/s. Missing and reversed cross products give (3, 0, 0) and (3, −2, 0) m/s.
* **Free vector.** Rotate +π/2 about Z with o = (100, −30, 5), u = (13, 17, 19), ω = (2, 0, 0). For p = (2, 3, 4), v = (5, 7, 11) the rotated displacement is (−3, 2, 4). Position becomes (97, −28, 9) and velocity (6, 14, 34). Crossing the translated point gives the wrong velocity (6, 4, −26).
* **Nesting.** First rotate the same input +π/2 about X with o = (3, 5, 7), u = (2, 3, 5), ω = (0, 1, 0). Expect (5, 1, 10) and (10, −8, 10). The Z transform above then gives (99, −25, 15) and (21, 7, 39). Require the composed transform to match. Its inverse maps a stationary point at the destination origin to (27, −12, −95) and (−17, −57, −10).
* **Scale.** At the distant origin in the [precision example](design.md#failure-and-precision), use half the global spacing (2⁻¹⁶ m) for the recovered local offset. This limit assumes the origin is exactly representable and the only rounding of interest is the addition. Early global binary32 conversion loses 0.01 m, far outside that budget.

[Gravity](../tests/gravity.rs) uses μ = 125 m³/s² and displacement (3, 4, 0) m. Expect (−3, −4, 0) m/s² for a point source. Doubling the displacement quarters the acceleration. Inside a 10 m uniform sphere expect (−0.375, −0.5, 0) m/s². At fractions 0, 1/2, 1−δ, 1, 1+δ and 3 of the radius, multiply 1.25 m/s² respectively by 0, 1/2, 1−δ, 1, 1/(1+δ)² and 1/9. With δ = 10⁻⁹ the 10⁻¹² m/s² component budget resolves the change on either side. Require inward direction and distinguish the singular point source from the sphere center.

[Two-body motion](../tests/kepler.rs) starts along +X with tangential velocity along +Y. Compare **both** Euclidean position and velocity errors. For μ = 4.282837 × 10¹³ m³/s², r = 3789500 m, v = √(μ/r) and T = 2πr/v, require (0, r, 0), (−v, 0, 0) at T/4 within 10⁻³ m and 10⁻⁶ m/s. At 10T require return within 10⁻² m and 10⁻⁵ m/s, allowing for phase error over many revolutions.

For unit initial radius the following planar values have zero Z components. Use 10⁻⁸ m and 10⁻⁸ m/s as strict norm limits. The same budgets cover the long ellipse at 10.5 periods and 1000 subdivisions. Check the direct and subdivided endpoints against apoapsis and each other.

| Orbit | μ | Initial speed | Seconds | Final position | Final velocity |
|---|---:|---|---|---|---|
| Ellipse | 1 | √1.5 | 2π√2 | (−3, 0) | (0, −1/√6) |
| Hyperbola | 1 | √3 | 2√3 − acosh(2) | (0, 3) | (−1/√3, 2/√3) |
| Parabola | 2 | 2 | ±4/3 | (0, ±2) | (∓1, 1) |
| Below escape | 2 | 2(1−2⁻²⁰) | 4/3 | (−0.0000007629400767790, 1.9999969482415742398) | (−1.0000009536751531418, 0.9999967575051570190) |
| Above escape | 2 | 2(1+2⁻²⁰) | 4/3 | (0.0000007629388294720, 2.0000030517571992416) | (−0.9999990463265203284, 1.0000032424905085891) |

For a parabola use t = D + D³/3, p = (1−D², 2D) and v = (−2D, 2)/(1+D²). The neighboring states follow independently from the true anomaly half-angle D. For initial speed w, integrate dt/dD = (2/w)(1+D²)/(1+(4/w²−1)D²)² from zero, then divide (1−D², 2D) by 1+(4/w²−1)D² and differentiate with respect to time. Both neighbors differ from the parabola by more than the tolerances. Test signs of specific energy ε = |v|²/2 − μ/|r| and compare its change near zero to an absolute budget scaled by μ/|r₀|. Never divide by the parabolic energy. Check the angular momentum vector r × v, reverse time and a wrong elapsed time independently.

## High-speed passes and long escapes

The following three-dimensional examples use SI units. The first four start on +X and have zero Z components. For each row, also negate the initial velocity and duration. The final position must be unchanged and the final velocity must reverse. Compare finite position and velocity independently with Euclidean error at most 10⁻⁸ of the corresponding reference norm.

| μ | Initial radius | Initial velocity | Seconds | Final position | Final velocity |
|---|---:|---|---:|---|---|
| 10⁵ | 10⁹ | (−10000, 0.1) | 300000 | (−2000000000.0260653, 29600.000000233536) | (−10000.0000000148, 0.09800000000010953) |
| 10³ | 10⁸ | (−10000, 0.5) | 30000 | (−200000000.00022885, 14999.200000010318) | (−10000.0000000015, 0.49996000000005625) |
| 1 | 1 | (−2048, 0.0001) | 3/2048 | (1.8389875004177656, −0.7862259436919927) | (1883.1168139871952, −805.0925815553403) |
| 1 | 1 | (−2048, 0.00012) | 3/2048 | (1.7721744774769927, −0.9270511667985623) | (1814.7005231923108, −949.2971142494257) |

The two large passes allow about 20 m and 2 m of position error respectively. The nearly radial cases also test the orientation of the orbital plane. Require (r₀ × v₀) · (r × v) > 0. Comparing only the magnitudes misses a reversal. Check relative vector error in angular momentum to 10⁻⁶ for these inputs. At a nearly collinear endpoint, products of order 10³ cancel to give a difference of order 10⁻⁴. Test a rotated, oblique example separately with the absolute budget 16ε (|r₀| |v₀| + |r| |v|), where ε is binary64 machine epsilon. That budget covers rounding of both determinants. The sign must still agree. Compare absolute change in specific energy to 10⁻¹⁰ max(μ/|r₀|, |v₀|²).

For a long escape, take μ = 1, r₀ = (1, 0, 0), v₀ = (0, 1 + δ, 1 − δ) and δ = 2⁻²⁷. The exact squared speed is 2 + 2⁻⁵³. Rounding it to a single binary64 value gives 2. At 10²⁷ s the expected position is approximately (−1.059764388486691 × 10¹⁹, 111759189647.9201, 111759187982.57841) m and velocity is (−1.0545663737091387 × 10⁻⁸, 1.111166638870436 × 10⁻¹⁶, 1.111166622312763 × 10⁻¹⁶) m/s. Apply the same relative state limits. Since the initial specific energy is δ², the speed must also be at least √2 δ m/s. This separate check catches a falsely parabolic trajectory even if the absolute energy difference is small. Test a neighboring perturbation and a one-second control.

### Outward motion near the angular resolution limit

Use p₀ = (6, 3, 2) m, v₀ = (2, 1, 2) m/s, μ = 31.49999624490738 m³/s² and Δt = 2.9332034639897562 × 10²⁰ s. For reproducibility the tests use the exact binary64 bit patterns `0x403f7fffc1000000` and `0x442fcd4669f1b2f1`. The endpoint has an angular separation of about 128ε, above the 32ε limit. Both closest anomaly values alone give a time residual slightly larger than 8ε. Require a computed state for the requested time and the adjacent binary64 times, including mirrored velocity and time, and power-of-two changes of physical scale.

The central position is approximately (1.0616994742599874 × 10¹⁷, 5.308497371299937 × 10¹⁶, 2.796737884440814 × 10¹⁷) m. Velocity is approximately (3.619590270713579 × 10⁻⁴, 1.8097951353567896 × 10⁻⁴, 9.534755815259953 × 10⁻⁴) m/s. Check both direct norms and the oblique angular momentum budget above. Reversing the direction of motion must reverse the angular momentum.

### Deriving the reference states

Work with the exact binary64 inputs at higher precision. For a hyperbola, use the positive semi-major axis magnitude a = μ/(|v₀|² − 2μ/|r₀|), angular momentum h = r₀ × v₀ and eccentricity vector e⃗ = (v₀ × h)/μ − r₀/|r₀|. Let e = |e⃗|, P = e⃗/e and Q = (h/|h|) × P. Determine the initial hyperbolic anomaly from e sinh H₀ = (r₀ · v₀)/√(μa). Solve by bisection for H.

```text
e sinh H − H = e sinh H₀ − H₀ + Δt √(μ/a³)
r = a [(e − cosh H)P + √(e²−1) sinh H Q]
v = √(μ/a) [−sinh H P + √(e²−1) cosh H Q] / (e cosh H − 1)
```

Check convergence of the independent reference under increased decimal precision before rounding to binary64. The permanent Rust tests embed their expectations and need no external oracle.

### Resolution controls

A fast pass can require a tighter timing check than one based on the gravitational time scale alone. Use μ = 2⁻²², p = (2³⁰, 0, 0) and v = (−16384, 2⁻²⁶, 0). At 65536 s the radial distance is approximately 0.0009765625 m. The point crosses that distance in about 5.96 × 10⁻⁸ s. The ratio of estimated time uncertainty to that interval is about 0.015625. A finite result with correct energy and plane orientation can still miss the local position target. At 65536.0625 s the ratio falls to 1.49 × 10⁻⁸. Require the resolved position (−1024, 0.0009765615686774254, 0) m and velocity (−16384, −1.490116119384088 × 10⁻⁸, 0) m/s to the same relative limits. Repeat with signs of time and both velocities reversed.

For an exact oblique parabola choose m = 20000 or 20001, R = m² + 1, p₀ = (m² − 1, 2m, 0) m, v₀ = (0, 0, 1) m/s and μ = R/2 in SI. The Pythagorean identity gives |p₀| = R exactly, although the rounded squared components can have nonzero errors. At Δt = ±10³⁴ R √2, use the actual binary64 duration to solve D + D³/3 = Δt/(2R) independently. With P = p₀/R and Q = v₀ in these numerical units, compare both states against

```text
p = R [(1 − D²)P + 2D Q]
v = (Q − D P)/(1 + D²)
```

Check neighboring nonzero energies independently. An answer rounded to zero after summing squared components is insufficient evidence of an exact parabola.

### Distinguishing exact energy from useful precision

For μ = 1, p = (1, 0, 0) and v = (2⁻ᵏ, 1, 1), the exact value of α is −2⁻²ᵏ. At k = 600 the radial square is too small to store even as a subnormal. Test the negative exact-zero certificate separately from the returned trajectory. At k = 100 and k = 600 the independently derived states at 10³⁵ s agree when rounded to binary64. Require the numerical answer, with both time signs. At k = 39 the perturbation materially affects the result. The expected x coordinate is about −3.95627 × 10²³ m instead of −3.55689 × 10²³ m. These cases distinguish resolving an arc from replacing every small energy with zero. Keep the 10⁻⁸ relative limits for position and velocity and the angular momentum and energy checks above.

## Resolving the first apoapsis

At μ = 1, use r₀ = (1, 2⁻²⁶(1 − 2⁻²⁰), 0) and v₀ = (1, 1 − 2⁻⁵³, 0) in SI units. Form α and the period from the exact binary64 components using extra precision. Here α ≈ 4.2351627170341024 × 10⁻²². The rounded eccentricity alone cannot distinguish the orbit from a parabola. Specify seconds by their binary64 bits.

| Time bits | Expected result |
|---|---|
| `46af19a6e42b933d` | Outward motion near 0.4375 turns. Position (6.969779299358782 × 10¹³, 4.6767059223731414 × 10²¹, 0) m and velocity (3.0091943414648534 × 10⁻²⁰, 2.033510156930541 × 10⁻¹², 0) m/s. |
| `46b1c583f018e66b` | Immediately before half a turn. A resolved state would have velocity (−2.1175813269622069 × 10⁻²², 3.0409089441345076 × 10⁻²⁷, 0) m/s. Expect `OutOfRange` when the available precision cannot certify the phase. |
| `46b1c583f01b1f1c` | Inward motion in the ideal orbit. At 0.500000000014551872 turns the phase policy requires `OutOfRange`. |
| `46b3fe346e1c033a` | Beyond the half-turn boundary. Require `OutOfRange`. |

For independent predictions solve the classical ellipse equation E − e sin E = M₀ + Δt √(μ/a³) in a basis aligned with the eccentricity and angular momentum vectors. Include the starting anomaly in M₀. Evaluate the direct state at increasing precision until both reference vectors and the sign of r·v agree. Compare the finite position and velocity separately to 10⁻⁸ relative Euclidean error and check the radial sign independently. A large radius can agree while the velocity points the wrong way. Reverse both velocity and time to obtain the same position with negated velocity. Reversing time alone tests the other side of the starting epoch.

Probe the turning point from both a moving radial epoch and a tangential start. For μ = 1 and r₀ = (1, 0, 0), choose v₀ = (1, w, 0) or (0, w, 0). In the first family e sin E₀ = √α and e cos E₀ = 1 − α. In the second the initial mean anomaly is zero. Compute the time to apoapsis from π − M₀ with the exact represented inputs. Test the sign separately just before and just after this event. At offsets of ±10⁻⁸ radians in mean anomaly the tested neighbors must give accurate states. The checks include velocity and time reversals and values on both sides of the energy refinement threshold.

A time one representable step away can reverse the radial sign even when the velocity vector still meets its norm budget. At unit radius and μ, set the tangential speed bits to `3ff69f2ba05d794b`. For time bits `40f8411e1f5dfeb5`, the represented time lies about 5.83 × 10⁻¹² s after the turning point. The reference r·v is −2.9135778666082983 × 10⁻¹⁵ m²/s. At the previous time step it is positive. Compare both neighbors and reverse time and velocity together. A sign error is visible even if rounding the angle to π looks harmless.

Test the scope of the turning-point check separately. Start at (1, 0, 0) m with (0.03125, 1.25, 0) m/s and unit μ. Time bits `410a9842040b63c9` advance the orbit by about 10,000.402 turns. Both period and local resolution checks permit the result. Require the outward state with r·v near 0.3221923570 m²/s, accurate vectors and the mirrored solution. The long duration cannot by itself justify a rejection.

For oblique axes, determine the expected radial sign before rounding the two reference vectors to binary64. At μ = 3.75, r₀ = (5, −3, 7) and v₀ = (0.375, 0.625, 0), the initial dot is exactly zero. The time with bits `4052aae40c06b207` is slightly less than half the represented orbit's period. The physical dot is positive (about 8.74 × 10⁻¹⁷ m²/s) while the dot of the independently rounded reference vectors is negative. Check the actual returned coordinates with compensated products and keep the high-precision reference direction. Check both signs of elapsed time and require successful neighbors at offsets of ±10⁻⁸ turns.

### Later turning points

A valid elapsed phase does not establish that the local velocity can be resolved. With μ = 1, r₀ = (1, 0, 0), v₀ = (w, 2⁻⁴⁵, 0), take w from bits `3ff6a09e393dfed2` and seconds from `421aa844a802c494`. The duration is about 1.4999999999753 periods. The reference velocity is (6.03524917166041 × 10⁻²⁰, 6.776263580855075 × 10⁻²¹, 0) m/s. A result can meet the energy, angular momentum and position checks yet move inward. Require an accurate outward state or a justified `OutOfRange` when the signed velocity cannot be resolved. Repeat with w bits `3ff6732f8d0e2f77` and time `409aa65fa8452d30`. Check resolved neighbors on both sides where permitted by the local time rule. In the first family a small increase in time can change the number of periods removed from one to two, activating that rule.

Also start at (1, 0, 0) m with velocity (−0.75, w, 0) m/s and unit μ. For w bits `3ff32d43594960a5`, the initial estimate of α rounds to 2⁻¹⁰ even though the exact value is slightly smaller. Both times `40f9220515ba1dec` and `40f9220515cfb4b4` must compute. Check the outward and inward directions respectively, then use the next representable w and its corresponding times. The policy on resolved states must survive that change in arithmetic.

For a slow tangential start at unit radius with μ = 1, use speeds 2⁻²⁰ and 2⁻⁴². Short steps such as 10⁻⁶ s must preserve the initial inward acceleration. A separate 2⁻⁴² case at time bits `40a1c5831add62e4` rounds to an apparent 1,024 periods. The expected radial speed is about 7.43564 × 10⁻¹⁴ m/s. Returning the initial velocity would miss about 31% of the reference speed. Check signed time, nearby resolved arcs and an ordinary circular full-turn return separately.

Check tangential returns near 1.5, 2.5 and 10.5 periods. For unit μ and radius, speed bits `3ff69f2ba05d794b` and time bits `411230d697867f08` give an inward state. The preceding representable time is on the other side. Require the physical sign in both cases. Finally repeat the folded-zero experiment with radial velocity −2⁻⁴⁴ and transverse velocity 2⁻⁴² m/s. A nominal identity would miss the reversal. A second family with 2⁻¹⁰ m/s transverse speed checks that the velocity test depends on the actual phase, including after 524,288 turns.

The same issue can occur with a nonzero folded time. At unit μ and radius take v₀ = (0, 2⁻¹², 0). Time bits `40d5b19a9a907329` and `4140f2c0c8c0d9f8` span approximately 10,000 and 1,000,000 turns. Both endpoints still move outward. The direct expected x velocities are 1.489075375349703 × 10⁻¹² and 1.6345945276333715 × 10⁻¹⁰ m/s. Check position and velocity separately and compare the sign of the physical radial motion before rounding reference coordinates. For the independent scalar check an apoapsis start has E₀ = π. The eccentric anomaly increment z from the nearest outer apsis solves z + e sin z = M − 2Kπ. Form M and the remainder using extra precision on the supplied binary64 values.

### Elapsed-turn ceiling

Compute turns from the exact represented position, velocity, μ and signed duration. At unit radius and μ with tangential speed 1 − 1/1024, seconds with bits `41590f2ff117af47` are above 2²⁰ turns by about 6.519 × 10⁻¹² turns. Require `OutOfRange` there and a computed state at the preceding representable duration. For tangential speed 1 − 2/1024 and time bits `4158fc80999a8ee7` the true count is about 4.809 × 10⁻¹¹ turns below the ceiling. This neighbor must compute. Check both directions, state vectors and the independent phase policy.

Also check an eccentricity near 0.44. For r₀ = (1, 0, 0), μ = 1, v₀ = (−2⁻⁹, 1.2, 0) and time bits `411b7412e368519a`, the physical r·v is about −5.9068 × 10⁻¹³ m²/s. The position and velocity error limits alone can admit an outward result. Test radial direction and require accurate states on both sides at time offsets ±2⁻²⁰ s and ±0.001 s.

A nearly tangential start can still shift the physical apex. With μ = 1, r₀ = (1, 0, 0) and v₀ = (−2⁻⁴⁶, 1.00001, 0), time bits `40a8851726b898f7` place the trajectory just before apoapsis. The expected radial dot is about +2.945 × 10⁻¹⁸ m²/s. The small nonzero radial term matters even though the transverse speed is close to circular. Check the physical sign, both vectors and nearby times independently.

### Returning to apoapsis in small steps

For μ = 1, r₀ = (1, 0, 0) and v₀ = (0, √1.5, 0), compare propagation over 21 half periods with 1,000 equal steps over the same time. Each half period is 2π√2. Both endpoints must agree with the analytical apoapsis at (−3, 0, 0) with velocity (0, −1/√6, 0) to 10⁻⁸ in each vector. The last short arc begins with the rounded result of 999 steps. Use that actual represented state for its independent direction check. The analytical endpoint of the ideal long arc cannot determine the direction of this short arc.

### Short arcs with unobservable radius growth

Take μ = 1, r₀ = (1, 0, 0) and v₀ = (2⁻²⁶, 2⁻¹², 0). Duration bits `3e50000010000011` give an inward radial dot of approximately −1.102904065 × 10⁻²⁴ m²/s. With initial x velocity 2⁻²⁷ and bits `3e40000010000010`, the dot is about +2.757284568 × 10⁻²⁵ m²/s. The endpoint radius can round to its starting value. Repeat for transverse speed 1/16 at `3e50101010101011` and `3e40101010101010`, where the dots are about −8.789 × 10⁻²⁵ and +3.797 × 10⁻²⁵ m²/s, reversing both velocity and time and rescaling the inputs.

These starts lie at α ≈ 2, far from escape. Require the physical sign of r·v on success, in addition to the vector limits. `OutOfRange` is permitted at the central instants when that sign cannot be resolved and represented. Four representable durations away on either side, require successful states with the two physical signs. Take the physical dot from an independent conic before rounding its vectors, then test the dot of the represented output components separately. An oblique start at α = 1.9995, moved by 1.2 × 10⁻¹⁵ s, has a physical dot of about −3 × 10⁻³⁵ m²/s. Check that it computes with the physical sign and within a few roundings of both vectors.

For μ = 1, r₀ = (1, 0, 0) and v₀ = (2⁻²⁴, 0.5, 0), time bits `3e7555555555555b` give a positive physical dot of 1.0060967154 × 10⁻²² m²/s. Test this case, a non-axis-aligned short turn and an oblique odd-half-turn arrival against the independent conic. The signed check must catch the wrong side even when both vectors pass. Keep the 0.1 mm/s lunar drift and the nearly circular arrival whose resolved radius grows by about 1.26 × 10⁻¹⁵ of its initial value as controls for over-restriction.

For an oblique start use μ = 27, r₀ = (1, 2, 2) and velocity bits `3fffae147ae147ae`, `3fefae147ae147af`, `bfffae147ae147ae`. The exact initial dot is 2⁻⁵² m²/s although its ordinary uncertainty interval covers zero. At duration bits `3cd65579ecd8b140` the physical dot is about +1.84094 × 10⁻³³ m²/s. The immediate lower and higher time neighbors have physical dots of opposite sign. Accept an accurate signed state or `OutOfRange` at these tight epochs. Require signed successes at one eighth and 32 times that duration, and check exactly tangential and inward one- and two-ULP velocity variants. Repeat after rescaling length by 2⁻³⁰⁰, speed by 2²²⁵ and time by 2⁻⁵²⁵. Check the original and time-reversed states.

For an independent check of the direction, define σ as the initial radial velocity in circular-speed units and b = √α σ. Starting outside the semi-major axis and moving outward, the positive dimensionless time to apoapsis is (atan(b/(α − 1)) + b) / (α√α). Compare in higher precision using the exact supplied floating-point values. The relative position and velocity error limits still apply individually.

Also test ordinary short motion from an outer tangential start. At unit radius and μ with initial velocity (0, 0.95, 0), a duration of 0.2 s gives an inward state. Require the same direction for (0, 0.9999999999, 0) at 0.001 s. Reversing both time and velocity must reverse the physical radial sign. An absolute bound that ignores the small amplitude of this motion can incorrectly reject these inputs.

### Returning below the starting radius

With unit radius and μ, start at (1, 0, 0) with velocity (0.093, 0.5, 0). Time bits `3fcff2d783130561` are just past the second crossing of the starting radius. The physical radial dot is about −0.09300000741351 m²/s. The time to the second crossing is twice the time to apoapsis given above. Require a computed state on both sides of this crossing, after reversal of time and velocity, and across the change of numerical method at dimensionless duration 1/4. The conservatism of a local expansion alone cannot justify refusal.

### Exact energy classification near escape

At μ = 0.20662090516111833, r₀ = (1, 0, 0) and v₀ = (0.6071781207643284, 0.06139566007911035, 0.2), the represented inputs give α − 2⁻⁸ ≈ −3.34834 × 10⁻¹⁷. The ordinary velocity dot puts α above the threshold. For duration bits `40dba4ec3a4277ed`, the physical r·v is +5.2904649722 × 10⁻¹⁵ m²/s. Check sign or `OutOfRange` near the center and require signed successes at ±1 µs. Increasing μ by one binary64 step gives a resolved α above the threshold and a valid state at its nearby apoapsis. Independently, use r₀ = (1321447, 1454357, −1758198) m, v₀ = (1228.875, 21.625, 1614.875) m/s and μ = 5440323791577.779 m³/s². Here α − 2⁻⁸ ≈ +2.324066 × 10⁻¹⁸. Require success at 23622172.72864325 s and both ±1 and ±32 representable neighbors, reversing velocity and time as well. A raw classification or one with an allowance on already rounded α can incorrectly refuse this window. Check the inclusive limit using μ = 3 and v₀ = (2.375, 0.3125, 0.5) at unit radius, which give exact α = 2⁻⁸. Run both signs of elapsed time and permute the components. These cases distinguish errors in energy classification, vector resolution and the sign of the actual returned dot.

## Arriving at an apsis

Nothing is ill-conditioned at the apsis of an ordinary orbit. Only the sign of r·v is undefined there. The [apsis tests](../tests/kepler_apsides.rs) require a state at the exact binary64 time of the event, one, 40 and 2,000 representable steps away, and at ±10⁻⁹ and ±10⁻⁶ s. Use both apsides, starts away from an apsis, tilted bases and both signs of time. For an Earth orbit with μ = 3.98600435507 × 10¹⁴ m³/s² start at (7000000, 0, 0) m with (200, 7500, 0) m/s. The next periapsis is at 3951.1230447381377 s, more than half a period ahead. Expect (−2818050.3183488552, −6100385.893176042, 0) m and (7092.511276389941, −3276.358907504729, 0) m/s.

Slow and steep ballistic starts are ordinary too, although their orbits are almost straight lines. The two rows of each start are its first and second apoapsis. The state is given in the starting basis with r₀ along the first axis. The Earth start is at 6371 km. The lunar ones, with μ = 4.902800118 × 10¹² m³/s², are at 1737.4 km except for the last at 50,000 km.

| Start velocity (m/s) | Time (s) | Position (m) | Velocity (m/s) |
|---|---:|---|---|
| Moon (50, 50) | 30.82954019934134 | (1738169.941309967, 1541.248954280285) | (−0.0443157194639719, 49.977812660236445) |
| | 2331.4230445417375 | (1738169.941309967, 1541.2489542802919) | (−0.04431571946419165, 49.977812660236445) |
| Moon (300, 100) | 189.38627906432728 | (1765555.0537295481, 18836.48596617494) | (−1.0497544979790998, 98.39411461407862) |
| | 2549.3673733485825 | (1765555.0537295481, 18836.48596617495) | (−1.049754497979316, 98.39411461407862) |
| Moon (300, 145) | 190.13978409395136 | (1765554.7345542759, 27420.40997263799) | (−2.215514773797147, 142.65332291733571) |
| | 2557.178344303026 | (1765554.7345542759, 27420.40997263799) | (−2.2155147737971785, 142.65332291733571) |
| Earth (1500, 400) | 156.89449508181497 | (6487658.824073017, 62376.52179313771) | (−3.776353139210032, 392.77103086415855) |
| | 1999.1360861045807 | (6487658.824073017, 62376.521793137734) | (−3.7763531392104492, 392.77103086415855) |
| Moon (5, 10), from 50,000 km | 2552.6002988637524 | (50006374.71504297, 25524.916038970016) | (−0.005103680414439844, 9.998722614430505) |
| | 357597.3892441301 | (50006374.71504297, 25524.91603897025) | (−0.005103680414485872, 9.998722614430505) |

Around the first apoapsis of the last start, every offset of a power of two representable steps up to 2¹⁵, about 15 ns, must compute. Then sample any direction from the surface to 500,000 km at 1% to 140% of the local circular speed. Every arrival at the first apoapsis and around it must compute.

Compare position and velocity separately with these limits. They apply to the represented inputs in any basis.

| Case | Position | Velocity |
|---|---:|---:|
| Circular starts of 1/60 and 1000/60 s, quarter turns around the Earth and the Moon, lunar transfers | 0.001 m | 10⁻⁶ m/s |
| 10 and 10.25 turns around the Earth and the Moon, transfer from 6771 to 384400 km | 0.01 m | 10⁻⁵ m/s |
| Slow and steep starts around their apoapses | 0.001 m | 10⁻⁶ m/s |
| Solar quarter, 10 and 10.25 turns, transfer from 1 to 1.524 au | 1 m | 10⁻⁵ m/s |
| Other resolved arcs | 10⁻⁸ relative | 10⁻⁸ relative |

A basis can decide between success and refusal if a test on r·v is misapplied. Rotate a lunar transfer from 1837.4 to 1937.4 km by every whole degree and require the opposite apsis each time. Feed 2,400 steps of 1/60 s around the Earth back into the propagator in four directions. Rounding makes such an orbit slightly eccentric, so it passes turning points constantly. Hold the drift of radius, energy and the angular momentum vector to 4ε per step.

### Where the signed certificate applies

The [design](design.md#where-the-radial-direction-is-certified) requires a certified radial sign for bound starts near escape with α = 2 − |r₀||v₀|²/μ ≤ 2⁻⁸ at endpoints beyond the semi-major axis. The examples in this guide that depend on this check have α between 5 × 10⁻⁸ and 1/500.

Pin the limit from both sides. At unit radius and μ use |v₀|² = 2 − α and send between 0.1% and 99.99% of it into the transverse direction, with the radial rest inward or outward. At α = 2⁻⁸(1 + 10⁻⁶) every arrival at the exact apoapsis time must compute. At 2⁻⁸(1 − 10⁻⁶) each must return `OutOfRange`. Offsets of 10⁻⁶ of the elapsed time must compute on both sides with the physical direction. Repeat with 0, 1, 7 and 40 whole turns before the event.

Below the limit accept a refusal or the physical direction of the returned components, and require some refusals. A certificate that never refuses is not checking the sign. Compute r·v from exact products, since its rounded value can have the wrong sign. Include tangential departures below α = 2⁻¹⁰. They use the general estimate, and without its sign test more than a third of their exact arrivals would move the wrong way. For μ = 1 and r₀ = (1, 0, 0) take a tangential speed with bits `3ff6a01f53f4b342` at time bits `411e37c38f41ee99`, and `3ff6a09daced43d4` at `41d11f302e63b602`. Both states still move outward, with r·v = 2.667 × 10⁻¹⁵ and 1.155 × 10⁻¹³ m²/s. For a case that no paired arithmetic can sign, choose a nearly tangential start whose tiny radial component moves the apoapsis onto the represented time. With velocity bits `bd07e0e835fc4c02` and `3ff69bc9bcef987b` and time bits `40cfde4119c83c2a` the physical r·v is about −10⁻³³ m²/s.

Arrivals at a periapsis need no sign, so starts near escape must compute there. Eccentricity alone is no reason to refuse either. Test it up to 0.99999 from starts outside the near-escape range.

### The velocity limit

The [guard tests](../tests/kepler_guards.rs) cover endpoints whose position is right and whose velocity is not. With unit radius and μ, velocity bits `3ff69e409ea715ca` and `3d4848ba527ea573` and time bits `40e73b00083e86ca`, the reference is (1224.2165314929393, 2.986124294010207 × 10⁻¹⁰) m and (−1.8991096252535187 × 10⁻¹⁴, 1.4094635604122399 × 10⁻¹⁶) m/s. Without a limit on the estimated velocity error the answer is wrong by 11%. Other cases go wrong by more than 10⁻⁸ if the limit is loosened to 10⁻⁷ or 10⁻⁶, or if ordinary ellipses are exempt after many turns. Accept a refusal or a velocity within 10⁻⁸, and require the resolved parts of the same orbits to compute.

The limit covers the whole outer half of the orbit and not only the neighborhood of apoapsis. After 884,168.8 turns the start (0.7187534345753436, 0.42017594068655323, 0.5539365298969887) m, (−1.0451320426230657, −0.3787450573601936, −0.5364504344363372) m/s with unit μ and time bits `41701bcfeb9b9ce4` ends 1.45 semi-major axes from the center. Its velocity would be wrong by 1.2 × 10⁻⁸.

The [short-arc estimate](design.md#short-motion-near-a-radial-turning-point) also covers radial cancellation from a start resolvably beyond the semi-major axis. With unit radius and μ, velocity bits `3e3c00581118225f` and `3b92af5a16f69cb6` and time bits `3e3c005811182253`, the radial motion cancels to a remainder far below the rounding of its two parts. Without a check the velocity is wrong by 1.9 × 10⁻⁴ of its size. The estimate has to scale with the motion. A drift of (10⁻⁴, 10⁻⁴) m/s from the lunar surface at 1737.4 km reaches its apoapsis after 6.156805677061497 × 10⁻⁵ s and must compute there.

Arcs with 1 − e² > 2⁻⁷ and no removed period skip the general velocity estimate. The local short-arc estimate can still apply. Sample them just outside that boundary, from starts near periapsis where the energy is least certain, and require a relative velocity error below the derived bound of 6 × 10⁻¹⁰. After many turns a tangential start can be limited by the phase policy alone. The [design](design.md#elapsed-phase-and-velocity-near-apoapsis) names all cases and derives a bound from the time limit, 10⁻⁷/√(2 − r/a) of the speed. Test such arcs against that bound and against the effect of one rounding of each input. With unit μ, r₀ = (1, 0, 0), tangential speed bits `3ff69f2bf3593898` and time bits `41c157100b78e8a2`, expect (−2000.7498367131943, 3.5924834150104604 × 10⁻⁵, 0) m and (−1.2699759297549155 × 10⁻⁸, −0.0007066651952033645, 0) m/s. The call computes, and its velocity error of 3.3 × 10⁻⁸ is part of the present behavior. A radial speed of 10⁻¹² must bring back the refusal.

## Flybys at the limit of rounding

The [flyby tests](../tests/kepler_flybys.rs) start with four slow passes that leave no iterations to blame. For μ = 4.902800118 × 10¹² m³/s², (20000000, 0, 0) m and (−755, 235, 0) m/s, the state after 39915 s is (1272635.5332603431, −19731851.080166265, 0) m and (285.98606143430464, −741.0089932103626, 0) m/s. Require it and its neighbors at ±1 s within 0.001 m and 10⁻⁶ m/s. Add cases across the whole series range, down to kx = 0.78, so that moving the refinement threshold cannot pass for a solution.

Test false refusals separately from wrong answers. One test requires every ordinary flyby and transfer return in a fixed list and sample to compute. Another compares each computed state with the reference. Near a very small periapsis the same root error can exceed the local time scale. Require `OutOfRange` there, since no budget is exhausted. The same holds for bound falls that end close to the center. With unit μ and r₀ = (1, 0, 0) use the velocity bits `bfe47b9f05607b67` and `3e71cf626c6ae277` at time bits `3fe6426fa05d9f52`, and `bff5bcbbe464240e` and `3e807e123492e74a` at `3fdee5fd480b0081`.

Of two adjacent anomalies around a root, both can meet the rounding bound. The one with the smaller residual must be returned. For velocity bits `bff97445d9adaa2c` and `3fa8e0ae333c49a5` at `3feb77d070a01e89` it is within one input rounding of the exact position and the other end is not. The module's own tests check the choice on a run of 400 adjacent pairs. They also check that a residual above the rounding bound, a one-sided bracket and a spent refinement budget still give `NoConvergence`, and pin the limits of 64 doublings, 96 root steps and 20 series terms.

The clock itself limits a fast pass. A start at (2³⁰, 0) m with (−16384, 2⁻²⁶) m/s and μ = 2⁻²² m³/s² is closest to the center at 65536 s. The allowance of 64ε of that duration equals 10⁻⁷ of the time to cross the final radius 9.313 ms after the passage. Require `OutOfRange` at 0.9 times this offset and a state at 1.1 times.

## The separate reference

[`kepler_oracle.rs`](../tests/kepler_oracle.rs) solves Kepler's equation for the eccentric or hyperbolic anomaly in double-double arithmetic, in the basis of the eccentricity and angular momentum vectors. It uses no universal variable and no code of the library. Its own tests compare it with endpoints that a third program computed at 500 and 900 bits, stored as a binary64 value and its remainder. One of them starts nearly radially at 4 × 10⁻¹⁰ of the circular speed, where the semi-minor axis almost vanishes. It also reports how far the exact endpoint moves when each input is rounded once. Use that conditioning to judge an error in cases where a fixed limit would be arbitrary.

## Extended qualification

```sh
cargo test --locked --release --test kepler_extended -- --ignored --nocapture
```

These tests are ignored by default. In release mode they take about half a minute on a large desktop processor and print the seeds, populations, conditioning ranges, worst errors and first failure.

* Sixteen circular chains of 1,000,000 steps each, around the Earth and the Moon at 1/60 and 1 s. Every step must compute. The drift bounds assume 8ε per step in a constant direction. They are loose and give no accuracy guarantee for chained steps.
* The named transfers and arrivals at both apsides in 2,560 random bases per case, with no refusal. Eccentricities reach 0.99999.
* 1,290,240 arrivals at and within 10⁻⁶ s of the first apoapsis from slow and steep starts in any direction, from the surface to 500,000 km, with no refusal.
* 1,280,000 nearly symmetric flybys with e from 1.0001 to 1.1, all of which must compute, then 512,000 flybys of any duration and 256,000 deep plunges.
* 256,000 tangential departures at 70% to 100% of the time limit, where no velocity estimate applies.
* Ellipses with up to 2²¹ turns and nearly parabolic ellipses around their apoapses. Every refusal must follow from a documented limit that the test evaluates from the reference orbit. For starts near escape every computed state beyond the semi-major axis must move in the physical direction. Other starts on the same orbits must never be refused for their radial sign.

Each endpoint of a bound arc is held to the limit that applies to it, 10⁻⁸ where the velocity is estimated and the bound from the time limit elsewhere. The output lists the worst case of every class. Expect about 3 × 10⁻⁷ for the tangential departures and less than 10⁻⁸ under the estimate.

## Resolving the orbital plane

Compare the exact binary64 components by clearing powers of two in 2⁹⁴ |r × v|² > |r|² |v|². Test both sides even when ordinary floating-point comparisons tie. For r = (1, 0, 0) and v = (1, 2⁻⁴⁷, z), write b = 2⁻⁴⁷. The signed difference before clearing the denominator is (1 − b²)z² − b⁴. It is negative for z = 0 or 2⁻⁹⁴ and positive for z = 2⁻⁹³. Require `DegenerateOrbit` for the first two. For the third, zero time must preserve each input bit. Exercise changes of scale, oblique axes and loss of separation in the returned state.

Check the signed momentum and oblique determinant allowance above even when the vectors pass their individual limits. At unit longitudinal speed a transverse component of 2⁻⁴⁶ m/s can reverse sign or double within the direct velocity budget. Both mutations retain sufficient angular separation. Reversal must fail the orientation check and doubling must fail the determinant bound.

## Error cases

Use exact error variants for invalid parameters, mismatched frames and mismatched epochs. Check a zero axis, non-finite coordinates and elapsed times, overflow and zero-duration validation. A nonzero radial velocity with a transverse component is supported. A purely radial orbit is degenerate.

At unit μ and radius, the tangential speed just below √2 can make the computed period unreliable. The test rejects that apparent one-period return. For an exactly parabolic state at (1, 0, 0) m with velocity (0, 1, 1) m/s and μ = 1 m³/s², 10¹⁰⁰ seconds exceeds the bracket budget and must return `NoConvergence`. The [design](design.md#failure-and-precision) lists the two other sources of this error, both at extreme scales. An extreme hyperbolic flight can lose its transverse component to rounding. Require `OutOfRange` when the final orbital plane can no longer be resolved.

A tangential start at unit radius with μ = 1 and speed w < 1 starts at apoapsis. The opposite apsis has radius w²/(2−w²). At w = 2⁻⁷ check this radius and the opposite tangential velocity at half a period. After one additional revolution the accumulated time uncertainty exceeds the local phase limit. At w = 2⁻¹⁶ even the first half-period is unresolved. Both rejections must work for either time sign. Separately test a nonzero scaled duration and nonzero scaled coordinate components approaching underflow. A valid zero duration still preserves the exact initial state.

Near escape, even a representable period can be too uncertain for a return to periapsis. At unit μ and radius use w = 1.414213505804552 m/s. Check that the computed period 98174771728.39713 s and a duration 0.001 s longer are rejected for either sign of time. For w = √1.998 the uncertainty of the removed turn also matters, even though a check on the total time alone would pass. On a unit circle verify both an exact return after 2π s and the analytical residual rotation. Short near-escape arcs with no removed turns remain valid.

## Verification

```sh
cargo metadata --locked --no-deps --format-version 1
cargo fmt --all -- --check
cargo clippy --locked --all-targets --all-features -- -D warnings
cargo test --locked --test public_api
cargo test --locked --no-default-features --test public_api
cargo test --locked --all-targets
cargo test --locked --all-targets --all-features
cargo test --locked --doc --all-features
cargo test --locked --release --all-targets --all-features
cargo test --locked --release --doc --all-features
cargo test --locked --test allocations --all-features
cargo test --locked --release --test allocations --all-features
cargo bench --locked --bench kernels --all-features
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps --all-features
cargo package --locked --allow-dirty --list
```

The [allocation target](../tests/allocations.rs) runs outside the standard test harness. Check the reported case count and all four counters. Allocation, zeroed allocation, growth and release each have a zero budget on the first and repeated numerical calls, including errors. Deliberate heap traffic must be observed in controls. A process-global Rust allocator observer cannot detect every native allocation or an allocation the optimizer eliminated. Inspect callees and ownership as well.

Each allocation case runs in its own child process. The target accepts name filters and common test options, so `cargo test --locked orbit` and `cargo test --locked -- --nocapture` work across all targets. A filter without a match reports `0 cases selected` and succeeds. `--list` prints the case names. An unsupported option still fails, as does a child started for an unknown case. A run without arguments also checks these rules and two controls, which allocate only in the first or only in the last window. Many propagation cases exist to reach one particular path or refusal of the solver. A solver change can lead a case around its path while the case still passes. Source coverage of this target alone shows the solver lines that no window observes, so measure it again after every such change. To prove that a case observes a path, insert a temporary allocation there in a disposable copy and require the case to fail. Assert the direction of motion only where the [design](design.md#where-the-radial-direction-is-certified) requires a certified sign.

The [benchmark](../benches/kernels.rs) times validated public calls separately from the allocation observer. Only `cargo bench` runs the timing loops. `cargo test --locked --all-targets` checks every reference of the same workloads and times nothing. Each case checks its outputs outside timing, warms up for four batches and measures 25 batches of 128 passes over 32 inputs. One mixed prediction includes a frame transformation, a field evaluation and propagation. Report the toolchain, build profile, CPU, input set, warm-up, sample and iteration counts. Compare multiple runs and the middle half of the batch averages. Dividing a batch time by its operation count estimates throughput. It cannot establish single-call tail latency.
