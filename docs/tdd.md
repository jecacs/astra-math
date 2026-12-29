# Testing geometry and motion

Start in the package root with a Rust 2024 toolchain. All four modules are always available. The integration tests use only the public library and inline fixtures. The historical research directory is optional.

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

Take μ = 1, r₀ = (1, 0, 0) and v₀ = (2⁻²⁶, 2⁻¹², 0). Duration bits `3e50000010000011` give an inward radial dot of approximately −1.102904065 × 10⁻²⁴ m²/s. With initial x velocity 2⁻²⁷ and bits `3e40000010000010`, the dot is about +2.757284568 × 10⁻²⁵ m²/s. The endpoint radius can round to its starting value. Compare the represented output dot with the physical direction from an independent conic before rounding its two vectors. A correct tight state or a justified precision error is admissible. Require accurate states on both sides at a separation of four representable durations. Repeat for transverse speed 1/16 at `3e50101010101011` and `3e40101010101010`, reversing both velocity and time and rescaling the inputs.

For an independent check of the direction, define σ as the initial radial velocity in circular-speed units and b = √α σ. Starting outside the semi-major axis and moving outward, the positive dimensionless time to apoapsis is (atan(b/(α − 1)) + b) / (α√α). Compare in higher precision using the exact supplied floating-point values. The relative position and velocity error limits still apply individually.

Also test ordinary short motion from an outer tangential start. At unit radius and μ with initial velocity (0, 0.95, 0), a duration of 0.2 s gives an inward state. Require the same direction for (0, 0.9999999999, 0) at 0.001 s. Reversing both time and velocity must reverse the physical radial sign. An absolute bound that ignores the small amplitude of this motion can incorrectly reject these inputs.

### Returning below the starting radius

With unit radius and μ, start at (1, 0, 0) with velocity (0.093, 0.5, 0). Time bits `3fcff2d783130561` are just past the second crossing of the starting radius. The physical radial dot is about −0.09300000741351 m²/s. The time to the second crossing is twice the time to apoapsis given above. Require a computed state on both sides of this crossing, after reversal of time and velocity, and across the change of numerical method at dimensionless duration 1/4. The conservatism of a local expansion alone cannot justify refusal.

## Resolving the orbital plane

Compare the exact binary64 components by clearing powers of two in 2⁹⁴ |r × v|² > |r|² |v|². Test both sides even when ordinary floating-point comparisons tie. For r = (1, 0, 0) and v = (1, 2⁻⁴⁷, z), write b = 2⁻⁴⁷. The signed difference before clearing the denominator is (1 − b²)z² − b⁴. It is negative for z = 0 or 2⁻⁹⁴ and positive for z = 2⁻⁹³. Require `DegenerateOrbit` for the first two. For the third, zero time must preserve each input bit. Exercise changes of scale, oblique axes and loss of separation in the returned state.

Check the signed momentum and oblique determinant allowance above even when the vectors pass their individual limits. At unit longitudinal speed a transverse component of 2⁻⁴⁶ m/s can reverse sign or double within the direct velocity budget. Both mutations retain sufficient angular separation. Reversal must fail the orientation check and doubling must fail the determinant bound.

## Error cases

Use exact error variants for invalid parameters, mismatched frames and mismatched epochs. Check a zero axis, non-finite coordinates and elapsed times, overflow and zero-duration validation. A nonzero radial velocity with a transverse component is supported. A purely radial orbit is degenerate.

At unit μ and radius, the tangential speed just below √2 can make the computed period unreliable. The test rejects that apparent one-period return. For an exactly parabolic state at (1, 0, 0) m with velocity (0, 1, 1) m/s and μ = 1 m³/s², 10¹⁰⁰ seconds exceeds the bracket budget and must return `NoConvergence`. An extreme hyperbolic flight can lose its transverse component to rounding. Require `OutOfRange` when the final orbital plane can no longer be resolved.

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

The [benchmark](../benches/kernels.rs) times validated public calls separately from the allocation observer. It runs only in benchmark mode. Each case checks its outputs outside timing, warms up for four batches and measures 25 batches of 128 passes over 32 inputs. One mixed prediction includes a frame transformation, a field evaluation and propagation. Report the toolchain, build profile, CPU, input set, warm-up, sample and iteration counts. Compare multiple runs and the middle half of the batch averages. Dividing a batch time by its operation count estimates throughput. It cannot establish single-call tail latency.
