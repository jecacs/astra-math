# Reference cases for moving frames and two-body motion

These examples give direct numerical checks for a future Rust implementation. They use right-handed axes, metres, seconds and radians. Each state consists of a position and the velocity at that position, evaluated at one instant. The calculations below are independent of any Rust implementation.

## Package boundary

The design uses one Rust library crate, `astra_math`. Four modules share the same geometric types. Ordinary builds will include all four without a feature selection step. The module names describe the intended organization. Public Rust signatures are still under design.

| Module | Responsibility |
|---|---|
| `geometry` | Points, free vectors and rotations |
| `frames` | Moving-frame state transformations, inversion and composition |
| `gravity` | Acceleration due to a point mass or a uniform sphere |
| `kepler` | Two-body motion in an inertial frame centered on the attracting body |

## Moving frames

Let `R` rotate coordinates from local to parent axes. The origin `o`, its velocity `u` and the frame angular velocity `ω` are expressed in the parent axes. For a local point `r` and its local coordinate derivative `v`, use the offset `s = R r`.

```text
point in parent axes          o + s
free vector in parent axes    R d
point velocity in parent axes u + R v + ω × s
```

The [rotating platform example](../../README.md#a-test-case-for-moving-frames) isolates the last term. The following example also exercises a translated origin and nontrivial orientation.

Rotate by +90° about Z. Take `o = (100, −30, 5)`, `u = (13, 17, 19)` and `ω = (2, 0, 0)`. For `r = (2, 3, 4)` and `v = (5, 7, 11)`, the expected offset is `(−3, 2, 4)`. Translation gives the point `(97, −28, 9)`. The angular contribution is `(0, −8, 4)` and the final velocity is `(6, 14, 34)`. Applying translation to a free vector or using the translated point in the cross product changes the answer.

For a composition check, start with the same input pair in a child frame. First rotate +90° about X with origin `(3, 5, 7)`, origin velocity `(2, 3, 5)` and angular velocity `(0, 1, 0)` in the intermediate axes. Expect `(5, 1, 10)` and `(10, −8, 10)`. Applying the first example's Z rotation and motion now yields `(99, −25, 15)` and `(21, 7, 39)`. Compare both sequential and composed transforms with this result before testing the inverse.

## Gravity

For displacement `r` from the center, distance `d = |r|` and positive gravitational parameter `μ`, the point-mass field is `−μr/d³`. It is singular at the center. In a uniform sphere of radius `R`, use `−μr/R³` for the interior. This gives zero at the center and agrees with the exterior at the surface.

For `μ = 125 m³/s²` and `r = (3, 4, 0) m`, the point-mass acceleration is `(−3, −4, 0) m/s²`. In a sphere of radius 10 m the same point has acceleration `(−0.375, −0.5, 0) m/s²`.

## Direct orbital states

For a circle of radius `r`, let `v = √(μ/r)` and `T = 2πr/v`. Starting at `(r, 0, 0)` with velocity `(0, v, 0)`, a quarter period gives `(0, r, 0)` and `(−v, 0, 0)`. A return after an integer number of periods alone cannot distinguish a correct propagator from one that always returns its input.

The following planar examples all start at `(1, 0)` with velocity `(0, w)`. Coordinates along Z remain zero. Time is signed. All quantities are in SI units.

| Orbit | μ | w | Elapsed time | Position | Velocity |
|---|---:|---|---|---|---|
| Ellipse | 1 | `√(3/2)` | `2π√2` | `(−3, 0)` | `(0, −1/√6)` |
| Parabola | 2 | 2 | `4/3` | `(0, 2)` | `(−1, 1)` |
| Parabola | 2 | 2 | `−4/3` | `(0, −2)` | `(1, 1)` |
| Hyperbola | 1 | `√3` | `2√3 − acosh(2)` | `(0, 3)` | `(−1/√3, 2/√3)` |

## Just below and above escape speed

Take `μ = 2` and `w = 2(1 ± 2⁻²⁰)`. The specific energy `w²/2 − 2` is negative for the slower state and positive for the faster one. A solver could return an exactly parabolic state for both inputs and still give a convincing-looking trajectory. Compare both position and velocity at `t = 4/3` with the [computed reference values](neighbors.txt).

To generate these values independently of a universal-variable solver, take `D = tan(ν/2)`, where `ν` is true anomaly. For these numerical inputs, write `q = 4/w² − 1`. Conservation of angular momentum gives the time derivative below.

```text
(x, y) = (1 − D², 2D) / (1 + q D²)
dt/dD = (2/w) (1 + D²) / (1 + q D²)²
```

At escape, `q = 0` and `t = D + D³/3`. For the two nearby speeds, [neighbors.py](neighbors.py) expands the integrand around `q = 0`, integrates term by term and solves for `D` near one. It compares two decimal precisions and truncation orders. This series is specific to these nearby cases. The agreement check measures stability under refinement, without claiming a rigorous error bound.

From this directory, run the following command using Python 3 and the standard library.

```bash
python3 -B neighbors.py | diff -u neighbors.txt -
```

Each row contains the perturbation sign followed by `x`, `y`, `vx` and `vy`. An empty diff means the printed values match. For a floating-point implementation, check finiteness first and use a dimensional tolerance. Here `1e−8 m` and `1e−8 m/s` per component distinguish each neighbor from the exact parabola. These tolerances apply only at the given scales.
