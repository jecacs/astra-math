# Astra Math

Astra Math is a Rust library for 3D geometry, moving reference frames, gravity and two-body motion. A single library target, `astra_math`, provides all four modules with `std`, double precision and no external dependencies. The API is experimental.

The crate is tested with rustc 1.101.0; that is the only toolchain it has been verified with, so 1.101 is the minimum actually established; edition 2024 alone implies at least 1.85, but no older compiler was tested. Run `cargo test --locked` from this directory, or `cargo doc --locked --no-deps` to build the API reference. The [design](docs/design.md) explains the conventions and numerical limits. The [test guide](docs/tdd.md) covers analytical examples, extended qualification, heap checks and benchmarking.

## A test case for moving frames

Consider a point fixed to a rotating platform, 20 metres from the axis. The platform turns about the positive Z axis at 0.1 radians per second. Its centre moves along positive X at 3 metres per second.

At the instant the point lies on the positive X axis relative to the centre, its velocity in the parent frame is **(3, 2, 0) m/s**. Its local velocity is zero. Using only the velocity of the centre loses the transverse motion.

For a rotation `R` from local to parent axes and a local point `r`, evaluate all quantities at the same instant.

```text
p_parent = origin + R · r
v_parent = v_origin + R · v_local + ω × (R · r)
```

Here `ω` is the frame's angular velocity relative to its parent, expressed in parent axes. The cross product accounts for the motion of the point about the origin.

A useful round-trip test transforms both position and velocity into the parent frame, then back into the local frame. It must recover the original point and zero local velocity within the chosen numerical tolerance.

See the [moving-frame tests](tests/frames.rs) for this example and the [public API test](tests/public_api.rs) for a point released from a rotating arm into a circular orbit.

## Research

[Moving frames, gravity and two-body motion](research/2026-12-29/README.md) records the original design and gives reproducible numerical examples, including both sides of escape speed. The archive is separate from the build and test inputs.
