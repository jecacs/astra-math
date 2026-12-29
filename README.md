# Astra Math

Astra Math is a planned Rust library for 3D geometry and motion in nested reference frames. Its first goal is to make the distinction between a point, a direction and the velocity of a point explicit.

This repository currently contains design notes and mathematical reference cases. There is no published crate or stable API yet.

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

## Research

[Moving frames, gravity and two-body motion](research/2026-12-29/README.md) describes the planned single-crate layout and gives reproducible numerical examples, including both sides of escape speed.
