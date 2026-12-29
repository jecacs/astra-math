//! Right-handed three-dimensional geometry with explicit points and velocities.

use crate::Error;
use std::ops::{Add, Mul, Neg, Sub};

/// A Cartesian vector in caller-specified units and axes.
///
/// Components and ordinary arithmetic follow IEEE 754. Physical operations
/// validate their inputs separately.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vector3 {
    /// Component along the first axis.
    pub x: f64,
    /// Component along the second axis.
    pub y: f64,
    /// Component along the third axis.
    pub z: f64,
}

impl Vector3 {
    /// The additive identity.
    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);

    /// Constructs a vector from its Cartesian components.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Returns the Euclidean length in the same units as the vector.
    ///
    /// Scaling avoids spurious overflow and underflow from squaring. Infinite
    /// components give infinity, and NaN components give NaN otherwise.
    pub fn norm(self) -> f64 {
        let scale = self.max_abs_component();
        if scale == 0.0 || !self.is_finite() {
            return self.x.hypot(self.y).hypot(self.z);
        }
        let scaled = self.divided_by(scale);
        scaled.dot(scaled).sqrt() * scale
    }

    /// Returns the Euclidean dot product.
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Returns the cross product with the right-hand rule.
    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    /// Returns whether all components are finite.
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    pub(crate) fn finite_result(self) -> Result<Self, Error> {
        if self.is_finite() {
            Ok(self)
        } else {
            Err(Error::OutOfRange)
        }
    }

    fn unit_from_scaled(self) -> Self {
        self * self.dot(self).sqrt().recip()
    }

    fn divided_by(self, divisor: f64) -> Self {
        Self::new(self.x / divisor, self.y / divisor, self.z / divisor)
    }

    fn max_abs_component(self) -> f64 {
        self.x.abs().max(self.y.abs()).max(self.z.abs())
    }
}

impl Add for Vector3 {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        Self::new(self.x + other.x, self.y + other.y, self.z + other.z)
    }
}

impl Sub for Vector3 {
    type Output = Self;

    fn sub(self, other: Self) -> Self {
        Self::new(self.x - other.x, self.y - other.y, self.z - other.z)
    }
}

impl Neg for Vector3 {
    type Output = Self;

    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl Mul<f64> for Vector3 {
    type Output = Self;

    fn mul(self, factor: f64) -> Self {
        Self::new(self.x * factor, self.y * factor, self.z * factor)
    }
}

/// A Cartesian position in metres, relative to a coordinate origin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point3(pub Vector3);

/// The derivative of Cartesian position components, in metres per second.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Velocity(pub Vector3);

/// Angular velocity in radians per second about right-handed axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AngularVelocity(pub Vector3);

/// A unit direction without an associated position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Direction(Vector3);

impl Direction {
    /// Normalizes finite, nonzero components.
    ///
    /// The input may be scaled arbitrarily, including subnormal components.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NonFinite`] for a NaN or infinite component and
    /// [`Error::ZeroDirection`] for the zero vector.
    pub fn new(vector: Vector3) -> Result<Self, Error> {
        if !vector.is_finite() {
            return Err(Error::NonFinite);
        }
        let scale = vector.max_abs_component();
        if scale == 0.0 {
            return Err(Error::ZeroDirection);
        }
        let scaled = vector.divided_by(scale);
        Ok(Self(scaled.unit_from_scaled()))
    }

    /// Returns the dimensionless components, with unit length up to rounding.
    pub fn vector(self) -> Vector3 {
        self.0
    }
}

/// An active right-handed rotation represented by a private unit quaternion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rotation {
    scalar: f64,
    imaginary: Vector3,
}

impl Rotation {
    /// The rotation that leaves the input vector unchanged.
    pub const IDENTITY: Self = Self {
        scalar: 1.0,
        imaginary: Vector3::ZERO,
    };

    /// Constructs a rotation about the given axis by an angle in radians.
    ///
    /// Positive angles follow the right-hand rule. The axis need not have unit
    /// length, and its validity is checked even for zero angle.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NonFinite`] for a non-finite axis or angle and
    /// [`Error::ZeroDirection`] for a zero axis.
    ///
    /// # Example
    ///
    /// ```
    /// use astra_math::geometry::{Rotation, Vector3};
    /// use std::f64::consts::FRAC_PI_2;
    ///
    /// let rotation = Rotation::from_axis_angle(Vector3::new(0.0, 0.0, 2.0), FRAC_PI_2)?;
    /// let rotated = rotation.rotate(Vector3::new(1.0, 0.0, 0.0))?;
    /// assert!(rotated.is_finite());
    /// assert!((rotated - Vector3::new(0.0, 1.0, 0.0)).norm() < 1e-12);
    /// # Ok::<(), astra_math::Error>(())
    /// ```
    pub fn from_axis_angle(axis: Vector3, angle: f64) -> Result<Self, Error> {
        if !angle.is_finite() {
            return Err(Error::NonFinite);
        }
        let axis = Direction::new(axis)?.vector();
        let (sin, cos) = (angle * 0.5).sin_cos();
        Ok(Self {
            scalar: cos,
            imaginary: axis * sin,
        }
        .normalized())
    }

    /// Rotates an offset or free vector, preserving its units.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NonFinite`] for a non-finite component or
    /// [`Error::OutOfRange`] if a rotated component overflows.
    pub fn rotate(self, vector: Vector3) -> Result<Vector3, Error> {
        if !vector.is_finite() {
            return Err(Error::NonFinite);
        }
        self.rotate_finite(vector)
    }

    /// The caller has validated that the components are finite.
    pub(crate) fn rotate_finite(self, vector: Vector3) -> Result<Vector3, Error> {
        let rotated = self.rotate_raw(vector);
        if rotated.is_finite() {
            return Ok(rotated);
        }

        // A unit quaternion can produce large intermediates even when the
        // rotated components fit. Dividing by four bounds those intermediates.
        (self.rotate_raw(vector * 0.25) * 4.0).finite_result()
    }

    pub(crate) fn rotate_direction(self, direction: Direction) -> Direction {
        // Unit inputs keep the rotation intermediates finite and the direction
        // close to unit length, so it can be renormalized directly.
        Direction(self.rotate_raw(direction.0).unit_from_scaled())
    }

    /// Returns the active rotation that undoes this rotation.
    pub fn inverse(self) -> Self {
        Self {
            scalar: self.scalar,
            imaginary: -self.imaginary,
        }
    }

    /// Composes this rotation followed by `next`.
    ///
    /// The product is renormalized to keep the quaternion unit length to
    /// floating-point precision.
    pub fn then(self, next: Self) -> Self {
        Self {
            scalar: next.scalar * self.scalar - next.imaginary.dot(self.imaginary),
            imaginary: self.imaginary * next.scalar
                + next.imaginary * self.scalar
                + next.imaginary.cross(self.imaginary),
        }
        .normalized()
    }

    fn rotate_raw(self, vector: Vector3) -> Vector3 {
        let twice_cross = self.imaginary.cross(vector) * 2.0;
        vector + twice_cross * self.scalar + self.imaginary.cross(twice_cross)
    }

    fn normalized(self) -> Self {
        let norm = (self.scalar * self.scalar + self.imaginary.dot(self.imaginary)).sqrt();
        let reciprocal = norm.recip();
        Self {
            scalar: self.scalar * reciprocal,
            imaginary: self.imaginary * reciprocal,
        }
    }
}
