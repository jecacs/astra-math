//! Transformations between moving reference frames evaluated at one instant.
//!
//! The caller owns the frame graph and provides frame and epoch tokens. Tokens
//! are compared for equality, and an epoch token has no implied time unit.
//!
//! Frame arithmetic uses binary64 components. A large translation limits the
//! precision of small offsets measured in the destination frame. Overflow of
//! a required intermediate gives an explicit error.

use crate::Error;
use crate::geometry::{AngularVelocity, Direction, Point3, Rotation, Vector3, Velocity};

/// A caller-assigned frame identity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FrameId(pub u64);

/// A caller-assigned instant identity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Epoch(pub u64);

/// A position and its coordinate derivative in one frame at one instant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    /// Axes in which the position and velocity are expressed.
    pub frame: FrameId,
    /// The instant shared by every quantity in this record.
    pub epoch: Epoch,
    /// Position in metres relative to the frame origin.
    pub position: Point3,
    /// Derivative of position coordinates, in metres per second.
    pub velocity: Velocity,
}

/// Motion of source axes relative to destination axes at a single instant.
///
/// The origin, its velocity and the angular velocity use destination axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transform {
    /// The source frame whose state is being transformed.
    pub from: FrameId,
    /// The destination frame in which the result is expressed.
    pub to: FrameId,
    /// The instant shared by every quantity in this record.
    pub epoch: Epoch,
    /// Active rotation from source to destination axes.
    pub rotation: Rotation,
    /// Source origin relative to the destination origin, in metres.
    pub origin: Point3,
    /// Motion of the source origin, in metres per second.
    pub origin_velocity: Velocity,
    /// Spin of source axes in radians per second about destination axes.
    pub angular_velocity: AngularVelocity,
}

impl Transform {
    /// Transforms a position and its coordinate derivative.
    ///
    /// An offset `s` is the input position rotated into destination axes.
    /// Position is the source origin plus `s`. Velocity includes the motion
    /// of the source origin, the rotated derivative and the term `ω × s`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::FrameMismatch`] or [`Error::EpochMismatch`] for
    /// inconsistent tokens, checked in that order. Returns [`Error::NonFinite`]
    /// for a non-finite input or [`Error::OutOfRange`] for arithmetic overflow.
    ///
    /// # Example
    ///
    /// ```
    /// use astra_math::frames::{Epoch, FrameId, State, Transform};
    /// use astra_math::geometry::{AngularVelocity, Point3, Rotation, Vector3, Velocity};
    ///
    /// let platform = Transform {
    ///     from: FrameId(1),
    ///     to: FrameId(2),
    ///     epoch: Epoch(7),
    ///     rotation: Rotation::IDENTITY,
    ///     origin: Point3(Vector3::ZERO),
    ///     origin_velocity: Velocity(Vector3::new(3.0, 0.0, 0.0)),
    ///     angular_velocity: AngularVelocity(Vector3::new(0.0, 0.0, 0.1)),
    /// };
    /// let fixed_point = State {
    ///     frame: platform.from,
    ///     epoch: platform.epoch,
    ///     position: Point3(Vector3::new(20.0, 0.0, 0.0)),
    ///     velocity: Velocity(Vector3::ZERO),
    /// };
    /// let state = platform.apply(fixed_point)?;
    /// assert!(state.velocity.0.is_finite());
    /// assert_eq!(state.velocity.0, Vector3::new(3.0, 2.0, 0.0));
    /// # Ok::<(), astra_math::Error>(())
    /// ```
    pub fn apply(self, state: State) -> Result<State, Error> {
        self.validate_use(state.frame, state.epoch)?;
        if !state.position.0.is_finite() || !state.velocity.0.is_finite() {
            return Err(Error::NonFinite);
        }

        let offset = self.rotation.rotate_finite(state.position.0)?;
        let velocity = self.origin_velocity.0
            + self.rotation.rotate_finite(state.velocity.0)?
            + self.angular_velocity.0.cross(offset);
        Ok(State {
            frame: self.to,
            epoch: self.epoch,
            position: Point3((self.origin.0 + offset).finite_result()?),
            velocity: Velocity(velocity.finite_result()?),
        })
    }

    /// Rotates a free vector into destination axes, preserving its units.
    ///
    /// # Errors
    ///
    /// Checks [`Error::FrameMismatch`] before [`Error::EpochMismatch`].
    /// Returns [`Error::NonFinite`] for non-finite input, including transform
    /// fields, or [`Error::OutOfRange`] for arithmetic overflow.
    pub fn transform_vector(
        self,
        frame: FrameId,
        epoch: Epoch,
        vector: Vector3,
    ) -> Result<Vector3, Error> {
        self.validate_use(frame, epoch)?;
        self.rotation.rotate(vector)
    }

    /// Rotates a unit direction into destination axes and renormalizes it.
    ///
    /// # Errors
    ///
    /// Checks [`Error::FrameMismatch`] before [`Error::EpochMismatch`].
    /// Returns [`Error::NonFinite`] for a non-finite transform field.
    pub fn transform_direction(
        self,
        frame: FrameId,
        epoch: Epoch,
        direction: Direction,
    ) -> Result<Direction, Error> {
        self.validate_use(frame, epoch)?;
        Ok(self.rotation.rotate_direction(direction))
    }

    /// Returns the transform with source and destination exchanged.
    ///
    /// The inverse origin velocity accounts for spin about a different
    /// origin. With inverse rotation `Q`, forward origin `o`, forward origin
    /// velocity `u` and forward spin `ω`, the result is `Q(ω × o − u)`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NonFinite`] for a non-finite transform field or
    /// [`Error::OutOfRange`] for arithmetic overflow.
    pub fn inverse(self) -> Result<Self, Error> {
        self.validate()?;
        let rotation = self.rotation.inverse();
        let origin_velocity = (self.angular_velocity.0.cross(self.origin.0)
            - self.origin_velocity.0)
            .finite_result()?;
        Ok(Self {
            from: self.to,
            to: self.from,
            epoch: self.epoch,
            rotation,
            origin: Point3(rotation.rotate_finite(-self.origin.0)?),
            origin_velocity: Velocity(rotation.rotate_finite(origin_velocity)?),
            angular_velocity: AngularVelocity(rotation.rotate_finite(-self.angular_velocity.0)?),
        })
    }

    /// Composes this transform followed by `next` at the same epoch.
    ///
    /// The result maps this source directly into the next destination. The
    /// next frame's spin acts on the rotated offset of this source origin.
    ///
    /// # Errors
    ///
    /// Returns [`Error::FrameMismatch`] if this destination and the next
    /// source differ, or [`Error::EpochMismatch`] if their epochs differ.
    /// Returns [`Error::NonFinite`] for a non-finite transform field or
    /// [`Error::OutOfRange`] for arithmetic overflow.
    pub fn then(self, next: Self) -> Result<Self, Error> {
        next.validate_use(self.to, self.epoch)?;
        self.validate()?;

        let offset = next.rotation.rotate_finite(self.origin.0)?;
        let origin_velocity = next.origin_velocity.0
            + next.rotation.rotate_finite(self.origin_velocity.0)?
            + next.angular_velocity.0.cross(offset);
        let angular_velocity =
            next.angular_velocity.0 + next.rotation.rotate_finite(self.angular_velocity.0)?;

        Ok(Self {
            from: self.from,
            to: next.to,
            epoch: self.epoch,
            rotation: self.rotation.then(next.rotation),
            origin: Point3((next.origin.0 + offset).finite_result()?),
            origin_velocity: Velocity(origin_velocity.finite_result()?),
            angular_velocity: AngularVelocity(angular_velocity.finite_result()?),
        })
    }

    fn validate_use(self, frame: FrameId, epoch: Epoch) -> Result<(), Error> {
        if self.from != frame {
            return Err(Error::FrameMismatch);
        }
        if self.epoch != epoch {
            return Err(Error::EpochMismatch);
        }
        self.validate()
    }

    fn validate(self) -> Result<(), Error> {
        if !self.origin.0.is_finite()
            || !self.origin_velocity.0.is_finite()
            || !self.angular_velocity.0.is_finite()
        {
            return Err(Error::NonFinite);
        }
        Ok(())
    }
}
