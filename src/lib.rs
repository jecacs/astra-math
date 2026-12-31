//! Three-dimensional geometry, moving reference frames, gravity and two-body motion.
//!
//! Physical quantities use right-handed axes and SI units, including radians.
//! The caller owns frame identities, clocks and the choice of inertial basis.
#![forbid(unsafe_code)]

use std::fmt;

pub mod frames;
pub mod geometry;
pub mod gravity;
pub mod kepler;

/// An invalid input or a numerical failure in a physical operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// A physical input is NaN or infinite.
    NonFinite,
    /// An axis or direction has zero length.
    ZeroDirection,
    /// The frame tokens do not match.
    FrameMismatch,
    /// The epoch tokens do not match.
    EpochMismatch,
    /// The gravitational parameter is not finite and positive.
    InvalidMu,
    /// The sphere radius is not finite and positive.
    InvalidRadius,
    /// The displacement from a point source is zero.
    SingularOrigin,
    /// The initial state has unresolved or zero angular momentum.
    DegenerateOrbit,
    /// A required value or numerical scale is outside the supported range.
    OutOfRange,
    /// The bounded solve could not establish a finite root within the
    /// time equation's rounding allowance.
    NoConvergence,
}

impl fmt::Display for Error {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::NonFinite => "a physical input is not finite",
            Self::ZeroDirection => "a direction or rotation axis is zero",
            Self::FrameMismatch => "frame tokens differ",
            Self::EpochMismatch => "epoch tokens differ",
            Self::InvalidMu => "the gravitational parameter must be finite and positive",
            Self::InvalidRadius => "the sphere radius must be finite and positive",
            Self::SingularOrigin => "the displacement from the point source is zero",
            Self::DegenerateOrbit => "the orbit has unresolved or zero angular momentum",
            Self::OutOfRange => "a required value is outside the supported numerical range",
            Self::NoConvergence => "the bounded solver could not establish a root within the time equation's rounding allowance",
        })
    }
}

impl std::error::Error for Error {}

fn check_mu(mu: f64) -> Result<(), Error> {
    if mu.is_finite() && mu > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidMu)
    }
}
