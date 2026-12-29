//! Gravitational acceleration from spherically symmetric sources.

use crate::geometry::Vector3;
use crate::{Error, check_mu};

/// Returns the point-mass acceleration in m/s² for a displacement in metres
/// from the source with gravitational parameter `mu` in m³/s².
///
/// The result is `-mu * displacement / |displacement|³`.
///
/// # Errors
///
/// Returns [`Error::InvalidMu`] for a nonpositive or nonfinite parameter,
/// [`Error::NonFinite`] for a nonfinite displacement, [`Error::SingularOrigin`]
/// at the center, and [`Error::OutOfRange`] for component overflow or when all
/// acceleration components underflow to zero away from the center. Individual
/// components may round to zero.
///
/// ```
/// use astra_math::{geometry::Vector3, gravity::point_mass};
/// let acceleration = point_mass(125.0, Vector3::new(3.0, 4.0, 0.0))?;
/// assert!(acceleration.is_finite());
/// assert!((acceleration - Vector3::new(-3.0, -4.0, 0.0)).norm() < 1e-12);
/// # Ok::<(), astra_math::Error>(())
/// ```
pub fn point_mass(mu: f64, displacement: Vector3) -> Result<Vector3, Error> {
    check_mu(mu)?;
    if !displacement.is_finite() {
        return Err(Error::NonFinite);
    }
    if displacement == Vector3::ZERO {
        return Err(Error::SingularOrigin);
    }
    acceleration(mu, 0.0, displacement)
}

/// Returns the acceleration in m/s² from a uniform sphere of radius in metres
/// and gravitational parameter `mu` in m³/s². The displacement is measured
/// from the center in metres.
///
/// Inside the sphere the field is linear in displacement and zero at the
/// center. At and beyond the surface it agrees with [`point_mass`].
///
/// # Errors
///
/// Checks `mu` as in [`point_mass`], then returns [`Error::InvalidRadius`] for
/// a nonpositive or nonfinite radius. Nonfinite displacement and acceleration
/// range errors have the same behavior as for a point mass.
///
/// ```
/// use astra_math::{geometry::Vector3, gravity::uniform_sphere};
/// let acceleration = uniform_sphere(125.0, 10.0, Vector3::new(3.0, 4.0, 0.0))?;
/// assert!(acceleration.is_finite());
/// assert!((acceleration - Vector3::new(-0.375, -0.5, 0.0)).norm() < 1e-12);
/// # Ok::<(), astra_math::Error>(())
/// ```
pub fn uniform_sphere(mu: f64, radius: f64, displacement: Vector3) -> Result<Vector3, Error> {
    check_mu(mu)?;
    if !radius.is_finite() || radius <= 0.0 {
        return Err(Error::InvalidRadius);
    }
    if !displacement.is_finite() {
        return Err(Error::NonFinite);
    }
    if displacement == Vector3::ZERO {
        return Ok(Vector3::ZERO);
    }
    acceleration(mu, radius, displacement)
}

fn acceleration(mu: f64, radius: f64, offset: Vector3) -> Result<Vector3, Error> {
    let distance = offset.norm().max(radius);
    if distance.is_normal() {
        let once = mu / distance;
        let magnitude = once / distance;
        if once.is_normal() && magnitude.is_normal() {
            let x = offset.x / distance;
            let y = offset.y / distance;
            let z = offset.z / distance;
            // A rounded direction component can lose a representable result
            // when the acceleration scale is large.
            if (offset.x == 0.0 || x.is_normal())
                && (offset.y == 0.0 || y.is_normal())
                && (offset.z == 0.0 || z.is_normal())
            {
                let result = Vector3::new(x, y, z) * -magnitude;
                if result != Vector3::ZERO {
                    return Ok(result);
                }
            }
        }
    }

    scaled_acceleration(mu, radius, offset)
}

// Separate powers of two before forming any scalar that can overflow or
// underflow even though the final components fit in binary64.
fn scaled_acceleration(mu: f64, radius: f64, offset: Vector3) -> Result<Vector3, Error> {
    let scale = offset.x.abs().max(offset.y.abs()).max(offset.z.abs());
    let scaled = Vector3::new(offset.x / scale, offset.y / scale, offset.z / scale);
    let scaled_distance = scaled.dot(scaled).sqrt();
    let (mantissa, distance_exp) = if radius / scale >= scaled_distance {
        binary_parts(radius)
    } else {
        let (scale_mantissa, scale_exp) = binary_parts(scale);
        (scale_mantissa * scaled_distance, scale_exp)
    };
    let (mu_mantissa, mu_exp) = binary_parts(mu);
    let factor = mu_mantissa / mantissa / mantissa / mantissa;
    let exponent = mu_exp - 3 * distance_exp;
    let component = |value: f64| {
        if value == 0.0 {
            -value
        } else {
            let (mantissa, value_exp) = binary_parts(value.abs());
            join_binary_parts(factor * mantissa, exponent + value_exp).copysign(-value)
        }
    };
    let result = Vector3::new(
        component(offset.x),
        component(offset.y),
        component(offset.z),
    );
    if result.is_finite() && result != Vector3::ZERO {
        Ok(result)
    } else {
        Err(Error::OutOfRange)
    }
}

// Decompose a finite positive value exactly as mantissa * 2^exponent.
fn binary_parts(value: f64) -> (f64, i32) {
    let (normalized, adjustment) = if value.is_subnormal() {
        (value * (1_u64 << 52) as f64, -52)
    } else {
        (value, 0)
    };
    let bits = normalized.to_bits();
    let exponent = (bits >> 52) as i32 - 1023 + adjustment;
    let mantissa = f64::from_bits((bits & ((1_u64 << 52) - 1)) | 1.0_f64.to_bits());
    (mantissa, exponent)
}

fn join_binary_parts(value: f64, exponent: i32) -> f64 {
    let (mantissa, relative_exp) = binary_parts(value);
    let exponent = exponent + relative_exp;
    match exponent {
        ..=-1076 => 0.0,
        -1075..=-1023 => (mantissa * normal_power_of_two(exponent + 1022)) * f64::MIN_POSITIVE,
        -1022..=1023 => mantissa * normal_power_of_two(exponent),
        1024.. => f64::INFINITY,
    }
}

fn normal_power_of_two(exponent: i32) -> f64 {
    f64::from_bits(((exponent + 1023) as u64) << 52)
}

#[cfg(test)]
mod tests {
    use super::{binary_parts, join_binary_parts};

    #[test]
    fn binary_scaling_preserves_the_range_and_rounds_at_the_lower_edge() {
        let smallest = f64::from_bits(1);
        for value in [smallest, f64::MIN_POSITIVE, 0.1, 1.0, f64::MAX] {
            let (mantissa, exponent) = binary_parts(value);
            assert!((1.0..2.0).contains(&mantissa));
            assert_eq!(join_binary_parts(mantissa, exponent), value);
        }
        assert_eq!(join_binary_parts(1.0, -1075), 0.0);
        assert_eq!(join_binary_parts(1.25, -1075), smallest);
        assert_eq!(join_binary_parts(1.0, 1024), f64::INFINITY);
    }
}
