//! Two-body motion in a center-relative inertial frame.

use crate::geometry::{Direction, Point3, Vector3, Velocity};
use crate::{Error, check_mu};
use std::f64::consts::TAU;

const MAX_BRACKET_DOUBLINGS: usize = 64;
const MAX_ROOT_STEPS: usize = 96;
const SERIES_TERMS: usize = 20;
const MAX_PERIODS: f64 = 1_048_576.0;
const MIN_ANGULAR_SEPARATION: f64 = 32.0 * f64::EPSILON;
const ROUNDING_GUARD: f64 = 64.0 * f64::EPSILON;
const PHASE_RESOLUTION_LIMIT: f64 = 1e-7;
// Near escape, a binary64 energy error changes the universal-variable
// argument in proportion to the anomaly squared. On the parabolic time
// scale that factor reaches about 2^20 at 2^30 elapsed units. Farther from
// escape, the tail speed depends on the square root of the resolved energy.
const LONG_ESCAPE_TIME: f64 = (1_u64 << 30) as f64;
const NEAR_ESCAPE_ALPHA: f64 = 1e-6;
// Near apoapsis, this energy range allows final radii at least a thousand
// times the starting radius. A nearly cancelled velocity needs its own
// phase resolution check there, even above the long unbound threshold.
const NEAR_ESCAPE_ELLIPTIC_ALPHA: f64 = 1.0 / 1024.0;
// Near escape, an endpoint beyond the semi-major axis keeps a certified radial
// sign. No error bound produces this limit. It is a choice, the smallest power
// of two above the protected cases, which reach α = 1/500. Such an endpoint is
// at least 256 starting radii away and the apoapsis at least 511.
const CERTIFIED_SIGN_ALPHA: f64 = 1.0 / 256.0;
// Largest 1 - e² for which an arc without a removed period needs an estimate
// of its final velocity. On every other ellipse the energy and phase errors of
// such an arc change the velocity by less than 1e-9 of its size.
const ELONGATED: f64 = 1.0 / 128.0;
const COMPENSATED_ENERGY_ROUNDOFF: f64 = ROUNDING_GUARD * f64::EPSILON;
const ROOT_TOLERANCE: f64 = 8.0 * f64::EPSILON;
// Rounding of the evaluated time equation relative to the sum of the
// magnitudes of its terms. Counting operations gives at most 3.25ε for the
// series and for the trigonometric form over one turn, and less than 6ε for
// the exponential form.
const TIME_EQUATION_ROUNDOFF: f64 = 6.0 * f64::EPSILON;

/// A state relative to the attracting center in right-handed inertial axes.
/// The caller chooses the basis and owns the epoch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InertialState {
    /// Position relative to the attracting center, in metres.
    pub position: Point3,
    /// Velocity relative to the attracting center, in metres per second.
    pub velocity: Velocity,
}

/// Advances a two-body state by signed `seconds` under an attracting center
/// with gravitational parameter `mu` in m³/s².
///
/// Supports elliptic, parabolic and hyperbolic motion. The universal-variable
/// solve uses the starting radius and circular speed as
/// length and velocity scales. For a nonzero duration, the scales, the
/// dimensionless time and every originally nonzero component of dimensionless
/// position and velocity must be normal binary64 values. A zero-duration call
/// returns the validated input exactly.
///
/// Elliptic arcs are limited to 2²⁰ periods of the represented input orbit.
/// Once the arc reaches half a period,
/// time reduction also requires an estimated phase uncertainty of at most 1e-7.
/// The elapsed half-period test accounts for uncertainty in the orbital energy.
/// Near an apoapsis or the period limit a compensated time can replace the
/// reduced one. A tangential departure that ends very close to an odd half-turn
/// is reconstructed from its compensated offset instead.
///
/// Write α = 2 − |r₀||v₀|²/μ = |r₀|/a with the semi-major axis a, and e for
/// the eccentricity. A start is tangential if its radial speed is at most
/// `64 * f64::EPSILON` of the local circular speed. The phase limit does not
/// bound the relative error of a small velocity. An estimate of that error, at
/// most 1e-8, is also required in these cases and no others:
///
/// * a compensated time replaces the reduced one;
/// * the final radius is at least a, periods were removed and the start is not
///   tangential;
/// * the final radius is at least a and larger than |r₀|, no period was
///   removed, 1 − e² ≤ 2⁻⁷ and the start is not tangential;
/// * the final radius is at least a, |α| < 2⁻¹⁰ and the mean anomaly can reach
///   one radian;
/// * an unreduced short arc starts resolvably beyond a, as defined below.
///   For 1 − e² ≤ 2⁻⁷ the local estimate covers outward motion and possible
///   radial cancellation. For any shape it also covers resolved outward
///   starts or possible radial cancellation when the estimated radius
///   interval includes the starting radius.
///
/// Any other tangential start is limited only by the phase policy. After many
/// turns its velocity can be wrong by more than a relative 1e-8. The largest
/// measured error is about 3e-7, close to the effect of rounding the inputs.
///
/// A bound start with α ≤ 2⁻⁸ whose final radius is at least a requires a
/// certified radial sign. Here the apoapsis is at least 511 starting radii
/// away. When rounding overlaps the energy threshold, compensated energy
/// refines the classification, and an interval still touching it keeps the
/// sign check. The returned state must express the physical sign or the call
/// is out of range.
///
/// A short arc lasts at most a quarter of √(|r₀|³/μ). Its start is
/// resolvably beyond a when α − 1 exceeds the estimated uncertainty in α.
/// On an unreduced short arc from such a start, a second sign check applies
/// when the initial motion along the signed arc is resolvably outward and
/// rounding can hide the radius change. The sign of the initial dot can
/// require compensated products even for a start classified as tangential
/// by the phase calculation. A compensated radial product can also improve
/// the velocity when the radius change is visible.
///
/// Other apsis arrivals are subject to the vector and phase limits described
/// here. An unresolved sign of r·v can still be consistent with those limits.
///
/// The elapsed time's estimated uncertainty is checked against the local
/// orbital time scale when the final radius is below the initial radius or
/// when any periods were removed. The latter check includes uncertainty in
/// the removed periods, even if the reduced time is zero. Long arcs near
/// escape use a compensated energy calculation when the sign or size of the
/// conic parameter can materially change the result. A state can be resolved
/// even when exact zero energy cannot be established. On strongly incoming
/// hyperbolic arcs, time uncertainty must also resolve motion across the
/// final radius at the local speed. These are domain limits.
///
/// # Errors
///
/// Returns [`Error::InvalidMu`] for a nonpositive or nonfinite parameter,
/// [`Error::NonFinite`] for nonfinite state or time, and
/// [`Error::SingularOrigin`] for zero initial position. Rest and initial states
/// whose position and velocity have relative angular separation at most
/// `32 * f64::EPSILON` give [`Error::DegenerateOrbit`]. The test uses the
/// exact represented components. Unsupported numerical scales, insufficient
/// phase, radius, velocity or energy resolution and nonrepresentable output give
/// [`Error::OutOfRange`]. The same error applies if the output position and
/// velocity lose their relative angular separation at the initial-state limit.
///
/// [`Error::NoConvergence`] means that no root was established. Either the
/// bounded search or iteration budget ran out, or scales beyond the exponent
/// range leave no finite sample on the far side of the root, or the bracket
/// cannot shrink with finite samples of opposite residual signs and a
/// residual within the rounding bound of the time equation. A root within
/// that bound is usable when its time error resolves the endpoint. If that
/// state or its time error cannot be resolved, the error is `OutOfRange`.
///
/// ```
/// use astra_math::geometry::{Point3, Vector3, Velocity};
/// use astra_math::kepler::{InertialState, propagate};
/// let initial = InertialState {
///     position: Point3(Vector3::new(1.0, 0.0, 0.0)),
///     velocity: Velocity(Vector3::new(0.0, 1.0, 0.0)),
/// };
/// let quarter = propagate(initial, 1.0, std::f64::consts::FRAC_PI_2)?;
/// assert!(quarter.position.0.is_finite() && quarter.velocity.0.is_finite());
/// assert!((quarter.position.0 - Vector3::new(0.0, 1.0, 0.0)).norm() < 1e-12);
/// assert!((quarter.velocity.0 - Vector3::new(-1.0, 0.0, 0.0)).norm() < 1e-12);
/// # Ok::<(), astra_math::Error>(())
/// ```
pub fn propagate(initial: InertialState, mu: f64, seconds: f64) -> Result<InertialState, Error> {
    check_mu(mu)?;
    let position = initial.position.0;
    let velocity = initial.velocity.0;
    if !(position.is_finite() && velocity.is_finite() && seconds.is_finite()) {
        return Err(Error::NonFinite);
    }
    if position == Vector3::ZERO {
        return Err(Error::SingularOrigin);
    }
    if !resolved_orbital_plane(position, velocity) {
        return Err(Error::DegenerateOrbit);
    }
    if seconds == 0.0 {
        return Ok(initial);
    }

    let length_scale = position.norm();
    let squared_speed_scale = mu / length_scale;
    let speed_scale = if squared_speed_scale.is_normal() {
        squared_speed_scale.sqrt()
    } else {
        mu.sqrt() / length_scale.sqrt()
    };
    if !(length_scale.is_normal() && speed_scale.is_normal()) {
        return Err(Error::OutOfRange);
    }
    let elapsed = dimensionless_time(seconds, speed_scale, length_scale);
    if !elapsed.is_normal() {
        return Err(Error::OutOfRange);
    }
    let unit_position = Direction::new(position)?.vector();
    let scaled_velocity = Vector3::new(
        velocity.x / speed_scale,
        velocity.y / speed_scale,
        velocity.z / speed_scale,
    );
    if !resolved_components(position, unit_position)
        || !resolved_components(velocity, scaled_velocity)
    {
        return Err(Error::OutOfRange);
    }
    let squared_speed = velocity.dot(velocity);
    // Use the component dot product directly when both squares are resolved.
    let scaled_squared_speed = if squared_speed.is_normal() && squared_speed_scale.is_normal() {
        squared_speed / squared_speed_scale
    } else {
        scaled_velocity.dot(scaled_velocity)
    };
    let alpha = 2.0 - scaled_squared_speed;
    if !alpha.is_finite() {
        return Err(Error::OutOfRange);
    }
    // The unrefined energy includes rounding of the independent norm and
    // speed calculations, including the square-root scaling fallback.
    let raw_uncertainty = ROUNDING_GUARD * scaled_squared_speed.max(2.0);
    let sensitive_ellipse = alpha.abs() < NEAR_ESCAPE_ELLIPTIC_ALPHA
        && may_approach_apoapsis(alpha + raw_uncertainty, elapsed);
    let radial_speed = unit_position.dot(scaled_velocity);
    let starts_near_apsis = radial_speed.abs() <= ROUNDING_GUARD;
    // Refine only when the cheap interval straddles the signed limit.
    // Any remaining overlap uses the sign guard, including exact equality.
    let near_escape = if alpha + raw_uncertainty <= CERTIFIED_SIGN_ALPHA {
        true
    } else if alpha - raw_uncertainty > CERTIFIED_SIGN_ALPHA {
        false
    } else {
        let scaled = ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale)?;
        scaled.alpha_may_require_sign()
    };
    // |q × u|² = |u|² - σ² for a unit position q, so this compares 1 - e².
    let elongated = alpha * (scaled_squared_speed - radial_speed * radial_speed) <= ELONGATED;
    // Inside the semi-major axis the initial elliptic mean anomaly is
    // within pi/2 of periapsis. This time screen allows a nonzero radial
    // component to shift arrival at apoapsis to either side of pi.
    let tangential_half_turn = if !sensitive_ellipse
        && alpha > 0.0
        && alpha < 1.0
        && elapsed.abs() >= std::f64::consts::FRAC_PI_2 * (1.0 - ROUNDING_GUARD)
        && starts_near_apsis
    {
        uncertain_elapsed_half_turn(
            alpha,
            raw_uncertainty,
            elapsed,
            radial_speed,
            unit_position,
            scaled_velocity,
        )
    } else {
        None
    };
    let (alpha, energy_uncertainty, unresolved_tail, precise_apoapsis) = if sensitive_ellipse
        || tangential_half_turn.is_some()
        || elapsed.abs() >= LONG_ESCAPE_TIME && alpha.abs() < NEAR_ESCAPE_ALPHA
    {
        let scaled = ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale)?;
        let (alpha, uncertainty, unresolved) =
            scaled.compensated_alpha(elapsed, tangential_half_turn.is_some())?;
        // At a tangential departure 1 − α is the signed eccentricity.
        // Its positive sign must be resolved to identify the initial
        // apsis as periapsis, including when the orbit is nearly circular.
        let precise = match tangential_half_turn {
            Some(half_turns) if alpha > 0.0 && 1.0 - alpha > uncertainty => {
                scaled.precise_apoapsis(alpha, uncertainty, seconds, half_turns, near_escape)
            }
            _ => Ok(None),
        };
        (alpha, uncertainty, unresolved, precise)
    } else {
        (alpha, raw_uncertainty, false, Ok(None))
    };
    let possible_crossing =
        sensitive_ellipse && unresolved_half_turn(alpha, energy_uncertainty, elapsed);
    let (nominal_time, check_cap) = if alpha > 0.0 {
        reduce_elliptic_time(alpha, elapsed, energy_uncertainty)?
    } else {
        (elapsed, false)
    };
    if possible_crossing && alpha > energy_uncertainty && !unresolved_tail {
        return Err(Error::OutOfRange);
    }
    let folded = elapsed != nominal_time;
    let refine_fold = folded
        && if starts_near_apsis {
            alpha - 1.0 > energy_uncertainty
                && uncertain_outer_phase(
                    alpha,
                    energy_uncertainty,
                    elapsed,
                    nominal_time,
                    scaled_squared_speed,
                )
        } else {
            possible_folded_apoapsis(
                alpha,
                energy_uncertainty,
                elapsed,
                nominal_time,
                radial_speed,
            )
        };
    // If the shifted odd apsis lies outside the tiny centered formula,
    // certify the actual corrected epoch with the same bounded solve.
    let shifted_apsis = tangential_half_turn.is_some()
        && 1.0 - alpha > energy_uncertainty
        && matches!(precise_apoapsis, Ok(None));
    let folded_phase = if check_cap || refine_fold || shifted_apsis {
        let scaled = ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale)?;
        let turns = removed_elliptic_turns(alpha * alpha.sqrt(), elapsed, nominal_time);
        Some(scaled.folded_phase(alpha, elapsed, seconds, turns, check_cap)?)
    } else {
        None
    };
    let (time, radial_speed) = folded_phase
        .as_ref()
        .map_or((nominal_time, radial_speed), |phase| {
            (phase.time, phase.radial_speed)
        });
    // A nonzero duration can reduce to zero even for a nearly circular
    // outer start when the energy interval includes α = 1. Check the
    // crossing and local phase before returning the initial state.
    if time == 0.0 {
        return if !possible_crossing && resolved_local_phase(alpha, elapsed, nominal_time, 1.0) {
            Ok(initial)
        } else {
            Err(Error::OutOfRange)
        };
    }
    let time_sign = time.signum();
    let anomaly_scale = alpha.abs().sqrt();
    let signed_radial_speed = radial_speed * time_sign;
    let incoming = if alpha < 0.0 && signed_radial_speed * anomaly_scale < -0.5 * (1.0 - alpha) {
        let normal =
            scaled_orbital_normal(position, velocity, length_scale, speed_scale) * time_sign;
        Some(Incoming::new(
            normal,
            unit_position,
            -alpha,
            anomaly_scale,
            signed_radial_speed,
        ))
    } else {
        None
    };
    let equation = Equation {
        alpha,
        anomaly_scale,
        radial_speed: signed_radial_speed,
        incoming: incoming.as_ref(),
    };
    let sample = if equation.incoming.is_some() {
        equation.solve::<true>(time.abs())?
    } else {
        equation.solve::<false>(time.abs())?
    };
    let radius = sample.radius;
    if radius <= sample.radius_roundoff
        || !resolved_local_phase(alpha, elapsed, nominal_time, radius)
        || (equation.incoming.is_some()
            && !resolved_transit(alpha, ROUNDING_GUARD * elapsed.abs(), radius))
    {
        return Err(Error::OutOfRange);
    }

    // Check this after the bounded solve so a bracket that never reaches
    // the requested time still reports NoConvergence.
    if unresolved_tail || possible_crossing {
        return Err(Error::OutOfRange);
    }

    // Estimate the endpoint velocity where its error can reach the limit. Near
    // escape, an endpoint on the outer half also needs a certified radial sign.
    let outer_half = alpha * radius >= 1.0;
    let certify_outer_sign = near_escape
        && alpha > 0.0
        && (alpha + energy_uncertainty) * (radius + sample.radius_roundoff) >= 1.0 - ROUNDING_GUARD;
    let moved_outward = !starts_near_apsis && radius > 1.0;
    let radius_change_unresolved = (radius - 1.0).abs() <= sample.radius_roundoff;
    let mut certified_sign = None;
    let mut refined_radial = None;
    let mut short_energy = None;
    let mut short_dot = None;
    let velocity_resolved = if let Some(phase) = &folded_phase {
        // Near escape a compensated time always ends close to apoapsis.
        let radial = equation.resolved_folded_phase(
            sample,
            phase,
            unit_position,
            scaled_velocity,
            near_escape,
        )?;
        certified_sign = near_escape.then_some(radial * time_sign);
        true
    } else if !folded
        && alpha - 1.0 > energy_uncertainty
        && (elongated || radius_change_unresolved)
        && let Some((phase, direction)) = equation.short_arc(
            time,
            energy_uncertainty,
            absolute_dot_scale(unit_position, scaled_velocity),
            elongated && moved_outward,
            radius_change_unresolved,
            || {
                short_energy =
                    ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale).ok();
                short_energy
                    .as_ref()
                    .is_some_and(|scaled| scaled.starts_outward(time_sign, &mut short_dot))
            },
        )
    {
        // Slow arcs need an estimate that scales with their own motion.
        equation.resolved_folded_phase(sample, &phase, unit_position, scaled_velocity, false)?;
        if let Some(direction) = direction {
            // Sum the small radius increment separately. A loose bound
            // on the whole radius would classify visible growth as lost.
            let quadratic = (1.0 - alpha) * sample.g2;
            let increment = signed_radial_speed.mul_add(sample.g1, quadratic);
            let increment_error = ROUNDING_GUARD
                * ((signed_radial_speed * sample.g1).abs() + quadratic.abs())
                + phase.radial_speed_error * sample.g1.abs()
                + phase.energy_error * sample.g2;
            let minimum_change = (increment.abs() - increment_error)
                .max(0.0)
                .copysign(increment);
            let scaled = match short_energy.take() {
                Some(scaled) => scaled,
                None => ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale)?,
            };
            let invisible_growth = 1.0 + minimum_change == 1.0
                && scaled.short_radius_change_can_round_to_zero(sample, time, &mut short_dot)?;
            if direction.linear.abs() > direction.uncertainty {
                certified_sign = invisible_growth.then_some(direction.linear.signum() * time_sign);
            } else {
                let radial = scaled
                    .tiny_apsis_product(
                        seconds,
                        direction.time_upper,
                        direction.radial_upper,
                        &mut short_dot,
                    )
                    .or_else(|_| {
                        scaled
                            .apsis_radial_product(seconds, 0.0, true, short_dot.as_ref())
                            .ok_or(Error::OutOfRange)
                    });
                if invisible_growth {
                    certified_sign = Some(radial?.signum());
                }
                if let Ok(radial) = radial {
                    refined_radial = Some((radial, scaled.length_power, scaled.speed_power));
                }
            }
        }
        true
    } else {
        false
    };
    let certify_general_sign = certify_outer_sign && matches!(precise_apoapsis, Ok(None));
    let check_outer_velocity = outer_half
        && (sensitive_ellipse || folded && !starts_near_apsis || elongated && moved_outward);
    if !velocity_resolved && (certify_general_sign || check_outer_velocity) {
        let mean = mean_anomaly(alpha, elapsed);
        let reduced_mean = mean_anomaly(alpha, time);
        let phase_error = mean * (ROUNDING_GUARD + 2.0 * energy_uncertainty / alpha);
        let radial = equation
            .resolved_apoapsis(
                sample,
                energy_uncertainty,
                (reduced_mean, phase_error),
                unit_position,
                scaled_velocity,
                (certify_general_sign, check_outer_velocity),
            )
            .or_else(|_| {
                let scaled = ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale)?;
                let (energy_error, phase_error) =
                    scaled.reduced_phase_error(alpha, elapsed, time, seconds, reduced_mean)?;
                equation.resolved_apoapsis(
                    sample,
                    energy_error,
                    (reduced_mean, phase_error),
                    unit_position,
                    scaled_velocity,
                    (certify_general_sign, check_outer_velocity),
                )
            })?;
        certified_sign = certify_general_sign.then_some(radial * time_sign);
    }

    let precise_apoapsis = precise_apoapsis?;
    if refined_radial.is_none()
        && precise_apoapsis
            .as_ref()
            .is_none_or(|apsis| apsis.radial_product.is_none())
        && certified_sign.is_none()
        && !certify_outer_sign
        && outer_half
        && (1.0 - alpha).abs() > energy_uncertainty
        && equation.radial_cancels(
            sample,
            energy_uncertainty,
            absolute_dot_scale(unit_position, scaled_velocity),
            elapsed,
        )
        && let Some(scaled) = short_energy
            .or_else(|| ScaledEnergy::new(position, velocity, mu, length_scale, speed_scale).ok())
    {
        let parity = f64::from(alpha < 1.0);
        let half_turns = ((mean_anomaly(alpha, elapsed) / std::f64::consts::PI - parity) * 0.5)
            .round()
            .mul_add(2.0, parity);
        // The optional expansion uses the same binary-scaled input vectors.
        if let Some(radial) =
            scaled.apsis_radial_product(seconds, half_turns, false, short_dot.as_ref())
        {
            refined_radial = Some((radial, scaled.length_power, scaled.speed_power));
        }
    }

    let (g1, g2, radial_speed, radius) = if let Some(apoapsis) = &precise_apoapsis {
        let radius = apoapsis
            .radial_speed
            .mul_add(apoapsis.g1, (1.0 - alpha).mul_add(apoapsis.g2, 1.0));
        (apoapsis.g1, apoapsis.g2, apoapsis.radial_speed, radius)
    } else {
        (sample.g1 * time_sign, sample.g2, radial_speed, radius)
    };

    let (position, mut velocity) = if let Some(incoming) = equation.incoming
        && sample.incoming_decay >= 0.0
    {
        let (position, velocity) =
            incoming.reconstruct(unit_position, &equation, sample, sample.incoming_decay)?;
        (
            position * length_scale,
            velocity * (speed_scale * time_sign),
        )
    } else {
        let position_coefficient = radial_speed.mul_add(g2, g1);
        // Rewrite 1 - G2/ρ so near-escape arcs do not subtract two values
        // close to one when reconstructing the transverse velocity.
        let velocity_coefficient = (-alpha).mul_add(g2, radial_speed.mul_add(g1, 1.0)) / radius;
        let position =
            (unit_position * (1.0 - g2) + scaled_velocity * position_coefficient) * length_scale;
        let velocity =
            (unit_position * (-g1 / radius) + scaled_velocity * velocity_coefficient) * speed_scale;
        (position, velocity)
    };
    if let Some((radial, length_power, speed_power)) = refined_radial.or_else(|| {
        precise_apoapsis
            .as_ref()
            .and_then(|apsis| apsis.radial_product)
    }) {
        velocity = apsis_velocity(position, velocity, radial, length_power, speed_power);
    }
    if !resolved_orbital_plane(position, velocity) {
        return Err(Error::OutOfRange);
    }
    // A sign proved for the physical orbit must also be present in the
    // represented output, including after rounding its Cartesian components.
    if let Some(radial_sign) = precise_apoapsis
        .and_then(|apsis| apsis.radial_sign)
        .or(certified_sign)
    {
        let position_power =
            binary_scale(position.x.abs().max(position.y.abs()).max(position.z.abs()));
        let velocity_power =
            binary_scale(velocity.x.abs().max(velocity.y.abs()).max(velocity.z.abs()));
        let signed_dot = compensated_dot(
            divide(position, position_power),
            divide(velocity, velocity_power),
        ) * radial_sign;
        if signed_dot <= 16.0 * f64::from_bits(1) {
            return Err(Error::OutOfRange);
        }
    }
    if let Some(incoming) = equation.incoming {
        let p = Direction::new(position)
            .map_err(|_| Error::OutOfRange)?
            .vector();
        let v = Direction::new(velocity)
            .map_err(|_| Error::OutOfRange)?
            .vector();
        let orientation = p.cross(v).dot(incoming.normal) * time_sign;
        if !orientation.is_finite() || orientation <= 0.0 {
            return Err(Error::OutOfRange);
        }
    }
    Ok(InertialState {
        position: Point3(position),
        velocity: Velocity(velocity),
    })
}

fn resolved_local_phase(alpha: f64, elapsed: f64, reduced_time: f64, radius: f64) -> bool {
    let removed_periods = reduced_time != elapsed;
    if !removed_periods && radius >= 1.0 {
        return true;
    }
    let elapsed_uncertainty = ROUNDING_GUARD * elapsed.abs();
    let time_uncertainty = if removed_periods {
        // The period depends on α^(-3/2). The bound on allowed ellipse
        // periods keeps the subtraction and the division by α finite.
        let removed_time = (elapsed - reduced_time).abs();
        elapsed_uncertainty.max(ROUNDING_GUARD * removed_time / alpha)
    } else {
        elapsed_uncertainty
    };
    // The local time scale is proportional to ρ^(3/2). For large radii,
    // divide before comparing so the equivalent scale need not be formed.
    if radius >= 1.0 {
        time_uncertainty <= PHASE_RESOLUTION_LIMIT
            || time_uncertainty / radius <= PHASE_RESOLUTION_LIMIT * radius.sqrt()
    } else {
        time_uncertainty <= PHASE_RESOLUTION_LIMIT * radius * radius.sqrt()
    }
}

fn resolved_transit(alpha: f64, time_uncertainty: f64, radius: f64) -> bool {
    // From energy, the local dimensionless speed is sqrt(2/ρ - α). It can
    // round below zero at the apoapsis of a nearly radial ellipse.
    // Compare times to avoid multiplying a large speed by an uncertainty.
    let squared_speed = (2.0 / radius - alpha).max(0.0);
    let speed = if squared_speed.is_finite() {
        squared_speed.sqrt()
    } else {
        (-alpha)
            .sqrt()
            .hypot(std::f64::consts::SQRT_2 / radius.sqrt())
    };
    let allowed_time_error = (PHASE_RESOLUTION_LIMIT * radius) / speed;
    time_uncertainty <= allowed_time_error
}

fn resolved_components(raw: Vector3, scaled: Vector3) -> bool {
    (scaled.x.is_normal() || raw.x == 0.0)
        && (scaled.y.is_normal() || raw.y == 0.0)
        && (scaled.z.is_normal() || raw.z == 0.0)
}

fn resolved_orbital_plane(position: Vector3, velocity: Vector3) -> bool {
    let position_squared = position.dot(position);
    let velocity_squared = velocity.dot(velocity);
    let scale = position_squared * velocity_squared;
    let clearly_resolved = 2.0 * MIN_ANGULAR_SEPARATION;
    let cutoff = (clearly_resolved * clearly_resolved) * scale;
    if position_squared.is_normal() && velocity_squared.is_normal() && cutoff.is_normal() {
        let normal = position.cross(velocity);
        let normal_squared = normal.dot(normal);
        // Each rounded difference of products contributes at most a few
        // epsilons of sqrt(scale) in absolute error, including the norm
        // scale's rounding. A 32-epsilon margin covers the three errors
        // and the square-and-sum and cutoff roundings. Normal aggregates
        // also keep gradual underflow negligible on this scale.
        if normal_squared > cutoff {
            return true;
        }
    }
    if !position.is_finite()
        || !velocity.is_finite()
        || position == Vector3::ZERO
        || velocity == Vector3::ZERO
    {
        return false;
    }
    exact_orbital_plane(position, velocity)
}

#[derive(Clone, Copy)]
struct BinaryComponent {
    significand: u64,
    exponent: i32,
    negative: bool,
}

impl BinaryComponent {
    fn new(value: f64) -> Self {
        let bits = value.to_bits();
        let biased = ((bits >> 52) & 0x7ff) as i32;
        let fraction = bits & ((1_u64 << 52) - 1);
        Self {
            significand: if biased == 0 {
                fraction
            } else {
                fraction | (1_u64 << 52)
            },
            exponent: biased.max(1) - 1075,
            negative: bits >> 63 != 0,
        }
    }
}

// Four finite binary64 factors have no bit below 2^-4296 and their
// product is smaller than 2^4096. The doubled cross terms shift by at
// most 95 bits, and fewer than 32 terms add at most five carry bits.
const PLANE_LOW_EXPONENT: i32 = -4296;
const PLANE_WORDS: usize = 133;

#[cold]
fn exact_orbital_plane(position: Vector3, velocity: Vector3) -> bool {
    let p = [position.x, position.y, position.z].map(BinaryComponent::new);
    let v = [velocity.x, velocity.y, velocity.z].map(BinaryComponent::new);
    let mut terms = [[0_u64; PLANE_WORDS]; 2];

    // Compare 2^94 |p × v|² against |p|² |v|², distributing each square
    // into products of four exact integer significands. No rounded tie
    // can hide either sign of the difference.
    const ANGULAR_SHIFT: i32 = 94;
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        accumulate_plane_term(&mut terms, [p[i], v[j], p[i], v[j]], ANGULAR_SHIFT, false);
        accumulate_plane_term(&mut terms, [p[j], v[i], p[j], v[i]], ANGULAR_SHIFT, false);
        accumulate_plane_term(
            &mut terms,
            [p[i], v[j], p[j], v[i]],
            ANGULAR_SHIFT + 1,
            true,
        );
    }
    for p in p {
        for v in v {
            accumulate_plane_term(&mut terms, [p, p, v, v], 0, true);
        }
    }
    terms[0].iter().rev().cmp(terms[1].iter().rev()).is_gt()
}

fn accumulate_plane_term(
    terms: &mut [[u64; PLANE_WORDS]; 2],
    factors: [BinaryComponent; 4],
    shift: i32,
    subtract: bool,
) {
    if factors.iter().any(|factor| factor.significand == 0) {
        return;
    }
    let mut product = [1_u64, 0, 0, 0];
    let mut exponent = shift;
    let mut negative = subtract;
    for factor in factors {
        let mut carry = 0;
        for word in &mut product {
            let extended = u128::from(*word) * u128::from(factor.significand) + carry;
            *word = extended as u64;
            carry = extended >> 64;
        }
        exponent += factor.exponent;
        negative ^= factor.negative;
    }

    let accumulator = &mut terms[usize::from(negative)];
    let offset = (exponent - PLANE_LOW_EXPONENT) as usize;
    let mut index = offset / 64;
    let shift = offset % 64;
    let mut carry = 0;
    for word in product {
        let extended = (u128::from(word) << shift) + carry + u128::from(accumulator[index]);
        accumulator[index] = extended as u64;
        carry = extended >> 64;
        index += 1;
    }
    while carry != 0 {
        let extended = u128::from(accumulator[index]) + carry;
        accumulator[index] = extended as u64;
        carry = extended >> 64;
        index += 1;
    }
}

fn dimensionless_time(seconds: f64, speed_scale: f64, length_scale: f64) -> f64 {
    let inverse_time_scale = speed_scale / length_scale;
    if inverse_time_scale.is_normal() {
        return seconds * inverse_time_scale;
    }
    let seconds_per_length = seconds / length_scale;
    if seconds_per_length.is_normal() {
        seconds_per_length * speed_scale
    } else {
        (seconds * speed_scale) / length_scale
    }
}

fn mean_anomaly(alpha: f64, elapsed: f64) -> f64 {
    // Multiplying time first retains the scale even when alpha^(3/2)
    // alone would underflow.
    (elapsed.abs() * alpha) * alpha.sqrt()
}

fn may_approach_apoapsis(upper_alpha: f64, elapsed: f64) -> bool {
    // At small alpha, D cannot reach 1.5 until the mean anomaly exceeds
    // one radian. Use the same lower gate before deciding to refine alpha.
    upper_alpha > 0.0 && mean_anomaly(upper_alpha, elapsed) >= 1.0
}

fn uncertain_elapsed_half_turn(
    alpha: f64,
    energy_uncertainty: f64,
    elapsed: f64,
    radial_speed: f64,
    position: Vector3,
    velocity: Vector3,
) -> Option<f64> {
    use std::f64::consts::PI;

    let relative = energy_uncertainty / alpha;
    let mean = mean_anomaly(alpha, elapsed);
    if relative > 1.0 / 16.0 || mean > TAU * (MAX_PERIODS + 1.0) {
        return None;
    }
    // Index the possible apsis by the unreduced elapsed phase, even
    // when the bounded solve folds this epoch into the opposite sign.
    // The limit also keeps the integer index and its square exact.
    let half_turns = 2.0 * (mean / TAU).floor() + 1.0;
    let uncertainty = mean * (ROUNDING_GUARD + 2.0 * relative);
    let distance = (mean - half_turns * PI).abs();
    if distance <= uncertainty {
        return Some(half_turns);
    }
    let eccentric_lower = 1.0 - alpha - energy_uncertainty;
    if eccentric_lower <= 0.0 {
        return None;
    }
    // The small nonzero radial term shifts the physical turning point.
    // Bound the products' cancellation separately from the result.
    let dot_scale = (position.x * velocity.x).abs()
        + (position.y * velocity.y).abs()
        + (position.z * velocity.z).abs();
    let b_upper =
        alpha.sqrt() * (radial_speed.abs() + ROUNDING_GUARD * dot_scale) * (1.0 + relative);
    ((distance - uncertainty) * eccentric_lower <= (alpha + energy_uncertainty) * b_upper)
        .then_some(half_turns)
}

fn uncertain_outer_phase(
    alpha: f64,
    energy_uncertainty: f64,
    elapsed: f64,
    reduced: f64,
    squared_speed: f64,
) -> bool {
    let mean = mean_anomaly(alpha, elapsed);
    let reduced_mean = mean_anomaly(alpha, reduced);
    let phase_error = mean * (ROUNDING_GUARD + 2.0 * energy_uncertainty / alpha);
    // An outer departure with D >= 1.5 has angle at most pi/3, hence
    // mean anomaly below pi/3 + sin(pi/3). Leave opposite-apsis
    // transfers to the ordinary solve. For a small outer departure D
    // stays above one and the speed is at least the initial speed.
    reduced_mean <= 2.0 + phase_error
        && (reduced_mean > 1.0
            || phase_error > 2.5e-9 * (squared_speed / alpha).sqrt()
            || (alpha - 1.0) * reduced_mean <= 8.0 * (phase_error + ROUNDING_GUARD))
}

fn unresolved_half_turn(alpha: f64, energy_uncertainty: f64, elapsed: f64) -> bool {
    let upper_alpha = (alpha + energy_uncertainty).max(0.0);
    // Both elapsed turns and n / alpha increase with positive alpha.
    // Include the time scaling and the rounding of the upper bound.
    let upper_turns = mean_anomaly(upper_alpha, elapsed) * ((1.0 + 2.0 * ROUNDING_GUARD) / TAU);
    upper_turns >= 0.5 && upper_turns * ROUNDING_GUARD / upper_alpha > PHASE_RESOLUTION_LIMIT
}

fn possible_folded_apoapsis(
    alpha: f64,
    energy_uncertainty: f64,
    elapsed: f64,
    reduced: f64,
    radial_speed: f64,
) -> bool {
    use std::f64::consts::PI;

    let relative = energy_uncertainty / alpha;
    let mean = mean_anomaly(alpha, elapsed);
    let time_error = mean * (ROUNDING_GUARD + 2.0 * relative);
    let a = mean_anomaly(alpha, reduced);
    let c = 1.0 - alpha;
    let root = alpha.sqrt();
    let b = root * radial_speed.abs();
    let b_error = root * (ROUNDING_GUARD + radial_speed.abs() * relative);
    let distance = if c >= 0.0 { PI - a } else { a };
    // At apoapsis the mean anomaly equals the angular anomaly plus
    // the signed coefficient b. Since atan(x) <= x, the displacement
    // from zero or pi is at most alpha * |b| / |c|. Compare products
    // so the check also accounts for uncertainty near c = 0.
    (distance - time_error).max(0.0) * (c.abs() - energy_uncertainty).max(0.0)
        <= (alpha + energy_uncertainty) * (b + b_error)
}

fn reduce_elliptic_time(alpha: f64, time: f64, uncertainty: f64) -> Result<(f64, bool), Error> {
    let period = TAU / (alpha * alpha.sqrt());
    let periods = time.abs() / period;
    if periods >= 0.5 && periods * ROUNDING_GUARD / alpha > PHASE_RESOLUTION_LIMIT {
        return Err(Error::OutOfRange);
    }
    // A legal near-cap orbit has small relative energy uncertainty
    // under the phase proxy. Even a 1/16 relative uncertainty cannot
    // change the elapsed turns by a quarter of the cap in this window.
    let check_cap = if (0.75 * MAX_PERIODS..=1.25 * MAX_PERIODS).contains(&periods) {
        let relative = uncertainty / alpha;
        relative <= 1.0 / 16.0
            && (periods - MAX_PERIODS).abs() <= periods * (2.0 * relative + 2.0 * ROUNDING_GUARD)
    } else {
        false
    };
    if periods > MAX_PERIODS && !check_cap {
        return Err(Error::OutOfRange);
    }
    if periods <= 0.5 {
        return Ok((time, check_cap));
    }
    let partial = time % period;
    if partial.abs() > 0.5 * period {
        Ok((partial - period.copysign(partial), check_cap))
    } else {
        Ok((partial, check_cap))
    }
}

fn removed_elliptic_turns(angular_rate: f64, elapsed: f64, reduced: f64) -> f64 {
    // Use the period that produced the remainder, before any phase
    // correction. The quotient error is small compared with half a
    // turn throughout the supported integer range.
    let period = TAU / angular_rate;
    ((elapsed - reduced).abs() / period).round()
}

fn scale_exponent(value: f64) -> i32 {
    ((value.to_bits() >> 52) & 0x7ff) as i32 - 1023
}

fn binary_scale(value: f64) -> f64 {
    f64::from_bits(value.to_bits() & (0x7ff << 52)).max(f64::MIN_POSITIVE)
}

fn divide(vector: Vector3, scale: f64) -> Vector3 {
    Vector3::new(vector.x / scale, vector.y / scale, vector.z / scale)
}

fn sum_with_error(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let rounded_b = sum - a;
    (sum, (a - (sum - rounded_b)) + (b - rounded_b))
}

fn squared_norm_with_error(value: Vector3) -> (f64, f64) {
    let x = value.x * value.x;
    let y = value.y * value.y;
    let z = value.z * value.z;
    let (xy, xy_error) = sum_with_error(x, y);
    let (squared_norm, sum_error) = sum_with_error(xy, z);
    let x_error = value.x.mul_add(value.x, -x);
    let y_error = value.y.mul_add(value.y, -y);
    let z_error = value.z.mul_add(value.z, -z);
    let correction = x_error + y_error + z_error + xy_error + sum_error;
    (squared_norm, correction)
}

// The exponent of a finite nonzero value's least significant set bit.
fn least_bit_exponent(value: f64) -> i32 {
    let exponent = scale_exponent(value);
    let fraction = value.to_bits() & ((1_u64 << 52) - 1);
    if exponent == -1023 {
        -1074 + fraction.trailing_zeros() as i32
    } else {
        exponent - 52 + fraction.trailing_zeros().min(52) as i32
    }
}

fn exact_product(a: f64, b: f64) -> Option<(f64, f64)> {
    if !(a.is_finite() && b.is_finite()) {
        return None;
    }
    if a == 0.0 || b == 0.0 {
        return Some((0.0, 0.0));
    }
    // Reject products whose lowest bit cannot be stored even in the low part.
    if least_bit_exponent(a) + least_bit_exponent(b) < -1074 {
        return None;
    }
    let rounded = a * b;
    rounded
        .is_finite()
        .then(|| (rounded, a.mul_add(b, -rounded)))
}

fn expansion<const N: usize>(terms: [f64; N]) -> ([f64; N], usize) {
    // Grow a nonoverlapping expansion using TwoSum. Every new term adds at
    // most one component. The exact sum is zero iff no nonzero parts remain.
    let mut expansion = [0.0; N];
    let mut len = 0;
    for mut term in terms {
        let mut next_len = 0;
        for index in 0..len {
            let (sum, residual) = sum_with_error(term, expansion[index]);
            if residual != 0.0 {
                expansion[next_len] = residual;
                next_len += 1;
            }
            term = sum;
        }
        if term != 0.0 {
            expansion[next_len] = term;
            next_len += 1;
        }
        len = next_len;
    }
    (expansion, len)
}

fn expansion_sum<const N: usize>(terms: [f64; N]) -> f64 {
    let (parts, len) = expansion(terms);
    parts[..len].iter().sum()
}

fn exact_squared_norm_matches(value: Vector3, (target, target_error): (f64, f64)) -> bool {
    let (Some((x, dx)), Some((y, dy)), Some((z, dz))) = (
        exact_product(value.x, value.x),
        exact_product(value.y, value.y),
        exact_product(value.z, value.z),
    ) else {
        return false;
    };
    expansion([x, dx, y, dy, z, dz, -target, -target_error]).1 == 0
}

struct ScaledEnergy {
    position: Vector3,
    velocity: Vector3,
    length_power: f64,
    speed_power: f64,
    mu: f64,
    radius: (f64, f64),
    squared_speed: (f64, f64),
    exact_scaling: bool,
}

struct ApoapsisPhase {
    g1: f64,
    g2: f64,
    radial_speed: f64,
    // Present only where the caller needs a certified sign.
    radial_sign: Option<f64>,
    radial_product: Option<(f64, f64, f64)>,
}

struct ShortArcSign {
    linear: f64,
    uncertainty: f64,
    time_upper: f64,
    radial_upper: f64,
}

struct FoldedPhase {
    time: f64,
    radial_speed: f64,
    energy_error: f64,
    phase_error: f64,
    radial_speed_error: f64,
}

impl ScaledEnergy {
    // Construct the scaled values in the caller's storage.
    #[inline(always)]
    fn new(
        position: Vector3,
        velocity: Vector3,
        mu: f64,
        length: f64,
        speed: f64,
    ) -> Result<Self, Error> {
        let length_power = binary_scale(length);
        let speed_power = binary_scale(speed);
        let mu_power = binary_scale(mu);
        // Scale μ by the same combined power as r·v² without forming L·V².
        let exponent = scale_exponent(mu_power)
            - scale_exponent(length_power)
            - 2 * scale_exponent(speed_power);
        if !(-1022..=1023).contains(&exponent) {
            return Err(Error::OutOfRange);
        }
        let scaled_mu = (mu / mu_power) * f64::from_bits(((exponent + 1023) as u64) << 52);
        let scaled_position = divide(position, length_power);
        let scaled_velocity = divide(velocity, speed_power);
        let (radius_squared, squared_radius_error) = squared_norm_with_error(scaled_position);
        let scaled_radius = radius_squared.sqrt();
        // One correction for the square root recovers the first-order error
        // in the radius, including the low part of its squared norm.
        let radius_remainder = (-scaled_radius).mul_add(scaled_radius, radius_squared);
        let radius_error = (radius_remainder + squared_radius_error) / (2.0 * scaled_radius);
        let exact_scaling =
            scaled_position * length_power == position && scaled_velocity * speed_power == velocity;
        Ok(Self {
            position: scaled_position,
            velocity: scaled_velocity,
            length_power,
            speed_power,
            mu: scaled_mu,
            radius: (scaled_radius, radius_error),
            squared_speed: squared_norm_with_error(scaled_velocity),
            exact_scaling,
        })
    }

    fn alpha_may_require_sign(&self) -> bool {
        if !self.exact_scaling {
            return true;
        }
        // Evaluate α − 2⁻⁸ directly. The error of rounding α itself is too
        // large to classify some valid orbits on either side of the limit.
        let (distance, uncertainty) = refined_elliptic_energy(
            self.position,
            self.velocity,
            self.radius,
            self.squared_speed,
            self.mu,
            CERTIFIED_SIGN_ALPHA,
        );
        !distance.is_finite() || distance <= uncertainty
    }

    // Returns α, its absolute uncertainty and whether the tail is unresolved.
    fn compensated_alpha(
        &self,
        elapsed: f64,
        precise_epoch: bool,
    ) -> Result<(f64, f64, bool), Error> {
        let (scaled_radius, radius_error) = self.radius;
        let (squared_speed, squared_speed_error) = self.squared_speed;
        let scaled_mu = self.mu;
        let scaled_position = self.position;
        let scaled_velocity = self.velocity;
        let twice_mu = 2.0 * scaled_mu;
        let difference = (-squared_speed).mul_add(scaled_radius, twice_mu);
        let correction = squared_speed_error.mul_add(scaled_radius, squared_speed * radius_error);
        let alpha = (difference - correction) / scaled_mu;
        if !alpha.is_finite() {
            return Err(Error::OutOfRange);
        }

        let uncertainty = COMPENSATED_ENERGY_ROUNDOFF + 4.0 * f64::EPSILON * alpha.abs();
        let sensitive_ellipse = may_approach_apoapsis(alpha + uncertainty, elapsed);
        // The signed epoch calculation recovers its own low energy part.
        // It can keep this estimate once its sign and scale are resolved.
        if (!sensitive_ellipse || precise_epoch)
            && PHASE_RESOLUTION_LIMIT * alpha.abs() >= uncertainty
        {
            return Ok((alpha, uncertainty, false));
        }

        // Both expansions refer to the physical inputs only if rescaling
        // preserved every component, including any component near underflow.
        let exact_scaling = self.exact_scaling;
        let radius = scaled_radius + radius_error;
        let speed_squared = squared_speed + squared_speed_error;
        let exact_parabola = alpha.abs() <= uncertainty
            && exact_scaling
            && exact_product(radius, speed_squared) == Some((twice_mu, 0.0))
            && exact_product(radius, radius)
                .is_some_and(|square| exact_squared_norm_matches(scaled_position, square))
            && exact_squared_norm_matches(scaled_velocity, (speed_squared, 0.0));
        if exact_parabola {
            return Ok((0.0, 0.0, false));
        }
        if !sensitive_ellipse && !unresolved_energy(alpha, uncertainty, elapsed) {
            return Ok((alpha, uncertainty, false));
        }
        if !exact_scaling {
            return Ok((
                alpha,
                uncertainty,
                unresolved_energy(alpha, uncertainty, elapsed),
            ));
        }
        if sensitive_ellipse {
            let (refined_alpha, refined_uncertainty) = refined_elliptic_energy(
                scaled_position,
                scaled_velocity,
                (scaled_radius, radius_error),
                (squared_speed, squared_speed_error),
                scaled_mu,
                0.0,
            );
            if refined_alpha.is_finite()
                && refined_uncertainty < uncertainty
                && !unresolved_energy(refined_alpha, refined_uncertainty, elapsed)
            {
                return Ok((refined_alpha, refined_uncertainty, false));
            }
        }
        let (refined_alpha, refined_uncertainty) = refined_energy_bound(
            scaled_position,
            scaled_velocity,
            radius,
            speed_squared,
            scaled_mu,
        );
        if refined_alpha.is_finite() && refined_uncertainty < uncertainty {
            Ok((
                refined_alpha,
                refined_uncertainty,
                unresolved_energy(refined_alpha, refined_uncertainty, elapsed),
            ))
        } else {
            Ok((
                alpha,
                uncertainty,
                unresolved_energy(alpha, uncertainty, elapsed),
            ))
        }
    }

    fn precise_apoapsis(
        &self,
        alpha: f64,
        energy_uncertainty: f64,
        seconds: f64,
        half_turns: f64,
        certify_sign: bool,
    ) -> Result<Option<ApoapsisPhase>, Error> {
        let r = self.radius.0;
        let mu = self.mu;
        let n = alpha * mu;
        let time_sign = seconds.signum();
        let t = self.binary_elapsed(seconds)?;
        if !(t < f64::MAX.sqrt() && n.is_normal()) {
            return Err(Error::OutOfRange);
        }
        let (gap, mean) = self.phase_gap(n, t, half_turns);

        let sigma = compensated_dot(self.position, self.velocity) / (r * mu).sqrt();
        let root = alpha.sqrt();
        let b = time_sign * sigma * root;
        let rhs = b.mul_add(2.0, gap);
        // z = mπ − θ for the selected odd integer m, so sin θ = sin z
        // and cos θ = −cos z. The approximation sin z ≈ z and the omitted
        // b(1 − cos z) term have bounded errors in this tiny interval.
        if gap.abs() + 2.0 * b.abs() > 2.0_f64.powi(-24) {
            return Ok(None);
        }
        let z = rhs / (2.0 - alpha);
        let eccentric_term = 1.0 - alpha;
        let radial = eccentric_term.mul_add(z, -b);
        let gap_error = 32_768.0 * f64::EPSILON * f64::EPSILON * (1.0 + mean) / alpha
            + ROUNDING_GUARD * gap.abs();
        let b_error =
            (ROUNDING_GUARD + energy_uncertainty / alpha) * b.abs() + 16.0 * f64::from_bits(1);
        let nonlinear = z * z * (z.abs() + b.abs());
        // The small-angle equation's derivative stays above 1/2 here.
        // Map the phase error into the radial component using its actual
        // eccentric coefficient, including that coefficient's uncertainty.
        let z_error = 2.0
            * (gap_error
                + 2.0 * b_error
                + nonlinear
                + (energy_uncertainty + ROUNDING_GUARD) * z.abs());
        let radial_error = eccentric_term * z_error
            + b_error
            + nonlinear
            + energy_uncertainty * (z.abs() + z_error)
            + ROUNDING_GUARD * (eccentric_term * z.abs() + b.abs());
        if !radial.is_finite() || certify_sign && radial.abs() <= radial_error {
            return Err(Error::OutOfRange);
        }

        Ok(Some(ApoapsisPhase {
            g1: time_sign * (z / root),
            g2: (-0.5 * z).mul_add(z, 2.0) / alpha,
            radial_speed: sigma,
            radial_sign: certify_sign.then_some(time_sign * radial.signum()),
            radial_product: (!certify_sign && radial.abs() > radial_error).then(|| {
                (
                    time_sign * radial / root * (r * mu).sqrt(),
                    self.length_power,
                    self.speed_power,
                )
            }),
        }))
    }

    fn folded_phase(
        &self,
        alpha: f64,
        elapsed: f64,
        seconds: f64,
        turns: f64,
        check_cap: bool,
    ) -> Result<FoldedPhase, Error> {
        let (refined, refined_error, unresolved) = self.compensated_alpha(elapsed, true)?;
        if unresolved || refined <= refined_error {
            return Err(Error::OutOfRange);
        }
        let angular_rate = alpha * alpha.sqrt();
        if check_cap && turns != MAX_PERIODS {
            return Err(Error::OutOfRange);
        }
        let t = self.binary_elapsed(seconds)?;
        let n = refined * self.mu;
        if t >= f64::MAX.sqrt() || !n.is_normal() {
            return Err(Error::OutOfRange);
        }
        let (gap, mean) = self.phase_gap(n, t, 2.0 * turns);
        let phase_error = 32_768.0 * f64::EPSILON * f64::EPSILON * (1.0 + mean) / refined
            + ROUNDING_GUARD * gap.abs();
        // A positive compensated gap places this instant below the cap.
        if check_cap && gap <= phase_error {
            return Err(Error::OutOfRange);
        }
        let time = -seconds.signum() * gap / angular_rate;
        if !time.is_normal() {
            return Err(Error::OutOfRange);
        }
        Ok(FoldedPhase {
            time,
            radial_speed: compensated_dot(self.position, self.velocity)
                / (self.radius.0 * self.mu).sqrt(),
            energy_error: ((refined - alpha).abs() + refined_error) * (1.0 + ROUNDING_GUARD),
            phase_error,
            radial_speed_error: 0.0,
        })
    }

    fn short_dot<'a>(&self, saved: &'a mut Option<DotExpansion>) -> &'a DotExpansion {
        saved.get_or_insert_with(|| dot_expansion(self.position, self.velocity))
    }

    fn starts_outward(&self, time_sign: f64, saved: &mut Option<DotExpansion>) -> bool {
        let (dot, low) = self.short_dot(saved).pair();
        // The FMA expansion retains the product residuals, up to gradual
        // underflow. Bound the low part by its magnitude before signing.
        self.exact_scaling && dot * time_sign > low.abs() + 16.0 * f64::from_bits(1)
    }

    fn short_radius_change_can_round_to_zero(
        &self,
        sample: Sample,
        time: f64,
        saved: &mut Option<DotExpansion>,
    ) -> Result<bool, Error> {
        let (alpha, alpha_error, _) = self.compensated_alpha(time, true)?;
        let scale = (self.radius.0 * self.mu).sqrt();
        let radial = self.short_dot(saved).sum() / scale * time.signum();
        let linear = radial * sample.g1;
        let quadratic = (1.0 - alpha) * sample.g2;
        let increment = radial.mul_add(sample.g1, quadratic);
        let dot = absolute_dot_scale(self.position, self.velocity);
        let radial_error = ROUNDING_GUARD * radial.abs()
            + COMPENSATED_ENERGY_ROUNDOFF * dot / scale
            + 16.0 * f64::from_bits(1);
        // The short universal functions have bounded relative variation on
        // this outer arc. The allowance for the sampled anomaly also covers
        // the input clock, the unrefined coefficients and the root residual.
        let error = 4.0 * ROUNDING_GUARD * (linear.abs() + quadratic.abs())
            + radial_error * sample.g1.abs()
            + alpha_error * sample.g2;
        let minimum_change = (increment.abs() - error).max(0.0).copysign(increment);
        Ok(1.0 + minimum_change == 1.0)
    }

    fn tiny_apsis_product(
        &self,
        seconds: f64,
        time_upper: f64,
        radial_upper: f64,
        saved: &mut Option<DotExpansion>,
    ) -> Result<f64, Error> {
        let t = self.binary_elapsed(seconds)?.copysign(seconds);
        let r = self.radius.0;
        let h = self.short_dot(saved).pair();
        let (u, du) = pair_mul(self.radius, h);
        let (rw, drw) = pair_mul(self.radius, self.squared_speed);
        let (w, dw) = sum_with_error(rw, -self.mu);
        let (v, dv) = pair_mul((w, dw + drw), (t, 0.0));

        // U = R h0 and V = (R W - mu)t in binary-scaled units.
        // Keep their low parts through cancellation with the cubic.
        let tau_squared = (t / r).powi(2) * (self.mu / r);
        let cross = 3.0 * u * h.0 * t / (r * r);
        let correction = tau_squared * (-0.5 * u + (cross - v) / 6.0);
        let value = expansion_sum([u, du, v, dv, correction]);
        let scale = r * (self.mu * r).sqrt();
        let fourth_order = 107.0 * scale * radial_upper * time_upper.powi(4);
        // The dot expansion has already resolved cancellation of its three
        // products. Its nonoverlapping low parts cost second-order error in
        // the retained dot, and FMA underflow is covered by the absolute
        // allowance. The norm and omitted pair products also leave
        // second-order errors, and the cubic uses a relative allowance.
        let product_scale = r * (h.0.abs() + h.1.abs()) + (rw.abs() + self.mu) * t.abs();
        let correction_scale = tau_squared * (0.5 * u.abs() + (cross.abs() + v.abs()) / 6.0);
        let roundoff = 1024.0 * f64::EPSILON * f64::EPSILON * product_scale
            + ROUNDING_GUARD * correction_scale
            + 64.0 * f64::from_bits(1);
        if !value.is_finite() || value.abs() <= (fourth_order + roundoff) * (1.0 + ROUNDING_GUARD) {
            return Err(Error::OutOfRange);
        }
        let radial = value / r;
        if radial == 0.0 {
            return Err(Error::OutOfRange);
        }
        Ok(radial)
    }

    fn apsis_radial_product(
        &self,
        seconds: f64,
        half_turns: f64,
        protect_short_sign: bool,
        short_dot: Option<&DotExpansion>,
    ) -> Option<f64> {
        let t = self.binary_elapsed(seconds).ok()?;
        let mu = (self.mu, 0.0);
        let radius = self.radius;
        let rw = pair_mul(radius, self.squared_speed);
        let energy = pair_add((2.0 * mu.0, 0.0), (-rw.0, -rw.1));
        let alpha = pair_div(energy, mu);
        let outer = alpha.0 > 1.0;
        let c = if protect_short_sign && outer {
            // Carry the direct residual α − 1 through B/C. Forming it
            // from rounded α can erase the side of a nearly circular apex.
            let terms = elliptic_energy_terms(
                self.position,
                self.velocity,
                radius,
                self.squared_speed,
                self.mu,
                1.0,
            );
            let (parts, len) = expansion(terms);
            let &high = parts[..len].last()?;
            pair_div((high, parts[..len - 1].iter().sum()), mu)
        } else if outer {
            pair_add(alpha, (-1.0, 0.0))
        } else {
            pair_add((1.0, 0.0), (-alpha.0, -alpha.1))
        };
        let c_lower = c.0 - c.1.abs();
        if !(c_lower > 0.0
            && alpha.0 > 0.0
            && alpha.0 <= 2.0
            && (0.0..=2.0 * MAX_PERIODS + 1.0).contains(&half_turns)
            && half_turns % 2.0 == f64::from(!outer))
        {
            return None;
        }
        let h = short_dot.map_or_else(
            || dot_pair(self.position, self.velocity),
            DotExpansion::pair,
        );
        let scale = pair_sqrt(pair_mul(mu, radius));
        let b = pair_div(pair_mul(h, pair_sqrt(alpha)), scale);
        let b = (b.0 * seconds.signum(), b.1 * seconds.signum());
        let reciprocal = b.0.abs() > c.0;
        let argument = if reciprocal {
            pair_div(c, b)
        } else {
            pair_div(b, c)
        };
        // atan(B/C) is the anomaly gap from the start to its nearest apsis,
        // with opposite signs for inner and outer starts. Use the reciprocal
        // for large arguments, where the complementary angle is small.
        let argument_upper = (argument.0.abs() + argument.1.abs()) * (1.0 + ROUNDING_GUARD);
        if !(argument_upper <= 2.0 && (half_turns != 0.0 || argument.0 > 0.0)) {
            return None;
        }
        const PI: (f64, f64) = (std::f64::consts::PI, 1.224_646_799_147_353_2e-16);
        let angle_sign = if outer { -1.0 } else { 1.0 };
        let mean = pair_div(
            pair_mul(
                pair_mul((t, 0.0), energy),
                pair_sqrt(pair_div(energy, radius)),
            ),
            pair_mul(radius, mu),
        );
        let center = pair_mul(PI, (half_turns, 0.0));
        let angle_upper = if reciprocal {
            0.5 * PI.0
        } else {
            argument_upper
        };
        let abs_dot = if protect_short_sign {
            h.0.abs() + h.1.abs()
        } else {
            absolute_dot_scale(self.position, self.velocity)
        };
        let angular_divisor = if reciprocal {
            b.0.abs() - b.1.abs()
        } else {
            c_lower
        };
        // A short signed arc uses the third-order residual bound on C.
        // Propagate it through B/C separately from the other paired terms.
        // For the reciprocal C/B the same C error enters only its numerator.
        let epsilon = f64::EPSILON;
        let second_order = 32_768.0 * epsilon * epsilon;
        let angular_error = if protect_short_sign {
            let c_error = REFINED_ENERGY_ABSOLUTE_ERROR + second_order * c.0.abs();
            let b_error = second_order * (b.0.abs() + abs_dot / scale.0);
            if reciprocal {
                (c_error + argument_upper * b_error) / angular_divisor
            } else {
                (b_error + argument_upper * c_error) / angular_divisor
            }
        } else {
            second_order * (argument_upper + abs_dot / scale.0) / angular_divisor
        };
        let roundoff = second_order
            * (mean.0.abs() / alpha.0 + center.0.abs() + angle_upper + b.0.abs())
            + angular_error
            + 256.0 * f64::from_bits(1);
        // Integrate 1−x² ≤ 1/(1+x²) ≤ 1 to enclose atan before
        // evaluating the series. Near-circular steps seldom enter its
        // narrow centered interval, even if the rough radial dot is small.
        let argument_lower = (argument.0.abs() - argument.1.abs()).max(0.0);
        let atan_lower = (argument_lower - argument_upper.powi(3) / 3.0).max(0.0);
        let (offset, direction) = if reciprocal {
            (
                angle_sign * b.0.signum() * (0.5 * PI.0),
                -angle_sign * argument.0.signum(),
            )
        } else {
            (0.0, angle_sign * argument.0.signum())
        };
        let clock_offset = mean.0 - center.0 - b.0 + offset;
        let (first, last) = (
            direction.mul_add(atan_lower, clock_offset),
            direction.mul_add(argument_upper, clock_offset),
        );
        let interval_margin = 2.0_f64.powi(-24)
            + roundoff
            + mean.1.abs()
            + center.1.abs()
            + b.1.abs()
            + ROUNDING_GUARD * (mean.0.abs() + center.0.abs() + b.0.abs() + angle_upper);
        if first.min(last) > interval_margin || first.max(last) < -interval_margin {
            return None;
        }
        let (angle, tail) = if !reciprocal && argument.0 == 0.0 && argument.1 == 0.0 {
            ((0.0, 0.0), 0.0)
        } else {
            // Halve the argument twice before the 20-term alternating series.
            // atan(x) = 2 atan(x / (1 + sqrt(1 + x²))) with the same sign as x.
            let mut reduced_argument = argument;
            for _ in 0..2 {
                let square = pair_mul(reduced_argument, reduced_argument);
                let divisor = pair_add((1.0, 0.0), pair_sqrt(pair_add((1.0, 0.0), square)));
                reduced_argument = pair_div(reduced_argument, divisor);
            }
            let square = pair_mul(reduced_argument, reduced_argument);
            let mut polynomial = (0.0, 0.0);
            for k in (0..20).rev() {
                let coefficient = pair_div((1.0, 0.0), (f64::from(2 * k + 1), 0.0));
                polynomial = pair_add(coefficient, pair_mul(polynomial, (-square.0, -square.1)));
            }
            let (high, low) = pair_mul(reduced_argument, polynomial);
            let angle = if reciprocal {
                let half_sign = 0.5 * b.0.signum();
                pair_add(pair_mul(PI, (half_sign, 0.0)), (-4.0 * high, -4.0 * low))
            } else {
                (4.0 * high, 4.0 * low)
            };
            let reduced_upper =
                (reduced_argument.0.abs() + reduced_argument.1.abs()) * (1.0 + ROUNDING_GUARD);
            let tail = 4.0 * reduced_upper.powi(41) / 41.0;
            (angle, tail)
        };
        let gap = expansion_sum([
            mean.0,
            mean.1,
            -center.0,
            -center.1,
            -b.0,
            -b.1,
            angle_sign * angle.0,
            angle_sign * angle.1,
        ]);
        if !(gap.abs() > (roundoff + tail) * (1.0 + ROUNDING_GUARD)
            && gap.abs() <= 2.0_f64.powi(-24))
        {
            return None;
        }
        // ΔM = u + e sin(u) at E = π + u. For the certified small offset,
        // |u| <= |ΔM| and the omitted term in -e sin(u) is at most
        // e |ΔM|³ / (6(1 + e)). Its sign is always opposite ΔM.
        let eccentricity = c.0.hypot(b.0);
        let radial = -seconds.signum()
            * (scale.0 / alpha.0.sqrt())
            * (eccentricity / (1.0 + eccentricity))
            * gap;
        radial.is_normal().then_some(radial)
    }

    fn binary_elapsed(&self, seconds: f64) -> Result<f64, Error> {
        let seconds = seconds.abs();
        let seconds_power = binary_scale(seconds);
        let exponent = scale_exponent(seconds_power) + scale_exponent(self.speed_power)
            - scale_exponent(self.length_power);
        if !self.exact_scaling || !(-1022..=1023).contains(&exponent) {
            return Err(Error::OutOfRange);
        }
        let t = (seconds / seconds_power) * f64::from_bits(((exponent + 1023) as u64) << 52);
        if t.is_normal() {
            Ok(t)
        } else {
            Err(Error::OutOfRange)
        }
    }

    // Reconcile the original physical phase with the remainder actually
    // used by the solve when the cheap endpoint bound is inconclusive.
    fn reduced_phase_error(
        &self,
        alpha: f64,
        elapsed: f64,
        reduced: f64,
        seconds: f64,
        reduced_mean: f64,
    ) -> Result<(f64, f64), Error> {
        let (refined, refined_error, unresolved) = self.compensated_alpha(elapsed, false)?;
        if unresolved || refined <= refined_error {
            return Err(Error::OutOfRange);
        }
        let energy_error = ((refined - alpha).abs() + refined_error) * (1.0 + ROUNDING_GUARD);
        let turns = removed_elliptic_turns(alpha * alpha.sqrt(), elapsed, reduced);
        let t = self.binary_elapsed(seconds)?;
        let numerator = refined * self.mu;
        if !numerator.is_normal() || (turns != 0.0 && t >= f64::MAX.sqrt()) {
            return Err(Error::OutOfRange);
        }
        let (gap, mean) = self.phase_gap(numerator, t, 2.0 * turns);
        let signed_remainder = reduced_mean * (reduced.signum() * elapsed.signum());
        // The compensated gap is the negative of the true signed
        // remainder. Account for the discrepancy before adding the
        // error in the gap and the rounded reduced phase themselves.
        let error = (signed_remainder + gap).abs()
            + 32_768.0 * f64::EPSILON * f64::EPSILON * (1.0 + mean) / refined
            + ROUNDING_GUARD * (1.0 + signed_remainder.abs() + gap.abs());
        if !error.is_finite() {
            return Err(Error::OutOfRange);
        }
        Ok((energy_error, error))
    }

    fn phase_gap(&self, n: f64, t: f64, half_turns: f64) -> (f64, f64) {
        use std::f64::consts::PI;

        let (r, dr) = self.radius;
        let (w, dw) = self.squared_speed;
        let mu = self.mu;
        let mean = t * n * (n / r).sqrt() / (r * mu);
        if half_turns == 0.0 {
            return (-mean, mean);
        }
        let rw = r * w;
        let dn = expansion_sum([2.0 * mu, -rw, -r.mul_add(w, -rw), -n, -r * dw, -w * dr]);
        let scaled_radius_cubed = pair_mul(pair_mul(self.radius, self.radius), self.radius);
        let denominator = pair_mul(scaled_radius_cubed, pair_mul((mu, 0.0), (mu, 0.0)));
        let energy_cubed = pair_mul(pair_mul((n, dn), (n, dn)), (n, dn));

        // mπ − M = (m²π² R³ μ² − t² N³) / (R³ μ² (mπ + M)).
        // The maximum turn count keeps integer m² exact in binary64.
        // Subtract the expanded products before rounding.
        const PI_SQUARED: (f64, f64) = (9.869_604_401_089_358, 6.265_295_508_739_711e-16);
        let m_pi_squared = pair_mul(PI_SQUARED, (half_turns * half_turns, 0.0));
        let (x, dx) = pair_mul(m_pi_squared, denominator);
        let (y, dy) = pair_mul(pair_mul((t, 0.0), (t, 0.0)), energy_cubed);
        let gap = expansion_sum([x, dx, -y, -dy]) / (denominator.0 * (half_turns * PI + mean));
        (gap, mean)
    }
}

fn pair_mul((a, da): (f64, f64), (b, db): (f64, f64)) -> (f64, f64) {
    let high = a * b;
    (high, da.mul_add(b, a.mul_add(db, a.mul_add(b, -high))))
}

fn pair_add((a, da): (f64, f64), (b, db): (f64, f64)) -> (f64, f64) {
    let (high, low) = sum_with_error(a, b);
    sum_with_error(high, low + (da + db))
}

fn pair_div((a, da): (f64, f64), (b, db): (f64, f64)) -> (f64, f64) {
    let high = a / b;
    let low = (-high).mul_add(db, (-high).mul_add(b, a) + da) / b;
    sum_with_error(high, low)
}

fn pair_sqrt((a, da): (f64, f64)) -> (f64, f64) {
    let high = a.sqrt();
    let low = (high.mul_add(-high, a) + da) / (2.0 * high);
    sum_with_error(high, low)
}

struct DotExpansion {
    parts: [f64; 6],
    len: usize,
}

impl DotExpansion {
    fn pair(&self) -> (f64, f64) {
        let parts = &self.parts[..self.len];
        match parts.split_last() {
            Some((&high, low)) => (high, low.iter().sum()),
            None => (0.0, 0.0),
        }
    }

    fn sum(&self) -> f64 {
        self.parts[..self.len].iter().sum()
    }
}

fn dot_expansion(a: Vector3, b: Vector3) -> DotExpansion {
    let x = a.x * b.x;
    let y = a.y * b.y;
    let z = a.z * b.z;
    let (parts, len) = expansion([
        x,
        a.x.mul_add(b.x, -x),
        y,
        a.y.mul_add(b.y, -y),
        z,
        a.z.mul_add(b.z, -z),
    ]);
    DotExpansion { parts, len }
}

fn dot_pair(a: Vector3, b: Vector3) -> (f64, f64) {
    dot_expansion(a, b).pair()
}

fn compensated_dot(a: Vector3, b: Vector3) -> f64 {
    dot_expansion(a, b).sum()
}

// Correct the cancellation along the represented radius, leaving the
// angular momentum unchanged before rounding. If rounding hides the known
// sign, recover the remaining component from the radial dot directly.
fn apsis_velocity(
    position: Vector3,
    velocity: Vector3,
    radial: f64,
    length_power: f64,
    speed_power: f64,
) -> Vector3 {
    let p = divide(position, length_power);
    let v = divide(velocity, speed_power);
    let (dot, dot_error) = dot_pair(p, v);
    let radial_delta = expansion_sum([radial, -dot, -dot_error]) / p.dot(p);
    let speed = v.norm();
    let correction_bound = (ROUNDING_GUARD * speed.max(1.0)).min(1e-8 * speed);
    let position_norm = p.norm();
    let change = radial_delta.abs() * position_norm;
    if !change.is_finite() || !correction_bound.is_finite() || change > correction_bound {
        return velocity;
    }
    let mut refined = Vector3::new(
        p.x.mul_add(radial_delta, v.x),
        p.y.mul_add(radial_delta, v.y),
        p.z.mul_add(radial_delta, v.z),
    );
    let radial_sign = radial.signum();
    let needs_replacement = compensated_dot(p, refined) * radial_sign <= 0.0;
    if needs_replacement {
        // The largest component of p conditions the division. Apply at most
        // one step of directed rounding to the dependent velocity component.
        let position_components = [p.x, p.y, p.z];
        let axis = if p.x.abs() >= p.y.abs().max(p.z.abs()) {
            0
        } else if p.y.abs() >= p.z.abs() {
            1
        } else {
            2
        };
        let mut components = [refined.x, refined.y, refined.z];
        components[axis] = 0.0;
        let (other, other_error) =
            dot_pair(p, Vector3::new(components[0], components[1], components[2]));
        let numerator = pair_add((radial, 0.0), (-other, -other_error));
        let replacement = pair_div(numerator, (position_components[axis], 0.0)).0;
        let (product, product_error) =
            pair_mul((replacement, 0.0), (position_components[axis], 0.0));
        let rounded_dot = expansion_sum([product, product_error, other, other_error]);
        components[axis] = if rounded_dot * radial_sign > 0.0 {
            replacement
        } else if position_components[axis] * radial_sign > 0.0 {
            replacement.next_up()
        } else {
            replacement.next_down()
        };
        refined = Vector3::new(components[0], components[1], components[2]);
    }
    // The change in angular momentum is at most component rounding of the
    // corrected vector. This guard also catches a poorly scaled correction.
    let momentum_change = (p.cross(refined) - p.cross(v)).norm();
    if (refined - v).norm() > correction_bound
        || momentum_change > 8.0 * f64::EPSILON * position_norm * speed
        || (needs_replacement
            && (dot + dot_error) * radial_sign > 0.0
            && compensated_dot(p, refined) * radial_sign <= 0.0)
    {
        return velocity;
    }
    let rescaled = refined * speed_power;
    if rescaled.is_finite() {
        rescaled
    } else {
        velocity
    }
}

fn absolute_dot_scale(a: Vector3, b: Vector3) -> f64 {
    (a.x * b.x).abs() + (a.y * b.y).abs() + (a.z * b.z).abs()
}

fn unresolved_energy(alpha: f64, uncertainty: f64, elapsed: f64) -> bool {
    PHASE_RESOLUTION_LIMIT * alpha.abs() < uncertainty
        && elapsed.abs().cbrt() > PHASE_RESOLUTION_LIMIT.sqrt() / uncertainty.sqrt()
}

fn squared_norm_remainder(value: Vector3, target: f64, target_error: f64) -> f64 {
    let x = value.x * value.x;
    let y = value.y * value.y;
    let z = value.z * value.z;
    expansion_sum([
        x,
        value.x.mul_add(value.x, -x),
        y,
        value.y.mul_add(value.y, -y),
        z,
        value.z.mul_add(value.z, -z),
        -target,
        -target_error,
    ])
}

// In the near-escape range, binary scaling keeps R and W near [1, 2]
// and [1, 8] with RW/mu < 3. The first corrections are bounded by 6
// epsilon times R or W and the remainders by 64 epsilon² times R or W.
// Dividing the squared remainder by 2R omits a factor differing from
// one by at most 7 epsilon. The other omitted products each contain
// at least one first correction and one remainder. The absolute bound
// covers these and the rounded small products, plus subnormal residuals.
const REFINED_ENERGY_ABSOLUTE_ERROR: f64 =
    16_384.0 * f64::EPSILON * f64::EPSILON * f64::EPSILON + 256.0 * f64::from_bits(1);

fn refined_elliptic_energy(
    position: Vector3,
    velocity: Vector3,
    radius: (f64, f64),
    squared_speed: (f64, f64),
    mu: f64,
    offset: f64,
) -> (f64, f64) {
    let distance = expansion_sum(elliptic_energy_terms(
        position,
        velocity,
        radius,
        squared_speed,
        mu,
        offset,
    )) / mu;
    let uncertainty = 4.0 * f64::EPSILON * distance.abs() + REFINED_ENERGY_ABSOLUTE_ERROR;
    (distance, uncertainty)
}

fn elliptic_energy_terms(
    position: Vector3,
    velocity: Vector3,
    (radius, radius_error): (f64, f64),
    (speed_squared, speed_error): (f64, f64),
    mu: f64,
    offset: f64,
) -> [f64; 11] {
    fn product(a: f64, b: f64) -> (f64, f64) {
        let high = a * b;
        (high, a.mul_add(b, -high))
    }

    let (x, dx) = product(position.x, position.x);
    let (y, dy) = product(position.y, position.y);
    let (z, dz) = product(position.z, position.z);
    let (rr, rr_low) = product(radius, radius);
    let (rt, rt_low) = product(2.0 * radius, radius_error);
    let (tt, tt_low) = product(radius_error, radius_error);
    let radius_remainder = expansion_sum([
        x, dx, y, dy, z, dz, -rr, -rr_low, -rt, -rt_low, -tt, -tt_low,
    ]) / (2.0 * radius);
    let speed_remainder = squared_norm_remainder(velocity, speed_squared, speed_error);
    let (rw, rw_low) = product(radius, speed_squared);
    let (rv, rv_low) = product(radius, speed_error);
    let (tw, tw_low) = product(radius_error, speed_squared);
    // Include the exact low product of (2 − offset)μ in the sum.
    let (target, target_low) = product(2.0 - offset, mu);
    [
        target,
        target_low,
        -rw,
        -rw_low,
        -rv,
        -rv_low,
        -tw,
        -tw_low,
        -radius_error * speed_error,
        -radius * speed_remainder,
        -speed_squared * radius_remainder,
    ]
}

fn refined_energy_bound(
    position: Vector3,
    velocity: Vector3,
    radius: f64,
    speed_squared: f64,
    mu: f64,
) -> (f64, f64) {
    let radius_squared = radius * radius;
    let radius_remainder = squared_norm_remainder(
        position,
        radius_squared,
        radius.mul_add(radius, -radius_squared),
    );
    let speed_remainder = squared_norm_remainder(velocity, speed_squared, 0.0);
    let radius_correction = radius_remainder / (2.0 * radius);
    let difference = (-radius).mul_add(speed_squared, 2.0 * mu);
    let correction = speed_remainder.mul_add(radius, speed_squared * radius_correction);
    let alpha = (difference - correction) / mu;

    // Leading expansion parts lose only the nonoverlapping lower parts.
    // Include absolute allowances for FMA residuals rounded below binary64.
    let quantum = f64::from_bits(1);
    let radius_residual_error = ROUNDING_GUARD * radius_remainder.abs() + 8.0 * quantum;
    let speed_residual_error = ROUNDING_GUARD * speed_remainder.abs() + 8.0 * quantum;
    // If the exact radius is R + d, the squared remainder is 2Rd + d².
    // Its magnitude divided by R bounds |d| since the exact radius is positive.
    let radius_change_bound = (radius_remainder.abs() + radius_residual_error) / radius;
    let radius_error =
        (radius_residual_error + radius_change_bound * radius_change_bound) / (2.0 * radius);
    let cross_error = radius_change_bound * (speed_remainder.abs() + speed_residual_error);
    let roundoff = ROUNDING_GUARD
        * (difference.abs()
            + radius * speed_remainder.abs()
            + speed_squared * radius_correction.abs());
    let uncertainty = (roundoff
        + radius * speed_residual_error
        + speed_squared * radius_error
        + cross_error
        + 32.0 * quantum)
        / mu
        + ROUNDING_GUARD * alpha.abs()
        + 8.0 * quantum;
    (alpha, uncertainty * (1.0 + ROUNDING_GUARD))
}

// A power-of-two scale preserves the significands of the components used
// in a small determinant. Normalizing the vectors first can change its sign.
fn scaled_orbital_normal(position: Vector3, velocity: Vector3, length: f64, speed: f64) -> Vector3 {
    fn determinant(a: f64, b: f64, c: f64, d: f64) -> f64 {
        let product = c * d;
        a.mul_add(b, -product) - c.mul_add(d, -product)
    }
    let position_scale = binary_scale(length);
    let velocity_scale = binary_scale(speed);
    let p = divide(position, position_scale);
    let v = divide(velocity, velocity_scale);
    Vector3::new(
        determinant(p.y, v.z, p.z, v.y),
        determinant(p.z, v.x, p.x, v.z),
        determinant(p.x, v.y, p.y, v.x),
    ) * ((position_scale / length) * (velocity_scale / speed))
}

struct Incoming {
    normal: Vector3,
    transverse: Vector3,
    transverse_squared: f64,
    radius_coefficient: f64,
    drift: f64,
}

impl Incoming {
    fn new(normal: Vector3, unit_position: Vector3, k_squared: f64, k: f64, sigma: f64) -> Self {
        let transverse = normal.cross(unit_position);
        let h_squared = transverse.dot(transverse);
        // Rationalize P + kσ and k + σ using h² + σ² = 2 + k².
        // Dividing the first quotient by k² also keeps large denominators finite.
        let inverse_k_squared = k_squared.recip();
        let radius_coefficient =
            (inverse_k_squared + h_squared) / (inverse_k_squared + 1.0 - sigma / k);
        let drift = (h_squared - 2.0) / (k - sigma);
        Self {
            normal,
            transverse,
            transverse_squared: h_squared,
            radius_coefficient,
            drift,
        }
    }

    fn reconstruct(
        &self,
        unit_position: Vector3,
        equation: &Equation,
        sample: Sample,
        decay: f64,
    ) -> Result<(Vector3, Vector3), Error> {
        let k = equation.anomaly_scale;
        let finite_term = (1.0 - decay) / k;
        let radius_base = self.drift.mul_add(finite_term, decay);
        let radial_coefficient = self.radius_coefficient - self.transverse_squared;
        let position = unit_position * radial_coefficient.mul_add(sample.g2, radius_base)
            + self.transverse * self.drift.mul_add(sample.g2, finite_term);
        let velocity = unit_position
            * (radial_coefficient.mul_add(sample.g1, equation.radial_speed * decay)
                / sample.radius)
            + self.transverse
                * ((self.radius_coefficient - 1.0).mul_add(sample.g2, radius_base) / sample.radius);

        let potential = 2.0 / position.norm();
        let squared_speed = velocity.dot(velocity);
        let expected = -equation.alpha;
        if !(squared_speed.is_finite() && potential.is_finite())
            || (squared_speed - potential - expected).abs()
                > 1e-10 * squared_speed.max(potential).max(expected)
        {
            return Err(Error::OutOfRange);
        }
        Ok((position, velocity))
    }
}

struct Equation<'a> {
    alpha: f64,
    anomaly_scale: f64,
    radial_speed: f64,
    incoming: Option<&'a Incoming>,
}

#[derive(Clone, Copy)]
struct Sample {
    g1: f64,
    g2: f64,
    residual: f64,
    radius: f64,
    radius_roundoff: f64,
    // exp(-kx) on grouped samples. A negative value marks an ordinary sample.
    incoming_decay: f64,
}

impl Sample {
    fn correction(&self) -> f64 {
        if self.radius > 0.0 {
            self.residual / self.radius
        } else {
            f64::INFINITY
        }
    }

    fn residual_within_tolerance(&self, time: f64) -> bool {
        self.residual.abs() <= ROOT_TOLERANCE * time
    }

    fn certifies_root(&self, time: f64, anomaly: f64) -> bool {
        self.residual_within_tolerance(time) && self.correction().abs() <= ROOT_TOLERANCE * anomaly
    }
}

impl Equation<'_> {
    fn resolved_apoapsis(
        &self,
        sample: Sample,
        uncertainty: f64,
        (reduced_mean, phase_error): (f64, f64),
        position: Vector3,
        velocity: Vector3,
        (certify_sign, check_velocity): (bool, bool),
    ) -> Result<f64, Error> {
        let alpha = self.alpha;
        let root = self.anomaly_scale;
        let d = alpha * sample.radius;
        let relative = uncertainty / alpha;
        if relative > 1.0 / 16.0 {
            return Err(Error::OutOfRange);
        }
        let b_error = root * (ROUNDING_GUARD + self.radial_speed.abs() * relative);
        let residual =
            phase_error + uncertainty + 2.0 * b_error + ROUNDING_GUARD * (1.0 + reduced_mean);
        // D is the derivative of the angular Kepler equation. On this
        // branch |D'| <= 2. Bound D on the full displacement 2Q/d for
        // residual bound Q, including coefficient and evaluation errors.
        // If D stays above d/2, that displacement brackets the true root.
        let angle_error = 2.0 * residual / d;
        let d_error = uncertainty + b_error + 4.0 * ROUNDING_GUARD;
        let d_lower = d - d_error - 2.0 * angle_error;
        if d_lower < 0.5 * d {
            return Err(Error::OutOfRange);
        }
        let sine = root * sample.g1;
        let cosine = (-alpha).mul_add(sample.g2, 1.0);
        let c = 1.0 - alpha;
        let b = root * self.radial_speed;
        let radial = c.mul_add(sine, b * cosine);
        let radial_rate = c.abs() + uncertainty + b.abs() + b_error;
        // The accepted derivative floor tightens the displacement
        // inside the certified interval by the mean-value theorem.
        let radial_displacement = ((1.0 + ROUNDING_GUARD) * residual) / d_lower;
        let radial_error = radial_rate * radial_displacement
            + uncertainty * sine.abs()
            + b_error * cosine.abs()
            + ROUNDING_GUARD * (c.abs() * sine.abs() + b.abs() * cosine.abs());
        let transverse = root * position.cross(velocity).norm();
        let speed = radial.hypot(transverse) / d;
        let reconstruction_error = ROUNDING_GUARD * (sine.abs() + root);
        let speed_lower = speed - reconstruction_error / d;

        // Over the certified interval, the mean-value theorem bounds the
        // root displacement by Q/d_lower. The velocity derivative in units
        // sqrt(alpha) has norm 1/D, which contributes a second factor.
        let vector_error = ((1.0 + ROUNDING_GUARD) * residual) / (d_lower * d_lower)
            + (reconstruction_error + 2.0 * root * relative) / d
            + speed * (relative + ROUNDING_GUARD + d_error / d_lower);
        if (certify_sign && radial.abs() <= radial_error)
            || (check_velocity && vector_error > (1e-8 / (1.0 + 1e-8)) * speed_lower)
        {
            return Err(Error::OutOfRange);
        }
        Ok(radial)
    }

    fn radial_cancels(
        &self,
        sample: Sample,
        energy_error: f64,
        dot_scale: f64,
        elapsed: f64,
    ) -> bool {
        let drift = (1.0 - self.alpha) * sample.g1;
        let cosine = (-self.alpha).mul_add(sample.g2, 1.0);
        let radial = self.radial_speed.mul_add(cosine, drift);
        let phase_error =
            mean_anomaly(self.alpha, elapsed) * (ROUNDING_GUARD + 2.0 * energy_error / self.alpha);
        let error = ROUNDING_GUARD * (drift.abs() + self.radial_speed.abs() + dot_scale)
            + energy_error * sample.g1.abs()
            + phase_error / self.anomaly_scale
            + 16.0 * f64::from_bits(1);
        radial.abs() <= error
    }

    // An unreduced short arc uses a phase error that scales with its duration.
    // Resolved outward motion can turn while the change in radius is still
    // below rounding. A short arc with cancellation also needs a velocity bound.
    fn short_arc(
        &self,
        time: f64,
        energy_error: f64,
        dot_scale: f64,
        check_outward_velocity: bool,
        radius_change_unresolved: bool,
        refine_outward: impl FnOnce() -> bool,
    ) -> Option<(FoldedPhase, Option<ShortArcSign>)> {
        let relative_time = time.abs() * (1.0 + ROUNDING_GUARD);
        if relative_time > 0.25 {
            return None;
        }
        let alpha = self.alpha;
        let sigma = self.radial_speed;
        let sigma_error = ROUNDING_GUARD * dot_scale + 16.0 * f64::from_bits(1);
        let c = 1.0 - alpha;
        let linear = c.mul_add(time.abs(), sigma);
        // Twice integrate h'' = -h/rho³ with rho > 1/2. If H is the
        // maximum of |h|, then H <= |sigma| + |c| |tau| + 4 tau² H.
        let four_time_squared = 4.0 * relative_time * relative_time;
        let radial_upper = (sigma.abs() + sigma_error + (c.abs() + energy_error) * relative_time)
            * (1.0 + ROUNDING_GUARD)
            / (1.0 - four_time_squared);
        let direct_error = sigma_error
            + energy_error * relative_time
            + ROUNDING_GUARD * (sigma.abs() + (c * time).abs());
        let linear_error =
            (direct_error + four_time_squared * radial_upper) * (1.0 + ROUNDING_GUARD);
        let check_direction = radius_change_unresolved
            && (sigma > sigma_error || sigma >= -sigma_error && refine_outward());
        if !(check_direction || check_outward_velocity || linear.abs() <= linear_error) {
            return None;
        }
        let phase = FoldedPhase {
            time,
            radial_speed: sigma,
            energy_error,
            phase_error: mean_anomaly(alpha, time) * (ROUNDING_GUARD + 2.0 * energy_error / alpha),
            radial_speed_error: sigma_error,
        };
        let direction = check_direction.then_some(ShortArcSign {
            linear,
            // On this interval rho^-3 < 5. Integrating |h''| <= 5 H
            // twice bounds the deviation by (5/2) T² H.
            uncertainty: (direct_error + (5.0 / 8.0) * four_time_squared * radial_upper)
                * (1.0 + ROUNDING_GUARD),
            time_upper: relative_time,
            radial_upper,
        });
        Some((phase, direction))
    }

    fn resolved_folded_phase(
        &self,
        sample: Sample,
        phase: &FoldedPhase,
        position: Vector3,
        velocity: Vector3,
        certify_sign: bool,
    ) -> Result<f64, Error> {
        let alpha = self.alpha;
        let root = self.anomaly_scale;
        let d = alpha * sample.radius;
        let relative = phase.energy_error / alpha;
        let sine = root * sample.g1;
        let cosine_offset = alpha * sample.g2;
        let b = root * self.radial_speed;
        let b_error = (ROUNDING_GUARD + relative) * b.abs()
            + root * phase.radial_speed_error
            + 16.0 * f64::from_bits(1);
        // Bound the local fold using its actual sine, cosine offset
        // and mean anomaly. A small corrected arc uses the local series.
        let residual = phase.phase_error
            + phase.energy_error * sine.abs()
            + b_error * cosine_offset
            + ROUNDING_GUARD
                * (mean_anomaly(alpha, phase.time) + sine.abs() + b.abs() * cosine_offset);
        let angle_error = 2.0 * residual / d;
        let d_error = phase.energy_error + b_error * sine.abs() + ROUNDING_GUARD * d;
        let d_lower = d - d_error - 2.0 * angle_error;
        if d_lower < 0.5 * d {
            return Err(Error::OutOfRange);
        }
        let cosine = 1.0 - cosine_offset;
        let eccentric_term = 1.0 - alpha;
        let radial = eccentric_term.mul_add(sine, b * cosine);
        let radial_rate = eccentric_term.abs() + phase.energy_error + b.abs() + b_error;
        let radial_error = radial_rate * angle_error
            + phase.energy_error * sine.abs()
            + b_error
            + ROUNDING_GUARD * (eccentric_term.abs() * sine.abs() + b.abs());
        let transverse = root * position.cross(velocity).norm();
        let speed = radial.hypot(transverse) / d;
        let v = velocity.norm();
        let reconstruction_error =
            ROUNDING_GUARD * (sine.abs() * (1.0 + self.radial_speed.abs() * v) + root * v);
        let speed_lower = speed - reconstruction_error / d;
        let vector_error = ((1.0 + ROUNDING_GUARD) * residual) / (d_lower * d_lower)
            + (reconstruction_error + (2.0 * root * relative + b_error / root * sine.abs()) * v)
                / d
            + speed * (relative + ROUNDING_GUARD + d_error / d_lower);
        if (certify_sign && radial.abs() <= radial_error)
            || vector_error > (1e-8 / (1.0 + 1e-8)) * speed_lower
        {
            return Err(Error::OutOfRange);
        }
        Ok(radial)
    }

    fn evaluate<const GROUPED: bool>(&self, x: f64, time: f64) -> Option<Sample> {
        let angle = self.anomaly_scale * x;
        if GROUPED
            && angle > 2.0
            && let Some(incoming) = self.incoming
        {
            return self.evaluate_incoming(incoming, x, time, angle.exp_m1());
        }
        let (g1, g2, g3) = if angle <= 2.0 {
            let z = (angle * angle).copysign(self.alpha);
            let (c, s) = stumpff_series(z);
            let squared = x * x;
            (x * (1.0 - z * s), squared * c, squared * (x * s))
        } else if self.alpha > 0.0 {
            let g1 = angle.sin() / self.anomaly_scale;
            let half_sine = (0.5 * angle).sin() / self.anomaly_scale;
            (g1, 2.0 * half_sine * half_sine, (x - g1) / self.alpha)
        } else {
            let half_angle = 0.5 * angle;
            let half_sinh = half_angle.sinh() / self.anomaly_scale;
            let g1 = half_sinh * (2.0 * half_angle.cosh());
            (g1, 2.0 * half_sinh * half_sinh, (g1 - x) / -self.alpha)
        };
        self.evaluate_ordinary(x, time, g1, g2, g3)
    }

    fn evaluate_ordinary(&self, x: f64, time: f64, g1: f64, g2: f64, g3: f64) -> Option<Sample> {
        let residual = if self.alpha > 0.0 {
            let offset = (1.0 - self.alpha).mul_add(g3, x - time);
            self.radial_speed.mul_add(g2, offset)
        } else {
            // G1 = x - αG3. Using G1 avoids loss when G3 is subnormal
            // but its product with α is appreciable.
            self.radial_speed.mul_add(g2, g1 - time) + g3
        };
        let linear = self.radial_speed * g1;
        let quadratic = (1.0 - self.alpha) * g2;
        let radius = 1.0 + linear + quadratic;
        if !(residual.is_finite() && radius.is_finite()) {
            return None;
        }
        Some(Sample {
            g1,
            g2,
            residual,
            radius,
            radius_roundoff: ROUNDING_GUARD
                + ROUNDING_GUARD * linear.abs()
                + ROUNDING_GUARD * quadratic.abs(),
            incoming_decay: -1.0,
        })
    }

    fn hyperbolic_terms(&self, z: f64) -> (f64, f64, f64, f64) {
        let k = self.anomaly_scale;
        let decay = 1.0 / (1.0 + z);
        let finite_term = (z * decay) / k;
        let half_scaled_z = (0.5 * z) / k;
        let g1 = half_scaled_z + 0.5 * finite_term;
        let g2 = half_scaled_z * finite_term;
        (decay, finite_term, g1, g2)
    }

    fn evaluate_incoming(&self, incoming: &Incoming, x: f64, time: f64, z: f64) -> Option<Sample> {
        let k = self.anomaly_scale;
        let (decay, finite_term, g1, g2) = if z.is_finite() {
            self.hyperbolic_terms(z)
        } else {
            // G1 and G2 can still fit even after expm1 itself overflows.
            let angle = k * x;
            let half = 0.5 * angle;
            let half_sinh = half.sinh() / k;
            (
                (-angle).exp(),
                -(-angle).exp_m1() / k,
                half_sinh * (2.0 * half.cosh()),
                2.0 * half_sinh * half_sinh,
            )
        };
        let k_squared = -self.alpha;
        let time_offset = (1.0 + k_squared.recip()).mul_add(finite_term, -x / k_squared - time);
        let residual = (incoming.radius_coefficient / k).mul_add(g2, time_offset);
        let drift_term = incoming.drift * finite_term;
        let radius = incoming.radius_coefficient.mul_add(g2, decay + drift_term);
        if !(residual.is_finite() && radius.is_finite()) {
            return None;
        }
        Some(Sample {
            g1,
            g2,
            residual,
            radius,
            radius_roundoff: ROUNDING_GUARD * decay
                + ROUNDING_GUARD * drift_term.abs()
                + (ROUNDING_GUARD * incoming.radius_coefficient) * g2,
            incoming_decay: decay,
        })
    }

    fn solve<const GROUPED: bool>(&self, time: f64) -> Result<Sample, Error> {
        // The sign of time has been absorbed into the radial velocity.
        let mut lower = 0.0;
        let mut upper = time.min(1.0);
        if self.alpha < 0.0 {
            let hyperbolic_limit = self.anomaly_scale.recip();
            // Use the cubic estimate only when both bounds skip at least
            // one doubling. The hyperbolic limit keeps the argument near one.
            upper = if self.anomaly_scale <= 0.5 && time >= 8.0 {
                time.cbrt().min(hyperbolic_limit)
            } else {
                upper.min(hyperbolic_limit)
            };
        }
        let mut remaining = MAX_BRACKET_DOUBLINGS;
        let mut trial = self.evaluate::<GROUPED>(upper, time);
        while let Some(sample) = trial {
            if sample.residual >= 0.0 {
                break;
            }
            // Avoid doubling past a resolved root whose residual rounded
            // slightly below zero.
            if sample.radius > sample.radius_roundoff && sample.certifies_root(time, upper) {
                return Ok(sample);
            }
            if remaining == 0 {
                return Err(Error::NoConvergence);
            }
            lower = upper;
            upper *= 2.0;
            remaining -= 1;
            trial = self.evaluate::<GROUPED>(upper, time);
        }

        let mut x = upper;
        let mut previous_step = upper - lower;
        for step in 0..MAX_ROOT_STEPS {
            let mut correction = f64::INFINITY;
            if let Some(sample) = trial {
                if sample.certifies_root(time, x) {
                    return Ok(sample);
                }
                correction = sample.correction();
                if sample.residual < 0.0 {
                    lower = x;
                } else {
                    upper = x;
                }
            } else {
                // An overflowing trial never certifies a root. Search toward
                // the last finite lower endpoint.
                upper = x;
            }
            let newton = x - correction;
            let next =
                if lower < newton && newton < upper && correction.abs() <= 0.5 * previous_step {
                    newton
                } else {
                    lower + 0.5 * (upper - lower)
                };
            if next <= lower || next >= upper {
                return self.finish_bracket::<GROUPED>(
                    lower,
                    upper,
                    time,
                    MAX_ROOT_STEPS - step - 1,
                );
            }
            previous_step = (next - x).abs();
            x = next;
            trial = self.evaluate::<GROUPED>(x, time);
        }
        Err(Error::NoConvergence)
    }

    fn finish_bracket<const GROUPED: bool>(
        &self,
        lower: f64,
        upper: f64,
        time: f64,
        remaining: usize,
    ) -> Result<Sample, Error> {
        // If binary64 leaves no interior point, the signed bracket supplies
        // the correction bound. The residual must still pass independently.
        if upper - lower > ROOT_TOLERANCE * lower {
            return Err(Error::NoConvergence);
        }
        let left = self
            .evaluate::<GROUPED>(lower, time)
            .ok_or(Error::NoConvergence)?;
        let right = self
            .evaluate::<GROUPED>(upper, time)
            .ok_or(Error::NoConvergence)?;
        if left.residual > 0.0 || right.residual < 0.0 {
            return Err(Error::NoConvergence);
        }
        let (x, best) = closer_to_root((lower, left), (upper, right));
        if best.radius > best.radius_roundoff && best.residual_within_tolerance(time) {
            return Ok(best);
        }
        if self.alpha < 0.0 && self.anomaly_scale * lower > 2.0 {
            return self.refine_hyperbolic::<GROUPED>(lower, upper, time, remaining);
        }
        self.rounding_limited_root(x, best, time)
    }

    // Judges the better end of a bracket that rounding does not let shrink.
    // On a slow arc through periapsis the terms of the time equation can be
    // more than 20 times larger than their sum. Their rounding then exceeds
    // the root tolerance even at the best representable anomaly. With opposite
    // signs at adjacent anomalies one residual is within this rounding plus
    // half a step of the equation. That step reaches 0.85ε of the summed
    // magnitudes at kx = 2, so the total stays below 6.85ε and passes at 8ε.
    // Grouping the terms can raise their sum by up to 19% there. The rounding
    // of that form still counts to less than 6ε of the ungrouped sum.
    fn rounding_limited_root(&self, x: f64, sample: Sample, time: f64) -> Result<Sample, Error> {
        let linear = if self.alpha > 0.0 { x } else { sample.g1 };
        let quadratic = self.radial_speed * sample.g2;
        let cubic = sample.residual - quadratic - (linear - time);
        let magnitude = time + linear + quadratic.abs() + cubic.abs();
        if !sample.residual_within_tolerance(magnitude) {
            return Err(Error::NoConvergence);
        }
        // The equation yields the elapsed time at this anomaly, so the state
        // is exact for a time within this distance of the requested one.
        let time_error = sample.residual.abs() + TIME_EQUATION_ROUNDOFF * magnitude;
        if sample.radius <= sample.radius_roundoff
            || !resolved_transit(self.alpha, time_error, sample.radius)
        {
            return Err(Error::OutOfRange);
        }
        Ok(sample)
    }

    fn evaluate_expm1<const GROUPED: bool>(&self, z: f64, time: f64) -> Option<(f64, Sample)> {
        if !z.is_finite() {
            return None;
        }
        let x = z.ln_1p() / self.anomaly_scale;
        let sample = if GROUPED && let Some(incoming) = self.incoming {
            self.evaluate_incoming(incoming, x, time, z)
        } else {
            let (_, _, g1, g2) = self.hyperbolic_terms(z);
            self.evaluate_ordinary(x, time, g1, g2, (g1 - x) / -self.alpha)
        }?;
        Some((x, sample))
    }

    fn refine_hyperbolic<const GROUPED: bool>(
        &self,
        lower: f64,
        upper: f64,
        time: f64,
        remaining: usize,
    ) -> Result<Sample, Error> {
        // A single anomaly ulp at a large angle can span several values of
        // the time residual. Re-establish the bracket in expm1(kx), charging
        // both transformed endpoint probes to the remaining root budget.
        let mut remaining = remaining.checked_sub(2).ok_or(Error::NoConvergence)?;
        let k = self.anomaly_scale;
        let mut lower = (k * lower).exp_m1();
        let mut upper = (k * upper).exp_m1();
        let left = self.evaluate_expm1::<GROUPED>(lower, time);
        let right = self.evaluate_expm1::<GROUPED>(upper, time);
        for (x, sample) in [left, right].into_iter().flatten() {
            if sample.radius > sample.radius_roundoff && sample.certifies_root(time, x) {
                return Ok(sample);
            }
        }
        let (Some(mut left), Some(mut right)) = (left, right) else {
            return Err(Error::NoConvergence);
        };
        loop {
            // Rounding of the changed variable could close the bracket or leave
            // both ends on one side of the root. No public input is known to
            // get here. As a defense the closer end then faces the same bound.
            let middle = lower + 0.5 * (upper - lower);
            let closed = middle <= lower || middle >= upper;
            if closed || left.1.residual > 0.0 || right.1.residual < 0.0 {
                let (x, best) = closer_to_root(left, right);
                return self.rounding_limited_root(x, best, time);
            }
            remaining = remaining.checked_sub(1).ok_or(Error::NoConvergence)?;
            let (x, sample) = self
                .evaluate_expm1::<GROUPED>(middle, time)
                .ok_or(Error::NoConvergence)?;
            if sample.radius > sample.radius_roundoff && sample.certifies_root(time, x) {
                return Ok(sample);
            }
            if sample.residual < 0.0 {
                lower = middle;
                left = (x, sample);
            } else {
                upper = middle;
                right = (x, sample);
            }
        }
    }
}

// The end of a bracket whose anomaly leaves the smaller time residual.
fn closer_to_root(left: (f64, Sample), right: (f64, Sample)) -> (f64, Sample) {
    if left.1.residual.abs() < right.1.residual.abs() {
        left
    } else {
        right
    }
}

fn stumpff_series(z: f64) -> (f64, f64) {
    let mut c = 0.5;
    let mut s = 1.0 / 6.0;
    let mut c_term = c;
    let mut s_term = s;
    for term in 1..SERIES_TERMS {
        let n = 2.0 * term as f64;
        c_term *= -z / ((n + 1.0) * (n + 2.0));
        s_term *= -z / ((n + 2.0) * (n + 3.0));
        let next_c = c + c_term;
        let next_s = s + s_term;
        if next_c == c && next_s == s {
            break;
        }
        c = next_c;
        s = next_s;
    }
    (c, s)
}

#[cfg(test)]
mod tests {
    use super::{ROOT_TOLERANCE, resolved_orbital_plane, stumpff_series};
    use crate::geometry::Vector3;

    #[test]
    fn output_plane_check_preserves_the_exact_boundary() {
        // Each mask comes from the exact inequality on the represented
        // components. Its low bit corresponds to the first factor below.
        for (position_scale, velocity_scale, axis_mask, diagonals_mask) in [
            (1.0, 1.0, 0x387, 0x203),
            (1e150, 1e-150, 0x387, 0x303),
            (1e154, 1e154, 0x387, 0x201),
            (1e-154, 1e-154, 0x387, 0x303),
            (1e-75, 1e-75, 0x387, 0x303),
            (f64::MAX, 1e-200, 0x387, 0x303),
        ] {
            for (index, multiple) in [
                -96.0, -64.0, -33.0, -32.0, 0.0, 16.0, 32.0, 33.0, 64.0, 96.0,
            ]
            .into_iter()
            .enumerate()
            {
                let transverse = velocity_scale * (multiple * f64::EPSILON);
                for (position_y, velocity_y, mask) in [
                    (0.0, 0.0, axis_mask),
                    (position_scale, velocity_scale, diagonals_mask),
                ] {
                    let position = Vector3::new(position_scale, position_y, 0.0);
                    let velocity = Vector3::new(velocity_scale, velocity_y + transverse, 0.0);
                    assert_eq!(
                        resolved_orbital_plane(position, velocity),
                        mask & (1 << index) != 0,
                        "position {position:?}, velocity {velocity:?}"
                    );
                }
            }
        }
        let radial = Vector3::new(1.0, 0.0, 0.0);
        assert!(!resolved_orbital_plane(radial, radial));
        assert!(resolved_orbital_plane(radial, Vector3::new(0.0, 1.0, 0.0)));
        for invalid in [
            Vector3::ZERO,
            Vector3::new(0.0, f64::NAN, 0.0),
            Vector3::new(0.0, f64::INFINITY, 0.0),
        ] {
            assert!(!resolved_orbital_plane(radial, invalid));
            assert!(!resolved_orbital_plane(invalid, radial));
        }
    }

    #[test]
    fn exact_norm_accounts_for_low_product_parts() {
        use super::{exact_product, exact_squared_norm_matches};

        let scale = (1_u64 << 28) as f64;
        let position = Vector3::new(399_999_999.0 / scale, 40_000.0 / scale, 0.0);
        let radius = 400_000_001.0 / scale;
        let square = exact_product(radius, radius).unwrap();
        assert_ne!(square.1, 0.0);
        assert!(exact_squared_norm_matches(position, square));
        assert!(!exact_squared_norm_matches(position, (square.0, 0.0)));
        let neighboring_square = exact_product(radius.next_up(), radius.next_up()).unwrap();
        assert!(!exact_squared_norm_matches(position, neighboring_square));

        let tiny = 2.0_f64.powi(-500).next_up();
        assert!((tiny * tiny).is_normal());
        assert!(exact_product(tiny, tiny).is_none());
        let exact_subnormal_root = 2.0_f64.powi(-537);
        assert_eq!(
            exact_product(exact_subnormal_root, exact_subnormal_root),
            Some((f64::from_bits(1), 0.0))
        );
    }

    #[test]
    fn underflowing_energy_has_a_bound_without_an_exact_zero_certificate() {
        use super::{exact_squared_norm_matches, refined_energy_bound, unresolved_energy};

        let position = Vector3::new(1.0, 0.0, 0.0);
        let velocity = Vector3::new(2.0_f64.powi(-600), 1.0, 1.0);
        assert!(!exact_squared_norm_matches(velocity, (2.0, 0.0)));
        let (alpha, uncertainty) = refined_energy_bound(position, velocity, 1.0, 2.0, 1.0);
        assert_eq!(alpha, 0.0);
        assert!(uncertainty >= f64::from_bits(1));
        assert!(!unresolved_energy(alpha, uncertainty, 1e35));
    }

    use super::{Equation, Error, Sample, resolved_transit};
    use super::{MAX_BRACKET_DOUBLINGS, MAX_ROOT_STEPS, SERIES_TERMS};

    // Unit radius and μ, solved forward in time without the grouped form.
    fn equation(radial: f64, transverse: f64) -> Equation<'static> {
        let alpha = 2.0 - radial * radial - transverse * transverse;
        Equation {
            alpha,
            anomaly_scale: alpha.abs().sqrt(),
            radial_speed: radial,
            incoming: None,
        }
    }

    fn sample(equation: &Equation, x: f64, time: f64) -> Sample {
        equation.evaluate::<false>(x, time).unwrap()
    }

    // A slow flyby whose time equation cancels about 20-fold at this anomaly.
    fn cancelling() -> (Equation<'static>, f64, f64, f64) {
        let equation = equation(-1.571_619_880_485_105, 0.147_364_606_376_879_48);
        let x = 2.51;
        let at_zero = sample(&equation, x, 0.0);
        let time = at_zero.residual;
        let quadratic = (equation.radial_speed * at_zero.g2).abs();
        let magnitude = time + at_zero.g1 + quadratic + (time - at_zero.g1 + quadratic).abs();
        assert!(magnitude > 18.0 * time);
        (equation, x, time, magnitude)
    }

    #[test]
    fn a_closed_bracket_is_accepted_only_within_the_rounding_of_its_terms() {
        let (equation, x, time, magnitude) = cancelling();
        let documented_allowance = 8.0 * f64::EPSILON * magnitude;
        for sign in [1.0, -1.0] {
            // Above the tolerance relative to the time alone, and below the
            // tolerance relative to the terms that were summed.
            let near = time + sign * 0.7 * documented_allowance;
            let root = sample(&equation, x, near);
            assert!(!root.residual_within_tolerance(near));
            let accepted = equation.rounding_limited_root(x, root, near).unwrap();
            assert_eq!((accepted.g1, accepted.g2), (root.g1, root.g2));

            let far = time + sign * 1.5 * documented_allowance;
            let outcome = equation.rounding_limited_root(x, sample(&equation, x, far), far);
            assert_eq!(outcome.err(), Some(Error::NoConvergence));
        }
    }

    #[test]
    fn an_accepted_time_error_must_resolve_the_local_motion() {
        // Both plunges end at their periapsis, at about half the squared
        // transverse speed. The same time error is resolved at a radius near
        // 1e-3 and exceeds 1e-7 of the crossing time near 1e-6.
        for (transverse, expected) in [(4e-2, None), (1.5e-3, Some(Error::OutOfRange))] {
            let equation = equation(-1.9, transverse);
            let k = equation.anomaly_scale;
            let x = (-equation.radial_speed * k / (1.0 - equation.alpha)).atanh() / k;
            let time = sample(&equation, x, 0.0).residual;
            let root = sample(&equation, x, time);
            assert!(root.radius > root.radius_roundoff);
            assert!(root.radius < transverse * transverse);
            assert_eq!(
                equation.rounding_limited_root(x, root, time).err(),
                expected,
                "radius {}",
                root.radius
            );
        }
    }

    #[test]
    fn a_closed_bracket_returns_the_end_with_the_smaller_residual() {
        // Rounding makes the time equation uneven between neighbours here.
        // Each closed bracket with a sign change must return its better end,
        // although the other one often meets the same bound.
        let (equation, start, _, _) = cancelling();
        let (mut lower, mut chosen) = (start, [0; 2]);
        for _ in 0..400 {
            let upper = lower.next_up();
            let time = sample(&equation, lower, 0.0).residual;
            for time in [time.next_up(), time * (1.0 + 4.0 * f64::EPSILON)] {
                let (left, right) = (
                    sample(&equation, lower, time),
                    sample(&equation, upper, time),
                );
                let (below, above) = (left.residual.abs(), right.residual.abs());
                if left.residual > 0.0 || right.residual < 0.0 || below == above {
                    continue;
                }
                let root = equation
                    .finish_bracket::<false>(lower, upper, time, MAX_ROOT_STEPS)
                    .unwrap();
                assert_eq!(root.residual.abs(), below.min(above));
                chosen[usize::from(above < below)] += 1;
            }
            lower = upper;
        }
        assert!(chosen[0] > 20 && chosen[1] > 20, "{chosen:?}");
    }

    #[test]
    fn a_vanishing_speed_never_limits_the_crossing_time() {
        // At the apoapsis of a nearly radial ellipse 2/ρ - α can round below
        // zero. The crossing time is then unbounded, not undefined.
        let alpha = 0.7;
        let apoapsis = (2.0_f64 / alpha).next_up().next_up();
        assert!(2.0 / apoapsis - alpha < 0.0);
        assert!(resolved_transit(alpha, 1.0, apoapsis));
        assert!(!resolved_transit(alpha, 1.0, 0.5 * apoapsis));
    }

    #[test]
    fn an_open_or_one_sided_bracket_never_yields_a_root() {
        let (equation, x, time, _) = cancelling();
        for (lower, upper) in [
            // Straddles the root and is far too wide.
            (x * (1.0 - 1e-9), x * (1.0 + 1e-9)),
            // Adjacent anomalies on one side of it.
            ((x * 0.99), (x * 0.99).next_up()),
            ((x * 1.01), (x * 1.01).next_up()),
        ] {
            let outcome = equation.finish_bracket::<false>(lower, upper, time, MAX_ROOT_STEPS);
            assert_eq!(outcome.err(), Some(Error::NoConvergence));
        }
    }

    #[test]
    fn a_closed_refined_bracket_is_not_an_exhausted_budget() {
        // Beyond kx = 2 the ungrouped form of these inbound arcs leaves more
        // than 8ε of the time at every anomaly the refinement can represent.
        for (radial, transverse, x) in [
            (-1.761, 0.0557, 2.474_257_282_351_931),
            (-1.763, 0.0575, 2.086_761_341_791_901_5),
        ] {
            let equation = equation(radial, transverse);
            assert!(equation.anomaly_scale * x > 2.0);
            let left = sample(&equation, x, 0.0);
            let right = sample(&equation, x.next_up(), 0.0);
            let time = left.residual + 0.5 * (right.residual - left.residual);
            for bound in [x, x.next_up()] {
                assert!(!sample(&equation, bound, time).residual_within_tolerance(time));
            }
            let root = equation
                .finish_bracket::<false>(x, x.next_up(), time, MAX_ROOT_STEPS)
                .unwrap();
            assert!((root.g1 / left.g1 - 1.0).abs() < 1e-14);
            assert!((root.g2 / left.g2 - 1.0).abs() < 1e-14);
        }
    }

    #[test]
    fn the_work_limits_keep_their_documented_values() {
        // No known input exhausts the root steps, so a larger limit could not
        // be seen from outside.
        assert_eq!(
            (MAX_BRACKET_DOUBLINGS, MAX_ROOT_STEPS, SERIES_TERMS),
            (64, 96, 20)
        );
    }

    #[test]
    fn an_exhausted_refinement_budget_is_reported() {
        // One anomaly step at kx near 40 spans several values of the time
        // residual, so the root needs the refined variable and its budget.
        let equation = equation(0.5, 1.6);
        let x = 40.0 / equation.anomaly_scale;
        let (left, right) = (
            sample(&equation, x, 0.0).residual,
            sample(&equation, x.next_up(), 0.0).residual,
        );
        let time = left + 0.5 * (right - left);
        let finish = |remaining| equation.finish_bracket::<false>(x, x.next_up(), time, remaining);
        assert!(!sample(&equation, x, time).residual_within_tolerance(time));
        assert!(finish(MAX_ROOT_STEPS).is_ok());
        for remaining in [0, 1, 2] {
            assert_eq!(finish(remaining).err(), Some(Error::NoConvergence));
        }
    }

    #[test]
    fn stumpff_series_matches_analytic_endpoints() {
        assert_eq!(stumpff_series(0.0), (0.5, 1.0 / 6.0));
        let angle = 2.0_f64;
        let (c, s) = stumpff_series(4.0);
        assert!(c.is_finite() && s.is_finite());
        assert!((c - (1.0 - angle.cos()) / 4.0).abs() <= ROOT_TOLERANCE);
        assert!((s - (angle - angle.sin()) / 8.0).abs() <= ROOT_TOLERANCE);
        let (c, s) = stumpff_series(-4.0);
        assert!(c.is_finite() && s.is_finite());
        assert!((c - (angle.cosh() - 1.0) / 4.0).abs() <= ROOT_TOLERANCE);
        assert!((s - (angle.sinh() - angle) / 8.0).abs() <= ROOT_TOLERANCE);
    }
}
