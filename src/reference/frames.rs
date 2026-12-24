//! Reference frames: fixed rotations between the ICRS and the J2000 mean
//! equator and ecliptic, and the moving frames of date ([`Frame`],
//! [`FrameRotation`]; precession and nutation are in `precnut`).
//!
//! The JPL ephemerides are given on ICRF axes. The classical "J2000" mean
//! equator and equinox differs from the ICRS by a constant **frame bias** of
//! about 20 milliarcseconds; the J2000 ecliptic is the J2000 mean equator
//! rotated by the J2000 obliquity.
//!
//! Sources:
//! * G. Petit & B. Luzum (eds.), *IERS Conventions (2010)*, IERS Technical
//!   Note 36, §5.4.4: frame bias `B = R1(−η0)·R2(ξ0)·R3(dα0)` with
//!   `ξ0 = −0.0166170″`, `η0 = −0.0068192″`, `dα0 = −0.01460″`.
//! * IERS Conventions (2010), §5.6.4 (IAU 2006 precession, Hilton et al. 2006):
//!   obliquity of the ecliptic at J2000, `ε0 = 84381.406″`.
//!
//! Note: some software (including NAIF's `ECLIPJ2000` frame used by JPL
//! Horizons) defines the J2000 ecliptic with the older IAU 1976 obliquity
//! 84381.448″ and without frame bias. Results then differ from this module's
//! IAU 2006 ecliptic by up to about 0.04″.
//!
//! Rotation convention (IERS): `R1(θ)`, `R2(θ)`, `R3(θ)` rotate the
//! coordinate axes by `θ` about x, y, z (positive anticlockwise seen from the
//! positive axis).

/// Arcseconds to radians.
pub const ARCSEC_TO_RAD: f64 = core::f64::consts::PI / (180.0 * 3600.0);

/// Frame-bias angle ξ0 (arcseconds), IERS Conventions (2010) eq. 5.21.
pub const XI0_ARCSEC: f64 = -0.016_617_0;
/// Frame-bias angle η0 (arcseconds), IERS Conventions (2010) eq. 5.21.
pub const ETA0_ARCSEC: f64 = -0.006_819_2;
/// Frame-bias angle dα0 (arcseconds), IERS Conventions (2010) eq. 5.21.
pub const DALPHA0_ARCSEC: f64 = -0.014_60;
/// Obliquity of the ecliptic at J2000 (IAU 2006), arcseconds.
pub const EPS0_ARCSEC: f64 = 84_381.406;

/// A 3×3 rotation matrix, row-major.
pub type Matrix3 = [[f64; 3]; 3];

/// Rotation of the axes about x by `a` radians.
pub fn r1(a: f64) -> Matrix3 {
    let (s, c) = a.sin_cos();
    [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
}

/// Rotation of the axes about y by `a` radians.
pub fn r2(a: f64) -> Matrix3 {
    let (s, c) = a.sin_cos();
    [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]
}

/// Rotation of the axes about z by `a` radians.
pub fn r3(a: f64) -> Matrix3 {
    let (s, c) = a.sin_cos();
    [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]
}

/// Matrix product `a · b`.
pub fn mul(a: &Matrix3, b: &Matrix3) -> Matrix3 {
    let mut m = [[0.0; 3]; 3];
    for (i, row) in m.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            *cell = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    m
}

/// Matrix–vector product `m · v`.
pub fn apply(m: &Matrix3, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

/// Transposed matrix–vector product `mᵀ · v` (the inverse rotation).
pub fn apply_transpose(m: &Matrix3, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2],
        m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
        m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2],
    ]
}

/// Frame-bias matrix: ICRS → J2000 mean equator and equinox,
/// `B = R1(−η0)·R2(ξ0)·R3(dα0)`.
pub fn bias_matrix() -> Matrix3 {
    mul(
        &r1(-ETA0_ARCSEC * ARCSEC_TO_RAD),
        &mul(
            &r2(XI0_ARCSEC * ARCSEC_TO_RAD),
            &r3(DALPHA0_ARCSEC * ARCSEC_TO_RAD),
        ),
    )
}

/// ICRS → J2000 mean ecliptic and equinox (IAU 2006): `R1(ε0)·B`.
pub fn icrs_to_ecliptic_j2000_matrix() -> Matrix3 {
    mul(&r1(EPS0_ARCSEC * ARCSEC_TO_RAD), &bias_matrix())
}

/// Cartesian → spherical: `(longitude in [0, 360) degrees, latitude degrees,
/// radius)`. The zero vector gives `(0, 0, 0)`.
pub fn to_spherical(v: [f64; 3]) -> (f64, f64, f64) {
    let rxy = v[0].hypot(v[1]);
    let r = rxy.hypot(v[2]);
    if r == 0.0 {
        return (0.0, 0.0, 0.0);
    }
    let lon = v[1].atan2(v[0]).to_degrees().rem_euclid(360.0);
    // rem_euclid can return 360.0 for tiny negative inputs.
    let lon = if lon >= 360.0 { 0.0 } else { lon };
    (lon, v[2].atan2(rxy).to_degrees(), r)
}

/// An output reference frame. All are right-handed; "of date" frames move
/// with precession (and nutation, for "true") and need a time.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Frame {
    /// ICRF axes (the frame of the JPL ephemerides; for geocentric vectors,
    /// the GCRS).
    Icrf,
    /// J2000 mean ecliptic and equinox (IAU 2006 obliquity, with frame bias).
    EclipticJ2000,
    /// Mean equator and mean equinox of date (IAU 2006 precession).
    MeanEquatorOfDate,
    /// True equator and true equinox of date (IAU 2006 precession,
    /// IAU 2000A_R06 nutation): the frame of apparent right ascension and
    /// declination.
    TrueEquatorOfDate,
    /// Ecliptic of date, mean equinox of date (precession only).
    MeanEclipticOfDate,
    /// Ecliptic of date, true equinox of date (precession and nutation in
    /// longitude): the frame of apparent ("tropical") ecliptic longitude.
    TrueEclipticOfDate,
}

/// The rotation from ICRF axes to a [`Frame`] at one instant, with its rate,
/// so that velocities are transformed correctly in moving frames.
///
/// Computing it costs a few nutation evaluations; to transform many states
/// at the same time, build one `FrameRotation` and [`apply`](Self::apply) it
/// to each.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrameRotation {
    /// Rotation matrix ICRF → frame.
    pub matrix: Matrix3,
    /// Time derivative of the rotation matrix, per second (TT).
    pub rate: Matrix3,
}

/// Angles that define the frames of date (radians): Fukushima–Williams
/// `γ̄, φ̄, ψ̄, ε_A` and nutation `Δψ, Δε`.
#[derive(Clone, Copy)]
struct DateAngles {
    gamb: f64,
    phib: f64,
    psib: f64,
    eps_a: f64,
    dpsi: f64,
    deps: f64,
}

impl DateAngles {
    fn at(t: f64, with_nutation: bool) -> (DateAngles, DateAngles) {
        use crate::precnut;
        let (gamb, phib, psib, eps_a) = precnut::fw_angles(t);
        let (rg, rp, rs, re) = precnut::fw_angle_rates(t);
        let ((dpsi, deps), (rdpsi, rdeps)) = if with_nutation {
            precnut::nutation_with_rate(t)
        } else {
            ((0.0, 0.0), (0.0, 0.0))
        };
        (
            DateAngles {
                gamb,
                phib,
                psib,
                eps_a,
                dpsi,
                deps,
            },
            DateAngles {
                gamb: rg,
                phib: rp,
                psib: rs,
                eps_a: re,
                dpsi: rdpsi,
                deps: rdeps,
            },
        )
    }

    /// `self + k × rate`.
    fn step(&self, rate: &DateAngles, k: f64) -> DateAngles {
        DateAngles {
            gamb: self.gamb + k * rate.gamb,
            phib: self.phib + k * rate.phib,
            psib: self.psib + k * rate.psib,
            eps_a: self.eps_a + k * rate.eps_a,
            dpsi: self.dpsi + k * rate.dpsi,
            deps: self.deps + k * rate.deps,
        }
    }

    /// The matrix ICRF → `frame` (a frame of date) from these angles.
    fn matrix(&self, frame: Frame) -> Matrix3 {
        let fw = |psi: f64| mul(&r3(-psi), &mul(&r1(self.phib), &r3(self.gamb)));
        match frame {
            Frame::Icrf => r3(0.0),
            Frame::EclipticJ2000 => icrs_to_ecliptic_j2000_matrix(),
            Frame::MeanEquatorOfDate => mul(&r1(-self.eps_a), &fw(self.psib)),
            Frame::TrueEquatorOfDate => {
                mul(&r1(-(self.eps_a + self.deps)), &fw(self.psib + self.dpsi))
            }
            // Ecliptic of date = R1(ε)·[equator of date] with ε the obliquity
            // used there, which cancels the first rotation: R3(−ψ)·R1(φ̄)·R3(γ̄).
            Frame::MeanEclipticOfDate => fw(self.psib),
            Frame::TrueEclipticOfDate => fw(self.psib + self.dpsi),
        }
    }
}

fn needs_nutation(frame: Frame) -> bool {
    matches!(frame, Frame::TrueEquatorOfDate | Frame::TrueEclipticOfDate)
}

/// The matrix ICRF → `frame` at `t` (TT centuries from J2000).
pub fn frame_matrix(frame: Frame, t: f64) -> Matrix3 {
    match frame {
        Frame::Icrf => r3(0.0),
        Frame::EclipticJ2000 => icrs_to_ecliptic_j2000_matrix(),
        _ => DateAngles::at(t, needs_nutation(frame)).0.matrix(frame),
    }
}

impl FrameRotation {
    /// The rotation to `frame` at time `t`.
    pub fn new(frame: Frame, t: crate::Time) -> FrameRotation {
        let tc = t.tt_centuries();
        let (matrix, rate) = match frame {
            Frame::Icrf | Frame::EclipticJ2000 => (frame_matrix(frame, tc), [[0.0; 3]; 3]),
            _ => {
                // One nutation evaluation gives the angles and their analytic
                // rates; matrices at t ± 1 h from the stepped angles give the
                // rate by central difference.
                const H_S: f64 = 3_600.0;
                let h = H_S / (crate::time::DAYS_PER_CENTURY * crate::time::SECONDS_PER_DAY);
                let (ang, r) = DateAngles::at(tc, needs_nutation(frame));
                let a = ang.step(&r, h).matrix(frame);
                let b = ang.step(&r, -h).matrix(frame);
                (
                    ang.matrix(frame),
                    core::array::from_fn(|i| {
                        core::array::from_fn(|j| (a[i][j] - b[i][j]) / (2.0 * H_S))
                    }),
                )
            }
        };
        FrameRotation { matrix, rate }
    }

    /// The rotation from ICRF axes.
    pub(crate) fn matrix(&self) -> &Matrix3 {
        &self.matrix
    }

    /// Transforms a state from ICRF axes: `r′ = M r`, `v′ = M v + Ṁ r`.
    pub fn apply(&self, s: &crate::State) -> crate::State {
        let r = apply(&self.matrix, s.position);
        let v = apply(&self.matrix, s.velocity);
        let w = apply(&self.rate, s.position);
        crate::State {
            position: r,
            velocity: [v[0] + w[0], v[1] + w[1], v[2] + w[2]],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bias_first_order_form() {
        // To first order, B = I + [[0, dα0, −ξ0], [−dα0, 0, −η0], [ξ0, η0, 0]].
        let b = bias_matrix();
        let (x, e, a) = (
            XI0_ARCSEC * ARCSEC_TO_RAD,
            ETA0_ARCSEC * ARCSEC_TO_RAD,
            DALPHA0_ARCSEC * ARCSEC_TO_RAD,
        );
        let want = [[1.0, a, -x], [-a, 1.0, -e], [x, e, 1.0]];
        for i in 0..3 {
            for j in 0..3 {
                assert!((b[i][j] - want[i][j]).abs() < 1e-14, "{i}{j}");
            }
        }
    }

    #[test]
    fn ecliptic_pole_and_equinox() {
        let m = icrs_to_ecliptic_j2000_matrix();
        // The J2000 equinox direction stays on the ecliptic at longitude 0
        // (to within the bias, < 0.1″).
        let x = apply(&m, [1.0, 0.0, 0.0]);
        let (lon, lat, _) = to_spherical(x);
        let lon = if lon > 180.0 { lon - 360.0 } else { lon };
        assert!(lon.abs() * 3600.0 < 0.1 && lat.abs() * 3600.0 < 0.1);
        // The ICRS pole sits at ecliptic latitude 90° − ε0.
        let (_, lat, _) = to_spherical(apply(&m, [0.0, 0.0, 1.0]));
        assert!(((90.0 - lat) * 3600.0 - EPS0_ARCSEC).abs() < 0.1);
        // Rotations preserve length and invert with the transpose.
        let v = [0.3, -0.4, 1.2];
        let back = apply_transpose(&m, apply(&m, v));
        for k in 0..3 {
            assert!((back[k] - v[k]).abs() < 1e-15);
        }
    }

    #[test]
    fn spherical() {
        assert_eq!(to_spherical([0.0, 0.0, 0.0]), (0.0, 0.0, 0.0));
        let (l, b, r) = to_spherical([0.0, -2.0, 0.0]);
        assert!((l - 270.0).abs() < 1e-12 && b.abs() < 1e-12 && (r - 2.0).abs() < 1e-15);
    }

    #[test]
    fn ecliptic_of_date_is_equator_rotated_by_obliquity() {
        use crate::precnut;
        let t = 0.37;
        let (dpsi, deps) = precnut::nutation(t);
        let eps = precnut::mean_obliquity(t);
        let a = mul(&r1(eps + deps), &frame_matrix(Frame::TrueEquatorOfDate, t));
        let b = frame_matrix(Frame::TrueEclipticOfDate, t);
        let c = mul(&r1(eps), &frame_matrix(Frame::MeanEquatorOfDate, t));
        let d = frame_matrix(Frame::MeanEclipticOfDate, t);
        for i in 0..3 {
            for j in 0..3 {
                assert!((a[i][j] - b[i][j]).abs() < 1e-15, "true {i}{j}");
                assert!((c[i][j] - d[i][j]).abs() < 1e-15, "mean {i}{j}");
            }
        }
        // True and mean ecliptic longitudes differ by Δψ.
        let v = [0.3, 0.8, 0.2];
        let lt = to_spherical(apply(&b, v)).0;
        let lm = to_spherical(apply(&d, v)).0;
        assert!(((lt - lm) * 3600.0 - dpsi / ARCSEC_TO_RAD).abs() < 1e-6);
    }

    #[test]
    fn frame_rotation_velocity_is_consistent() {
        // A fixed direction in the ICRF appears to move in a frame of date;
        // the transformed velocity must match the change of position.
        let t = crate::Time::from_tdb_seconds(7.0e8).unwrap();
        let s = crate::State {
            position: [1.0e8, 2.0e8, -5.0e7],
            velocity: [0.0; 3],
        };
        for f in [
            Frame::TrueEclipticOfDate,
            Frame::MeanEquatorOfDate,
            Frame::TrueEquatorOfDate,
        ] {
            let a = FrameRotation::new(f, t);
            let b = FrameRotation::new(f, t.add_seconds(100.0).unwrap());
            let c = FrameRotation::new(f, t.add_seconds(-100.0).unwrap());
            let v = a.apply(&s).velocity;
            let (pb, pc) = (b.apply(&s).position, c.apply(&s).position);
            let speed = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            for i in 0..3 {
                let fd = (pb[i] - pc[i]) / 200.0;
                assert!((fd - v[i]).abs() < 1e-6 * speed, "{f:?} {i}: {fd} {}", v[i]);
            }
        }
    }
}
