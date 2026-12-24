//! Altitude and azimuth; rising, setting, transits and twilight.
//!
//! # Definitions
//!
//! * Positions are **apparent and topocentric** ([`Correction::Apparent`]
//!   from the observer's place), so parallax is already included, and
//!   **airless** (no refraction). Altitude and azimuth use the geodetic
//!   latitude, the true equator of date and the local apparent sidereal
//!   time; polar motion is neglected (< 1″).
//! * A body **rises or sets** when the chosen point of its disc (upper limb,
//!   centre or lower limb) **appears** on the horizon: its airless altitude
//!   equals `h₀ = H − R − s·SD`, with `H` the apparent altitude of the
//!   horizon (0 for a sea-level horizon; negative for a horizon seen from
//!   above, positive for mountains), `R` the refraction there, `SD` the
//!   topocentric semi-diameter and `s = +1, 0, −1` for upper limb, centre,
//!   lower limb.
//! * **Upper / lower transit:** the local hour angle is 0° / 180°.
//! * **Twilight** begins (morning) or ends (evening) when the Sun's centre
//!   is 6° (civil), 12° (nautical) or 18° (astronomical) below the airless
//!   horizon: [`RiseSetOptions::twilight`].
//!
//! The default options are the usual almanac convention: upper limb,
//! standard refraction of 34′ at the horizon (so the Sun rises at an
//! airless altitude of about −50′).
//!
//! # Sources
//!
//! * Rising/setting conventions and `h₀`: J. Meeus, *Astronomical
//!   Algorithms*, 2nd ed. (1998) ch. 15; *Explanatory Supplement to the
//!   Astronomical Almanac*, 3rd ed. (2013) ch. 7 (rise, set, twilight).
//! * Refraction: G. G. Bennett, *J. Navigation* 35 (1982) 255–259 (apparent
//!   → true), and T. Saemundsson, *Sky & Telescope* 72 (1986) 70 (true →
//!   apparent), as given in Meeus (1998) ch. 16, with the pressure and
//!   temperature factor `(P / 1010 hPa) · (283 K / (273 K + T))`.
//! * Radii: Sun 695 700 km (IAU 2015 Resolution B3, nominal solar radius);
//!   Moon 1737.4 km (IAU WGCCRE mean radius, Archinal et al. 2018).
//! * Horizontal coordinates: Meeus (1998) ch. 13.

use crate::reference::place::EarthOrientation;
use crate::search;
use crate::{Body, Correction, Engine, Error, Place, Result, Time, frames};

const SUN_RADIUS_KM: f64 = 695_700.0;
const MOON_RADIUS_KM: f64 = 1_737.4;

/// Atmospheric refraction model for rising and setting.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Refraction {
    /// No refraction (airless).
    None,
    /// The almanac convention: 34′ at the horizon.
    Standard,
    /// Bennett's formula for the given pressure (hPa) and temperature (°C).
    Bennett {
        /// Air pressure at the observer, hPa (1010 is typical at sea level).
        pressure_hpa: f64,
        /// Air temperature, °C.
        temperature_c: f64,
    },
}

/// Which point of the disc defines the event.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Limb {
    /// Top edge (the usual almanac sunrise and moonrise).
    Upper,
    /// Centre of the disc (used by some Hindu almanacs).
    Center,
    /// Bottom edge.
    Lower,
}

/// Options for [`Engine::rise_set`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RiseSetOptions {
    /// Refraction at the horizon.
    pub refraction: Refraction,
    /// Which point of the disc.
    pub limb: Limb,
    /// Apparent altitude of the horizon, degrees (0 = sea-level horizon).
    pub horizon_altitude_deg: f64,
}

impl Default for RiseSetOptions {
    fn default() -> Self {
        RiseSetOptions {
            refraction: Refraction::Standard,
            limb: Limb::Upper,
            horizon_altitude_deg: 0.0,
        }
    }
}

/// Twilight kinds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Twilight {
    /// Sun's centre 6° below the horizon.
    Civil,
    /// 12° below.
    Nautical,
    /// 18° below.
    Astronomical,
}

impl RiseSetOptions {
    /// Options whose "rise" and "set" events for the Sun are the start of
    /// morning twilight and the end of evening twilight.
    pub fn twilight(kind: Twilight) -> RiseSetOptions {
        RiseSetOptions {
            refraction: Refraction::None,
            limb: Limb::Center,
            horizon_altitude_deg: match kind {
                Twilight::Civil => -6.0,
                Twilight::Nautical => -12.0,
                Twilight::Astronomical => -18.0,
            },
        }
    }

    fn check(&self) -> Result<()> {
        if !self.horizon_altitude_deg.is_finite() {
            return Err(Error::NotFinite);
        }
        if let Refraction::Bennett {
            pressure_hpa,
            temperature_c,
        } = self.refraction
        {
            if !(pressure_hpa.is_finite() && temperature_c.is_finite())
                || pressure_hpa < 0.0
                || temperature_c <= -273.0
            {
                return Err(Error::OutOfRange("refraction: pressure or temperature"));
            }
        }
        Ok(())
    }

    /// Refraction (degrees) at the apparent horizon altitude.
    fn horizon_refraction(&self) -> f64 {
        match self.refraction {
            Refraction::None => 0.0,
            Refraction::Standard => 34.0 / 60.0,
            Refraction::Bennett {
                pressure_hpa,
                temperature_c,
            } => {
                refraction_apparent_to_true(self.horizon_altitude_deg, pressure_hpa, temperature_c)
            }
        }
    }
}

/// Refraction (degrees) for an **apparent** (observed) altitude `h`
/// (degrees): true altitude = `h − R`. Bennett (1982); about 0.07″ accurate
/// above 15°, and valid down to about −1°.
pub fn refraction_apparent_to_true(h_deg: f64, pressure_hpa: f64, temperature_c: f64) -> f64 {
    let r_arcmin = 1.0 / (h_deg + 7.31 / (h_deg + 4.4)).to_radians().tan();
    r_arcmin / 60.0 * (pressure_hpa / 1010.0) * (283.0 / (273.0 + temperature_c))
}

/// Refraction (degrees) for a **true** (airless) altitude `h` (degrees):
/// apparent altitude = `h + R`. Saemundsson (1986), consistent with
/// [`refraction_apparent_to_true`] to about 4″.
pub fn refraction_true_to_apparent(h_deg: f64, pressure_hpa: f64, temperature_c: f64) -> f64 {
    let r_arcmin = 1.02 / (h_deg + 10.3 / (h_deg + 5.11)).to_radians().tan();
    r_arcmin / 60.0 * (pressure_hpa / 1010.0) * (283.0 / (273.0 + temperature_c))
}

/// Horizontal coordinates of a body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Horizontal {
    /// Airless apparent altitude, degrees.
    pub altitude_deg: f64,
    /// Azimuth, degrees from north through east, `[0, 360)`.
    pub azimuth_deg: f64,
    /// Local hour angle, degrees, `(−180, 180]` (negative = east of the
    /// meridian).
    pub hour_angle_deg: f64,
    /// Topocentric distance, km.
    pub distance_km: f64,
}

/// Kinds of daily event.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EventKind {
    /// Rising (or start of morning twilight).
    Rise,
    /// Setting (or end of evening twilight).
    Set,
    /// Upper transit (culmination on the meridian).
    UpperTransit,
    /// Lower transit.
    LowerTransit,
}

/// A rising, setting or transit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RiseSetEvent {
    /// What happened.
    pub kind: EventKind,
    /// When.
    pub time: Time,
    /// Where the body was at that moment.
    pub horizontal: Horizontal,
}

/// Longest span of one rise/set search, seconds: it keeps every sample.
const MAX_SPAN: f64 = 36_530.0 * 86_400.0;

fn wrap180(x: f64) -> f64 {
    let r = (x + 180.0).rem_euclid(360.0) - 180.0;
    if r == -180.0 { 180.0 } else { r }
}

/// Horizontal coordinates of a topocentric apparent state (GCRS axes).
fn horizontal_with(s: &crate::State, place: &Place, eo: &EarthOrientation) -> Result<Horizontal> {
    let gast = eo.gast;
    let v = frames::apply(&eo.npb, s.position);
    let dist = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if dist.is_nan() || dist <= 0.0 {
        return Err(Error::OutOfRange("body is at the observer"));
    }
    let ra = v[1].atan2(v[0]);
    let dec = (v[2] / dist).clamp(-1.0, 1.0).asin();
    let h = gast + place.longitude_deg.to_radians() - ra;
    let phi = place.latitude_deg.to_radians();
    let (sp, cp) = phi.sin_cos();
    let (sd, cd) = dec.sin_cos();
    let (sh, ch) = h.sin_cos();
    let alt = (sp * sd + cp * cd * ch).clamp(-1.0, 1.0).asin();
    let az = (-cd * sh).atan2(sd * cp - cd * sp * ch);
    Ok(Horizontal {
        altitude_deg: alt.to_degrees(),
        azimuth_deg: az.to_degrees().rem_euclid(360.0) % 360.0,
        hour_angle_deg: wrap180(h.to_degrees()),
        distance_km: dist,
    })
}

fn radius_km(body: Body) -> f64 {
    match body {
        Body::Sun => SUN_RADIUS_KM,
        Body::Moon => MOON_RADIUS_KM,
        _ => 0.0,
    }
}

impl Engine {
    /// Airless apparent altitude and azimuth of `body` from `place` at
    /// `t` (topocentric, true equator of date, local apparent sidereal time).
    pub fn altitude_azimuth(&self, body: Body, place: &Place, t: Time) -> Result<Horizontal> {
        let eo = self.earth_orientation(t);
        let s = self.observe_from_with(body, place, t, Correction::Apparent, &eo)?;
        horizontal_with(&s, place, &eo)
    }

    /// Airless apparent altitude and azimuth of a star from `place`.
    pub fn star_altitude_azimuth(
        &self,
        star: &crate::stars::Star,
        place: &Place,
        t: Time,
    ) -> Result<Horizontal> {
        let s = self.observe_star_at(star, place, t)?;
        horizontal_with(&s, place, &self.earth_orientation(t))
    }

    /// The first event of `kind` (rise, set or a transit) of `body` seen
    /// from `place` at or after `after`, to about 0.01 s; `None` if there
    /// is none within 400 days (a body that never rises there).
    ///
    /// Gives the same event as the first of that kind from
    /// [`Engine::rise_set`], with much less work: the time is
    /// predicted from the hour angle and refined by Newton steps on the
    /// exact position (usually four positions in all). Where that is not
    /// safe (a body close to never rising or never setting at the place),
    /// it searches like [`Engine::rise_set`], two days at a time.
    pub fn next_rise_set(
        &self,
        body: Body,
        place: &Place,
        after: Time,
        kind: EventKind,
        options: &RiseSetOptions,
    ) -> Result<Option<RiseSetEvent>> {
        let body = body.canonical();
        if matches!(body, Body::Earth) {
            return Err(Error::OutOfRange("rise/set of the Earth"));
        }
        options.check()?;
        if let Some(e) = self.next_event_fast(body, place, after, kind, options)? {
            return Ok(Some(e));
        }
        const CHUNK: f64 = 2.0 * 86_400.0;
        let mut start = after;
        for _ in 0..200 {
            let end = start.add_seconds(CHUNK)?;
            let found = self
                .rise_set(body, place, start, end, options)?
                .into_iter()
                .find(|e| e.kind == kind);
            if found.is_some() {
                return Ok(found);
            }
            start = end;
        }
        Ok(None)
    }

    /// The prediction-and-Newton path of [`Engine::next_rise_set`];
    /// `None` when it cannot be sure of the answer.
    fn next_event_fast(
        &self,
        body: Body,
        place: &Place,
        after: Time,
        kind: EventKind,
        options: &RiseSetOptions,
    ) -> Result<Option<RiseSetEvent>> {
        // Furthest the refined time may move from the prediction, and the
        // largest |cos H₀| (H₀: hour angle at rising) treated here: beyond
        // it the body is close to never rising or setting and the general
        // search is used.
        const MAX_SHIFT: f64 = 3.0 * 3600.0;
        const MAX_COS_H0: f64 = 0.9;
        let tol = 0.01;
        let x0 = after.tdb_seconds();
        if !x0.is_finite() {
            return Err(Error::NotFinite);
        }
        let at = |x: f64| self.altitude_azimuth(body, place, Time::from_tdb_seconds(x)?);
        let radius = radius_km(body);
        let h_ref = options.horizon_altitude_deg - options.horizon_refraction();
        let limb = match options.limb {
            Limb::Upper => 1.0,
            Limb::Center => 0.0,
            Limb::Lower => -1.0,
        };
        let target = |hz: &Horizontal| -> f64 {
            let sd = if radius > 0.0 {
                (radius / hz.distance_km).min(1.0).asin().to_degrees()
            } else {
                0.0
            };
            h_ref - limb * sd
        };
        let (sp, cp) = place.latitude_deg.to_radians().sin_cos();
        // Declination (radians) and cos H₀ for the event's altitude.
        let dec_of = |hz: &Horizontal| -> f64 {
            let (sa, ca) = hz.altitude_deg.to_radians().sin_cos();
            let cz = hz.azimuth_deg.to_radians().cos();
            (sp * sa + cp * ca * cz).clamp(-1.0, 1.0).asin()
        };
        let cos_h0 = |hz: &Horizontal| -> f64 {
            let (sd, cd) = dec_of(hz).sin_cos();
            (target(hz).to_radians().sin() - sp * sd) / (cp * cd)
        };
        // Rate of the hour angle, degrees per second: sidereal rate less the
        // body's motion in right ascension (only for the Newton slope).
        let ra_rate = match body {
            Body::Sun => 0.985_6,
            Body::Moon => 13.18,
            _ => 0.0,
        };
        let omega = (360.985_647 - ra_rate) / 86_400.0;

        let h_start = at(x0)?;
        let rise_set = matches!(kind, EventKind::Rise | EventKind::Set);
        let goal = match kind {
            EventKind::UpperTransit => 0.0,
            EventKind::LowerTransit => 180.0,
            EventKind::Rise | EventKind::Set => {
                let c = cos_h0(&h_start);
                if c.is_nan() || c.abs() >= MAX_COS_H0 {
                    return Ok(None);
                }
                let h0 = c.acos().to_degrees();
                if kind == EventKind::Rise { -h0 } else { h0 }
            }
        };
        let predicted = x0 + (goal - h_start.hour_angle_deg).rem_euclid(360.0) / omega;
        let mut x = predicted;
        for _ in 0..10 {
            let hz = at(x)?;
            let (f, slope) = if rise_set {
                let (sh, _) = hz.hour_angle_deg.to_radians().sin_cos();
                let cd = dec_of(&hz).cos();
                let ca = hz.altitude_deg.to_radians().cos();
                (hz.altitude_deg - target(&hz), -cp * cd * sh / ca * omega)
            } else {
                (wrap180(hz.hour_angle_deg - goal), omega)
            };
            if !(f.is_finite() && slope.is_finite() && slope.abs() > 1e-9) {
                return Ok(None);
            }
            let step = f / slope;
            if step.abs() < tol {
                // Right direction, after `after`, near the prediction, and
                // the body not close to never rising here.
                let ok = x >= x0
                    && (x - predicted).abs() <= MAX_SHIFT
                    && match kind {
                        EventKind::Rise => slope > 0.0 && cos_h0(&hz).abs() < MAX_COS_H0,
                        EventKind::Set => slope < 0.0 && cos_h0(&hz).abs() < MAX_COS_H0,
                        _ => true,
                    };
                if !ok {
                    return Ok(None);
                }
                return Ok(Some(RiseSetEvent {
                    kind,
                    time: Time::from_tdb_seconds(x)?,
                    horizontal: hz,
                }));
            }
            x -= step;
            if x.is_nan() || (x - predicted).abs() > MAX_SHIFT {
                return Ok(None);
            }
        }
        Ok(None)
    }

    /// All risings, settings and transits of `body` seen from `place`
    /// between `start` and `end`, in time order, to about 0.01 s.
    ///
    /// The function samples every 10 minutes, so two events less than 10
    /// minutes apart (a body grazing the horizon) can be missed. A body that
    /// stays up or down all day (polar day or night) has no rise or set in
    /// the window: check [`Engine::altitude_azimuth`] for which. At most 100
    /// years per call.
    pub fn rise_set(
        &self,
        body: Body,
        place: &Place,
        start: Time,
        end: Time,
        options: &RiseSetOptions,
    ) -> Result<Vec<RiseSetEvent>> {
        let body = body.canonical();
        if matches!(body, Body::Earth) {
            return Err(Error::OutOfRange("rise/set of the Earth"));
        }
        self.rise_set_generic(
            |t| self.altitude_azimuth(body, place, t),
            place.latitude_deg,
            radius_km(body),
            start,
            end,
            options,
        )
    }

    /// Risings, settings and transits of a star (as
    /// [`Engine::rise_set`]; a star has no disc, so the limb choice
    /// does not matter).
    pub fn star_rise_set(
        &self,
        star: &crate::stars::Star,
        place: &Place,
        start: Time,
        end: Time,
        options: &RiseSetOptions,
    ) -> Result<Vec<RiseSetEvent>> {
        self.rise_set_generic(
            |t| self.star_altitude_azimuth(star, place, t),
            place.latitude_deg,
            0.0,
            start,
            end,
            options,
        )
    }

    fn rise_set_generic<H>(
        &self,
        hz_at: H,
        latitude_deg: f64,
        radius: f64,
        start: Time,
        end: Time,
        options: &RiseSetOptions,
    ) -> Result<Vec<RiseSetEvent>>
    where
        H: Fn(Time) -> Result<Horizontal>,
    {
        options.check()?;
        let x0 = start.tdb_seconds();
        let x1 = end.tdb_seconds();
        if !(x0.is_finite() && x1.is_finite()) || x1 < x0 {
            return Err(Error::OutOfRange("rise_set: need start <= end"));
        }
        if x1 - x0 > MAX_SPAN {
            return Err(Error::OutOfRange(
                "rise_set: search at most 100 years at a time",
            ));
        }
        let h_ref = options.horizon_altitude_deg - options.horizon_refraction();
        let limb = match options.limb {
            Limb::Upper => 1.0,
            Limb::Center => 0.0,
            Limb::Lower => -1.0,
        };
        let at = |x: f64| -> Result<Horizontal> { hz_at(Time::from_tdb_seconds(x)?) };
        let alt_f = |hz: &Horizontal| -> f64 {
            let sd = if radius > 0.0 {
                (radius / hz.distance_km).min(1.0).asin().to_degrees()
            } else {
                0.0
            };
            hz.altitude_deg - (h_ref - limb * sd)
        };
        // Exact positions every few hours, then a 10-minute scan of a cubic
        // interpolation through them to find every crossing (as cheap as
        // arithmetic), then each event time from the exact model. Where the
        // interpolated altitude comes within GRAZE_DEG of the target, that
        // grid point is computed exactly, so grazing events (two crossings
        // under 10 minutes apart) are judged on exact values.
        const STEP: f64 = 600.0;
        const NODE: f64 = 3.0 * 3600.0;
        const GRAZE_DEG: f64 = 0.05;
        let tol = 0.01;
        let phi = latitude_deg.to_radians();
        let (sp, cp) = phi.sin_cos();
        let span = x1 - x0;
        if span <= 0.0 {
            return Ok(Vec::new());
        }
        let k = ((span / NODE).ceil() as usize).max(3);
        // Not past the end by rounding: the ephemeris may end there.
        let nodes: Vec<f64> = (0..=k)
            .map(|i| (x0 + span * i as f64 / k as f64).min(x1))
            .collect();
        let exact: Vec<Horizontal> = nodes.iter().map(|&x| at(x)).collect::<Result<_>>()?;
        // Hour angle (unwrapped, degrees), declination (radians), distance.
        let mut ha = Vec::with_capacity(nodes.len());
        let mut dec = Vec::with_capacity(nodes.len());
        let mut dist = Vec::with_capacity(nodes.len());
        for (i, h) in exact.iter().enumerate() {
            let u = if i == 0 {
                h.hour_angle_deg
            } else {
                ha[i - 1] + wrap180(h.hour_angle_deg - exact[i - 1].hour_angle_deg)
            };
            ha.push(u);
            let (sa, ca) = h.altitude_deg.to_radians().sin_cos();
            let cz = h.azimuth_deg.to_radians().cos();
            dec.push((sp * sa + cp * ca * cz).clamp(-1.0, 1.0).asin());
            dist.push(h.distance_km);
        }
        // 4-point Lagrange interpolation in the node interval holding x.
        let interp = |x: f64| -> Horizontal {
            let n = nodes.len();
            let mut i = (((x - x0) / span) * k as f64).floor() as isize - 1;
            i = i.clamp(0, n as isize - 4);
            let i = i as usize;
            let (mut h, mut d, mut r) = (0.0, 0.0, 0.0);
            for a in i..i + 4 {
                let mut w = 1.0;
                for b in i..i + 4 {
                    if a != b {
                        w *= (x - nodes[b]) / (nodes[a] - nodes[b]);
                    }
                }
                h += w * ha[a];
                d += w * dec[a];
                r += w * dist[a];
            }
            let (sd, cd) = d.sin_cos();
            let alt = (sp * sd + cp * cd * h.to_radians().cos())
                .clamp(-1.0, 1.0)
                .asin();
            Horizontal {
                altitude_deg: alt.to_degrees(),
                azimuth_deg: 0.0,
                hour_angle_deg: wrap180(h),
                distance_km: r,
            }
        };
        let mut xs = Vec::new();
        let mut x = x0;
        loop {
            xs.push(x);
            if x >= x1 {
                break;
            }
            x = (x + STEP).min(x1);
        }
        let mut samples = Vec::with_capacity(xs.len());
        for &x in &xs {
            let h = interp(x);
            samples.push(if alt_f(&h).abs() < GRAZE_DEG {
                at(x)?
            } else {
                h
            });
        }
        // An event's exact time: Newton steps on the exact model from the
        // interpolated root (derivative from the interpolation); if that
        // does not settle within the interval, bisection on the exact model.
        let refine = |g: &dyn Fn(&Horizontal) -> f64,
                      xa: f64,
                      xb: f64,
                      fa: f64,
                      fb: f64|
         -> Result<(f64, Horizontal)> {
            let xr = search::brent(|x| Ok(g(&interp(x))), xa, xb, fa, fb, tol)?;
            let mut x = xr;
            for _ in 0..5 {
                let h = match at(x) {
                    // A step past the end of the ephemeris.
                    Err(Error::NoCoverage { .. }) => break,
                    h => h?,
                };
                let f = g(&h);
                let d = (g(&interp(x + 1.0)) - g(&interp(x - 1.0))) / 2.0;
                if !(d.is_finite() && d != 0.0) {
                    break;
                }
                let step = f / d;
                if step.abs() < tol {
                    return Ok((x, h));
                }
                x -= step;
                if !(x > xa - STEP && x < xb + STEP) {
                    break;
                }
            }
            let (ea, eb) = (g(&at(xa)?), g(&at(xb)?));
            let xr = if (ea < 0.0) != (eb < 0.0) {
                search::brent(|x| Ok(g(&at(x)?)), xa, xb, ea, eb, tol)?
            } else {
                xr
            };
            Ok((xr, at(xr)?))
        };
        let mut events = Vec::new();
        for i in 1..xs.len() {
            let (a, b) = (&samples[i - 1], &samples[i]);
            // Altitude crossings.
            let (fa, fb) = (alt_f(a), alt_f(b));
            if (fa < 0.0) != (fb < 0.0) {
                let (xr, h) = refine(&alt_f, xs[i - 1], xs[i], fa, fb)?;
                let kind = if fb > fa {
                    EventKind::Rise
                } else {
                    EventKind::Set
                };
                events.push((xr, kind, h));
            }
            // Hour-angle crossings: 0° (upper) and 180° (lower). The hour
            // angle increases with time; reject the ±180° wrap.
            for (kind, shift) in [
                (EventKind::UpperTransit, 0.0),
                (EventKind::LowerTransit, 180.0),
            ] {
                let g = move |hz: &Horizontal| wrap180(hz.hour_angle_deg - shift);
                let (ga, gb) = (g(a), g(b));
                if ga < 0.0 && gb >= 0.0 && ga.abs() < 90.0 && gb.abs() < 90.0 {
                    let (xr, h) = refine(&g, xs[i - 1], xs[i], ga, gb)?;
                    events.push((xr, kind, h));
                }
            }
        }
        events.sort_by(|a, b| a.0.total_cmp(&b.0));
        events
            .into_iter()
            .map(|(x, kind, horizontal)| {
                Ok(RiseSetEvent {
                    kind,
                    time: Time::from_tdb_seconds(x)?,
                    horizontal,
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refraction_formulas_agree_and_match_meeus() {
        // Meeus ch. 16: at an apparent altitude of 0° Bennett gives ≈ 34.5′.
        let r0 = refraction_apparent_to_true(0.0, 1010.0, 10.0) * 60.0;
        assert!((r0 - 34.5).abs() < 0.1, "{r0}");
        // Round trip true → apparent → true within a few arcseconds.
        for h in [-0.5f64, 0.0, 2.0, 10.0, 45.0, 80.0] {
            let app = h + refraction_true_to_apparent(h, 1010.0, 10.0);
            let back = app - refraction_apparent_to_true(app, 1010.0, 10.0);
            assert!(
                (back - h).abs() * 3600.0 < 5.0,
                "{h}: {}",
                (back - h) * 3600.0
            );
        }
        // At the zenith refraction is ~0.
        assert!(refraction_apparent_to_true(90.0, 1010.0, 10.0).abs() * 3600.0 < 1.0);
    }

    #[test]
    fn twilight_options() {
        let o = RiseSetOptions::twilight(Twilight::Nautical);
        assert_eq!(o.horizon_altitude_deg, -12.0);
        assert_eq!(o.horizon_refraction(), 0.0);
        assert_eq!(o.limb, Limb::Center);
    }
}
