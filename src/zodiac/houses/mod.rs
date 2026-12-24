//! Ascendant, Midheaven and house cusps.
//!
//! Everything here is spherical geometry on the celestial sphere of date:
//! true equator and equinox, true obliquity ε (IAU 2006 + IAU 2000A_R06
//! nutation) and local apparent sidereal time (the right ascension of the
//! meridian, "ARMC"). Longitudes are tropical, on the true ecliptic of date,
//! in degrees; subtract an ayanamsha ([`crate::sidereal`]) for sidereal ones,
//! or use [`crate::Engine::houses_at`].
//!
//! # Method
//!
//! Most cusps are where the ecliptic crosses a great circle. With unit
//! vectors in the equatorial frame of date — zenith `Z`, east point `E`,
//! north point of the horizon `N`, meridian point of the equator `U`,
//! ecliptic pole `K` — a great circle with normal `n` meets the ecliptic at
//! `±(n × K)`; the cusp is the one on the side named by the system. This
//! one rule gives the MC (meridian), the Ascendant (horizon, east side), the
//! Vertex (prime vertical, west side), Regiomontanus and Campanus. Systems
//! defined by time (Placidus, Koch, Alcabitius) use diurnal semi-arcs,
//! `cos SA = −tan φ tan δ`.
//!
//! # Systems and their definitions
//!
//! * **Whole Sign:** house 1 is the whole sign containing the Ascendant.
//! * **Equal:** cusps every 30° from the Ascendant. **Equal (MC):** every 30°
//!   from the MC (house 10). **Vehlow:** equal, Ascendant in the middle of
//!   house 1.
//! * **Porphyry:** the ecliptic arcs MC→ASC and ASC→IC divided in three.
//! * **Sripati:** house starts (bhava sandhi) at the midpoints of
//!   consecutive Porphyry cusps; the Porphyry cusps are the house middles
//!   (bhava madhya).
//! * **Regiomontanus:** circles through the north and south points of the
//!   horizon dividing the **celestial equator** into 30° arcs from the
//!   meridian.
//! * **Campanus:** circles through the north and south points of the
//!   horizon dividing the **prime vertical** into 30° arcs from the zenith.
//! * **Placidus:** each intermediate cusp is the ecliptic point that has
//!   covered 1/3 or 2/3 of its own diurnal (houses 11, 12) or nocturnal
//!   (houses 2, 3) semi-arc, measured in hour angle.
//! * **Koch:** the diurnal semi-arc `D` of the MC degree is divided in three
//!   in time; the cusps are the Ascendants at the sidereal times
//!   `ARMC − 2D/3, ARMC − D/3` (houses 11, 12) and `ARMC + D/3, ARMC + 2D/3`
//!   (houses 2, 3). (At `ARMC − D` the MC degree itself rises and at
//!   `ARMC + D` the IC degree rises, so the six steps run MC → ASC → IC.)
//! * **Alcabitius:** the diurnal and nocturnal semi-arcs of the Ascendant
//!   degree are divided in three in right ascension; cusps are the ecliptic
//!   points at those right ascensions.
//! * **Meridian (axial):** the equator divided into 30° arcs from the
//!   meridian, projected to the ecliptic along hour circles (equal right
//!   ascension). House 1 is then the "East point", not the Ascendant.
//! * **Morinus:** the same equator points projected along circles through
//!   the ecliptic poles (equal longitude).
//! * **Topocentric (Polich–Page):** cusps 11, 12, 2, 3 are the Ascendants at
//!   sidereal times `ARMC − 60°, ARMC − 30°, ARMC + 30°, ARMC + 60°` for
//!   pole heights `tan P = (1/3) tan φ, (2/3) tan φ, (2/3) tan φ,
//!   (1/3) tan φ`.
//!
//! * **Equal (0° Aries):** "natural" houses, house 1 = Aries, each sign a
//!   house.
//! * **Carter (poli-equatorial):** the equator divided into 30° arcs from
//!   the right ascension of the Ascendant, projected to the ecliptic along
//!   hour circles; house 1 is the Ascendant, house 10 is generally not the
//!   MC.
//! * **Krusinski–Pisa:** the great circle through the Ascendant and the
//!   zenith divided into twelve 30° arcs from the Ascendant (the zenith is
//!   the 10th point), projected to the ecliptic along hour circles; house
//!   1 is the Ascendant and house 10 the MC.
//!
//! * **Horizontal (azimuthal):** the horizon divided into 30° arcs of
//!   azimuth by vertical circles (through the zenith and nadir), starting
//!   at the east point; cusps are where those circles meet the ecliptic.
//!   House 1 is the antivertex (prime vertical, east), not the Ascendant;
//!   house 10 is the MC (in the tropics, when the MC is north of the
//!   zenith, the division runs from the north point through east).
//! * **APC (Ascendant parallel circle):** the parallel of declination
//!   through the Ascendant degree is divided into six equal parts of hour
//!   angle above the horizon and six below; the division points are
//!   projected onto the ecliptic by circles through the north and south
//!   points of the horizon. Houses 1, 4, 7, 10 are the angles; other
//!   opposite cusps are generally *not* 180° apart.
//! * **Sunshine (Makransky):** the same construction on the Sun's parallel
//!   of declination ([`sunshine_houses_from_armc`],
//!   [`crate::Engine::houses_at`]); undefined when the Sun is
//!   circumpolar.
//! * **Pullen SD (sinusoidal delta):** Porphyry-like, in ecliptic
//!   longitude. With `q` the arc MC→Ascendant, houses 10, 11, 12 are
//!   `x+n, x, x+n` and houses 7, 8, 9 are `x+3n, x+4n, x+3n` (opposite
//!   houses equal), `n = (90° − q)/4`, `x = (q − 30°)/2`. When a quadrant
//!   is narrower than 30° it is bisected with an empty middle house (and
//!   the other quadrant divided 3 : 4 : 3, the continuous limit).
//! * **Pullen SR (sinusoidal ratio):** houses 10, 11, 12 are `rx, x, rx`
//!   and houses 7, 8, 9 are `r³x, r⁴x, r³x`, `x = q/(2r + 1)`, with `r`
//!   solving `r³(2 + r)/(2r + 1) = (180° − q)/q`.
//!
//! [`gauquelin_sectors`] gives the 36 Gauquelin sectors: the diurnal and
//! nocturnal semi-arcs of each ecliptic degree divided into nine equal
//! parts of hour angle (the Placidus principle), numbered clockwise from
//! the Ascendant (sector 1 just above the eastern horizon, sector 10 from
//! the MC).
//!
//! [`Houses::house_of`] places an ecliptic longitude in its house (the
//! usual zodiacal placement: by longitude along the ecliptic, the body's
//! latitude ignored), as a fractional house number.
//!
//! Opposite cusps differ by 180° in every system except APC and Sunshine.
//! Placidus and Koch are undefined where an ecliptic point needed is
//! circumpolar (beyond about ±66° latitude); they return
//! [`Error::OutOfRange`]. There some Placidus cusps have more than one
//! solution, and the search can end on a circumpolar degree, with the same
//! error, although one exists.
//!
//! # Sources
//!
//! * Spherical trigonometry and horizon/equator/ecliptic relations:
//!   W. M. Smart, *Textbook on Spherical Astronomy*, 6th ed. (1977),
//!   ch. I–II; J. Meeus, *Astronomical Algorithms*, 2nd ed. (1998), ch. 13.
//! * Sidereal time and obliquity: IERS Conventions (2010), via
//!   [`crate::precnut`].
//! * House-system definitions as stated above, after J. Regiomontanus,
//!   *Tabulae directionum* (1467); J. Campanus (13th c.); Placidus de Titis,
//!   *Primum Mobile* (1657); W. Koch & E. Knappich (1960s); Alcabitius
//!   (10th c.); J.-B. Morin, *Astrologia Gallica* (1661); W. Polich &
//!   A. P. Nelson Page, *The Topocentric System of Houses* (1964); and
//!   Śrīpati, *Śrīpati Paddhati* (11th c.); C. E. O. Carter, *Essays on
//!   the Foundations of Astrology* (1947) (poli-equatorial); B. Krusiński
//!   (1995), "House system by Bogdan Krusinski", astrologia.pl, and M. Pisa
//!   (1994, "Amphora"); M. Gauquelin, *L'influence des astres* (1955)
//!   (sectors); G. Bates, "The Astronomy of Houses", Urania Trust (2016)
//!   (horizontal); I. de Boer, "APC Houses" (ingmardeboer.nl, 2002) and the
//!   Werkgemeenschap van Astrologen, *Sectortabellen voor het APC-systeem*
//!   (L. Knegt; P. F. van Solt, H. Cosman); B. Makransky, "The Sunshine
//!   House System", in *Intuition in Astrology* (dearbrutus.com; also
//!   *Primary Directions*, 1988); W. D. Pullen, "Sinusoidal House
//!   Systems" (astrolog.org/astrolog/astsine.htm; SD 1994, SR 2016).
//!   Summaries: R. W. Holden, *The Elements of House Division* (1977).

mod cusps;
mod system;
#[cfg(test)]
mod tests;

pub use cusps::{angles_from_armc, gauquelin_sectors, houses_from_armc, sunshine_houses_from_armc};
pub use system::HouseSystem;

use crate::{Error, Result, Time};
use core::f64::consts::{PI, TAU};
use cusps::{Sphere, add, cross, dot, houses_offset, norm360, scale, sunshine_offset};

/// The chart angles, degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Angles {
    /// Ascendant: ecliptic point rising on the eastern horizon.
    pub ascendant_deg: f64,
    /// Midheaven: ecliptic point on the upper meridian.
    pub mc_deg: f64,
    /// Right ascension of the meridian (local apparent sidereal time).
    pub armc_deg: f64,
    /// Vertex: ecliptic point on the prime vertical, west side.
    pub vertex_deg: f64,
    /// East point (equatorial ascendant): ecliptic point with right
    /// ascension ARMC + 90°.
    pub east_point_deg: f64,
}

/// Cusps and angles.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Houses {
    /// Start of houses 1–12 (`cusps[0]` is house 1), degrees in `[0, 360)`.
    pub cusps_deg: [f64; 12],
    /// The angles (same zodiac as the cusps).
    pub angles: Angles,
    /// True obliquity of the ecliptic used, degrees.
    pub obliquity_deg: f64,
}

/// How fast the cusps and angles move (the Ascendant goes round once a day,
/// so about 360° per day on average).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HouseSpeeds {
    /// Houses 1–12, degrees per day. Zero for whole signs, which jump
    /// instead of moving.
    pub cusps_deg_day: [f64; 12],
    /// The angles.
    pub angles: AngleSpeeds,
}

/// How fast the [`Angles`] move, degrees per day.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleSpeeds {
    /// Ascendant.
    pub ascendant_deg_day: f64,
    /// Midheaven.
    pub mc_deg_day: f64,
    /// Sidereal time: 360.9856° per day.
    pub armc_deg_day: f64,
    /// Vertex.
    pub vertex_deg_day: f64,
    /// East point.
    pub east_point_deg_day: f64,
}

impl crate::Engine {
    /// House cusps and angles for a place and time, in the zodiac asked
    /// for (sidereal: minus the true ayanamsha, with whole signs taken in
    /// the sidereal zodiac).
    pub fn houses_at(
        &self,
        place: &crate::Place,
        t: Time,
        system: HouseSystem,
        zodiac: crate::Zodiac,
    ) -> Result<Houses> {
        let st = self.sidereal_time(t, place.longitude_deg)?;
        let (armc, lat, eps) = (st.armc_deg, place.latitude_deg, st.obliquity_deg);
        let offset = match zodiac {
            crate::Zodiac::Tropical => 0.0,
            crate::Zodiac::Sidereal(a) => a.value(t)?.true_deg,
        };
        if system != HouseSystem::Sunshine {
            return houses_offset(armc, lat, eps, system, offset);
        }
        let sun = self.sight(
            crate::Body::Sun,
            crate::Body::Earth,
            t,
            crate::Correction::Apparent,
        )?;
        let v = crate::frames::FrameRotation::new(crate::frames::Frame::TrueEquatorOfDate, t)
            .apply(&sun)
            .position;
        let dec = (v[2] / dot(v, v).sqrt()).asin().to_degrees();
        sunshine_offset(armc, lat, eps, dec, offset)
    }

    /// How fast the cusps and angles of [`Engine::houses_at`](crate::Engine::houses_at)
    /// move, degrees per day.
    pub fn house_speeds_at(
        &self,
        place: &crate::Place,
        t: Time,
        system: HouseSystem,
        zodiac: crate::Zodiac,
    ) -> Result<HouseSpeeds> {
        speeds(t, system, |t| self.houses_at(place, t, system, zodiac))
    }

    /// Gauquelin sector of a body for an observer at `t`, as a fractional
    /// number in `[1, 37)`: its position in its own diurnal arc (sectors
    /// 1–18, from rising through upper culmination to setting) or nocturnal
    /// arc (19–36, from setting through lower culmination to rising), each
    /// arc divided into 18 equal parts of hour angle. Uses the body's
    /// apparent topocentric right ascension and declination of date (with
    /// its ecliptic latitude, unlike [`gauquelin_sectors`]); refraction is
    /// ignored. Error if the body is circumpolar.
    pub fn gauquelin_sector(
        &self,
        body: crate::Body,
        place: &crate::Place,
        t: Time,
    ) -> Result<f64> {
        let st = self.sight_at(body, place, t, crate::Correction::Apparent)?;
        let v = crate::frames::FrameRotation::new(crate::frames::Frame::TrueEquatorOfDate, t)
            .apply(&st)
            .position;
        let r = dot(v, v).sqrt();
        let dec = (v[2] / r).asin();
        let ra = v[1].atan2(v[0]);
        let armc = self.sidereal_time(t, place.longitude_deg)?.armc_deg;
        let h = (armc.to_radians() - ra).rem_euclid(TAU); // west of meridian
        let sa = Sphere::semi_arc(place.latitude_deg.to_radians(), dec).ok_or(
            Error::OutOfRange("Gauquelin sector: the body is circumpolar"),
        )?;
        let na = PI - sa;
        // Hour angle measured from rising (H = −SA), westward.
        let from_rise = (h + sa).rem_euclid(TAU);
        let sector = if from_rise < 2.0 * sa {
            1.0 + 18.0 * from_rise / (2.0 * sa)
        } else {
            19.0 + 18.0 * (from_rise - 2.0 * sa) / (2.0 * na)
        };
        Ok(sector.clamp(1.0, 37.0 - 1e-12))
    }
}

impl crate::Engine {
    /// House position of a body for an observer at `t`, as a fractional
    /// house number in `[1, 13)`, using the body's **actual** apparent
    /// topocentric position (its ecliptic latitude included):
    ///
    /// * Placidus: the fraction of its own diurnal or nocturnal semi-arc
    ///   (hour angle), as the Placidus cusps divide the semi-arcs of
    ///   ecliptic degrees;
    /// * Regiomontanus / Campanus: the position circle through the north
    ///   and south points of the horizon and the body, where it meets the
    ///   equator / prime vertical, in 30° steps from the meridian / zenith;
    /// * every other system: zodiacal placement of the apparent longitude
    ///   among that system's cusps ([`Houses::house_of`]).
    ///
    /// Refraction is ignored. Placidus fails for circumpolar bodies.
    pub fn house_position(
        &self,
        body: crate::Body,
        place: &crate::Place,
        t: Time,
        system: HouseSystem,
    ) -> Result<f64> {
        let st = self.sight_at(body, place, t, crate::Correction::Apparent)?;
        match system {
            HouseSystem::Placidus => {
                let s = self.gauquelin_sector(body, place, t)?;
                // Gauquelin sector 1 (rising) = cusp 1, 10 (MC) = cusp 10;
                // houses run the other way, three sectors per house.
                Ok(wrap_house(13.0 - (s - 1.0) / 3.0))
            }
            HouseSystem::Regiomontanus | HouseSystem::Campanus => {
                let turn = self.sidereal_time(t, place.longitude_deg)?;
                let sp = Sphere::new(
                    turn.armc_deg.to_radians(),
                    place.latitude_deg.to_radians(),
                    turn.obliquity_deg.to_radians(),
                );
                let v =
                    crate::frames::FrameRotation::new(crate::frames::Frame::TrueEquatorOfDate, t)
                        .apply(&st)
                        .position;
                let r = dot(v, v).sqrt();
                let b = scale(v, 1.0 / r);
                let n = cross(sp.n, b);
                if dot(n, n) < 1e-24 {
                    return Err(Error::OutOfRange(
                        "house position: the body is at the north or south point",
                    ));
                }
                // Reference circle: equator (pole P) or prime vertical
                // (pole N); zero point U (meridian) or Z (zenith).
                let (pole, zero) = if system == HouseSystem::Regiomontanus {
                    ([0.0, 0.0, 1.0], sp.u)
                } else {
                    (sp.n, sp.z)
                };
                let mut d = cross(n, pole);
                let side = add(b, scale(sp.n, -dot(b, sp.n)));
                if dot(d, side) < 0.0 {
                    d = scale(d, -1.0);
                }
                let theta = dot(d, sp.e).atan2(dot(d, zero)).to_degrees();
                Ok(wrap_house(10.0 + theta / 30.0))
            }
            _ => {
                let h = self.houses_at(place, t, system, crate::Zodiac::Tropical)?;
                let lon =
                    crate::frames::FrameRotation::new(crate::frames::Frame::TrueEclipticOfDate, t)
                        .apply(&st)
                        .spherical()
                        .longitude_deg;
                h.house_of(lon)
            }
        }
    }
}

fn wrap_house(h: f64) -> f64 {
    let x = (h - 1.0).rem_euclid(12.0) + 1.0;
    if x >= 13.0 { 1.0 } else { x }
}

impl Houses {
    /// The house containing ecliptic longitude `lon_deg` (same zodiac as
    /// the cusps), as a fractional house number in `[1, 13)`: `4.5` is
    /// halfway through house 4. Placement is by longitude between
    /// consecutive cusps (zodiacal placement). Error where the cusps are
    /// not in zodiacal order, which happens in some systems (Koch,
    /// Topocentric, Regiomontanus, Campanus, APC) near and inside the polar
    /// circles: use [`Engine::house_position`](crate::Engine::house_position).
    pub fn house_of(&self, lon_deg: f64) -> Result<f64> {
        if !lon_deg.is_finite() {
            return Err(Error::NotFinite);
        }
        let around: f64 = (0..12)
            .map(|i| norm360(self.cusps_deg[(i + 1) % 12] - self.cusps_deg[i]))
            .sum();
        if (around - 360.0).abs() > 1e-6 {
            return Err(Error::OutOfRange("cusps not in zodiacal order"));
        }
        for i in 0..12 {
            let a = self.cusps_deg[i];
            let width = norm360(self.cusps_deg[(i + 1) % 12] - a);
            let off = norm360(lon_deg - a);
            if width > 0.0 && off < width {
                return Ok(1.0 + i as f64 + off / width);
            }
        }
        Err(Error::OutOfRange("degenerate cusps"))
    }
}

fn speeds(
    t: Time,
    system: HouseSystem,
    chart: impl Fn(Time) -> Result<Houses>,
) -> Result<HouseSpeeds> {
    const STEP: f64 = 10.0;
    let a = chart(t.add_seconds(-STEP)?)?;
    let b = chart(t.add_seconds(STEP)?)?;
    let rate = |x1: f64, x0: f64| crate::coords::angle_difference(x1, x0) * 86_400.0 / (2.0 * STEP);
    let mut cusps = [0.0; 12];
    if system != HouseSystem::WholeSign {
        for (i, c) in cusps.iter_mut().enumerate() {
            *c = rate(b.cusps_deg[i], a.cusps_deg[i]);
        }
    }
    Ok(HouseSpeeds {
        cusps_deg_day: cusps,
        angles: AngleSpeeds {
            ascendant_deg_day: rate(b.angles.ascendant_deg, a.angles.ascendant_deg),
            mc_deg_day: rate(b.angles.mc_deg, a.angles.mc_deg),
            armc_deg_day: rate(b.angles.armc_deg, a.angles.armc_deg),
            vertex_deg_day: rate(b.angles.vertex_deg, a.angles.vertex_deg),
            east_point_deg_day: rate(b.angles.east_point_deg, a.angles.east_point_deg),
        },
    })
}
