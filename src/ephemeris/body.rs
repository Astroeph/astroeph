use crate::error::plain_name;
use crate::generated::asteroid_table::ASTEROIDS;
use crate::hypothetical::Hypothetical;
use crate::{Error, Result};

/// A solar-system body: the Sun, Moon and planets of the JPL planetary
/// ephemerides, 19 minor planets, the Moon's nodes and Lilith, and
/// the hypothetical planets of Uranian astrology.
///
/// Each body maps to NAIF integer IDs (NAIF, *NAIF Integer ID codes*
/// Required Reading). Where a kernel has the planet's centre (e.g. 199
/// Mercury, 399 Earth) it is used. DE440/DE441 contain centres only for
/// Mercury, Venus, Earth and Moon; for Mars–Pluto they give the
/// **barycenters** of the planets with their moons. For Jupiter, Saturn and
/// Pluto, which differ from them by up to 0.1″ as seen from the Earth, the
/// library adds the offset itself (within 0.0001″ in 1750–2200); for Mars,
/// Uranus and Neptune the barycenter is used, at most 0.004″ away. Orbital
/// elements are always those of the barycenter.
///
/// For a barycenter itself use its ID, e.g. `Body::Naif(5)` for Jupiter's.
///
/// Chiron and the asteroids are in the built-in data (1850–2149); with other
/// files, also load a JPL Horizons SPK file of them.
///
/// Over 450 more asteroids have a name here but no variant of their own:
/// `"Apollo".parse::<Body>()` gives `Body::Naif(20_001_862)`, and
/// [`Body::name`] gives the name back. They need the optional asteroid file
/// or an SPK file, added with
/// [`Engine::add_file`](crate::Engine::add_file); see
/// [`Body::named_asteroids`].
///
/// The nodes, Lilith and the hypothetical planets are **points, not
/// objects**: they work with
/// [`Engine::position`](crate::Engine::position),
/// [`Engine::longitude`](crate::Engine::longitude) (and their plurals) and
/// the longitude searches (ingresses, stations, aspects, returns), and give
/// an error elsewhere. Ketu, the south node, is the node plus 180°.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Body {
    /// The Sun (NAIF 10).
    Sun,
    /// The Moon (NAIF 301).
    Moon,
    /// Mercury (199, else barycenter 1).
    Mercury,
    /// Venus (299, else barycenter 2).
    Venus,
    /// Earth (399).
    Earth,
    /// Mars (499, else Mars system barycenter 4).
    Mars,
    /// Jupiter (599; its centre).
    Jupiter,
    /// Saturn (699; its centre).
    Saturn,
    /// Uranus (799, else Uranus system barycenter 7).
    Uranus,
    /// Neptune (899, else Neptune system barycenter 8).
    Neptune,
    /// Pluto (999; its centre).
    Pluto,
    /// Earth–Moon barycenter (3).
    EarthMoonBarycenter,
    /// Solar System barycenter (0), the origin of the ephemeris.
    SolarSystemBarycenter,
    /// Chiron (minor planet 2060).
    Chiron,
    /// Ceres (minor planet 1).
    Ceres,
    /// Pallas (minor planet 2).
    Pallas,
    /// Juno (minor planet 3).
    Juno,
    /// Vesta (minor planet 4).
    Vesta,
    /// Pholus (minor planet 5145).
    Pholus,
    /// Eris (minor planet 136199).
    Eris,
    /// Sedna (minor planet 90377).
    Sedna,
    /// Haumea (minor planet 136108).
    Haumea,
    /// Makemake (minor planet 136472).
    Makemake,
    /// Quaoar (minor planet 50000).
    Quaoar,
    /// Orcus (minor planet 90482).
    Orcus,
    /// Nessus (minor planet 7066).
    Nessus,
    /// Chariklo (minor planet 10199).
    Chariklo,
    /// Eros (minor planet 433).
    Eros,
    /// Psyche (minor planet 16).
    Psyche,
    /// Hygiea (minor planet 10).
    Hygiea,
    /// Astraea (minor planet 5).
    Astraea,
    /// The asteroid Lilith (minor planet 1181); not [`Body::Lilith`], the
    /// Moon's apogee.
    AsteroidLilith,
    /// The Moon's true (osculating) ascending node: Rahu.
    TrueNode,
    /// The Moon's mean ascending node: mean Rahu.
    MeanNode,
    /// The Moon's mean apogee: Lilith, the Black Moon.
    Lilith,
    /// The Moon's osculating apogee ("true" Lilith), which swings up to 30°
    /// around the mean one.
    TrueLilith,
    /// The Moon's apogee interpolated between its actual passages, up to
    /// about 5° from the mean one ("interpolated" or "natural" Lilith).
    /// Needs data for about six and a half months on each side.
    InterpolatedLilith,
    /// Hypothetical: Cupido (Hamburg School).
    Cupido,
    /// Hypothetical: Hades (Hamburg School).
    Hades,
    /// Hypothetical: Zeus (Hamburg School).
    Zeus,
    /// Hypothetical: Kronos (Hamburg School).
    Kronos,
    /// Hypothetical: Apollon (Hamburg School).
    Apollon,
    /// Hypothetical: Admetos (Hamburg School).
    Admetos,
    /// Hypothetical: Vulkanus (Hamburg School).
    Vulkanus,
    /// Hypothetical: Poseidon (Hamburg School).
    Poseidon,
    /// Hypothetical: Transpluto (Sevin 1946).
    Transpluto,
    /// Any other body or point, by NAIF ID (e.g. an asteroid in a small-body kernel).
    Naif(i32),
}

/// An asteroid's ID is its number plus this, in JPL's files since 2021 …
const NEW_IDS: i32 = 20_000_000;
/// … and in older ones.
const OLD_IDS: i32 = 2_000_000;

/// The number of the asteroid with this NAIF ID.
fn asteroid_number(id: i32) -> Option<i32> {
    [NEW_IDS, OLD_IDS]
        .map(|first| id.wrapping_sub(first))
        .into_iter()
        .find(|n| (1..1_000_000).contains(n))
}

/// [`Body::code`] of the first point that has no NAIF ID.
const FIRST_POINT_CODE: i32 = 2_000_000_001;

impl Body {
    /// The minor planets of the built-in data.
    pub const ASTEROIDS: [Body; 19] = [
        Body::Chiron,
        Body::Ceres,
        Body::Pallas,
        Body::Juno,
        Body::Vesta,
        Body::Pholus,
        Body::Eris,
        Body::Sedna,
        Body::Haumea,
        Body::Makemake,
        Body::Quaoar,
        Body::Orcus,
        Body::Nessus,
        Body::Chariklo,
        Body::Eros,
        Body::Psyche,
        Body::Hygiea,
        Body::Astraea,
        Body::AsteroidLilith,
    ];

    /// The asteroids that have a name but no variant, in the order of their
    /// numbers (the number is [`Body::code`] − 20,000,000): the largest ones
    /// and others often asked for. Their data are in the optional asteroid
    /// file, not in the built-in data.
    pub fn named_asteroids() -> impl ExactSizeIterator<Item = Body> {
        ASTEROIDS.iter().map(|a| Body::Naif(NEW_IDS + a.0))
    }

    /// `(number, name, H, G, diameter in km or 0)` of one of
    /// [`Body::named_asteroids`].
    pub(crate) fn asteroid(self) -> Option<&'static (i32, &'static str, f64, f64, f64)> {
        let Body::Naif(id) = self else {
            return None;
        };
        let n = asteroid_number(id)?;
        let i = ASTEROIDS.binary_search_by_key(&n, |a| a.0).ok()?;
        ASTEROIDS.get(i)
    }

    /// The hypothetical planets of Uranian astrology (see
    /// [`hypothetical`](crate::hypothetical)).
    pub const HYPOTHETICAL: [Body; 9] = [
        Body::Cupido,
        Body::Hades,
        Body::Zeus,
        Body::Kronos,
        Body::Apollon,
        Body::Admetos,
        Body::Vulkanus,
        Body::Poseidon,
        Body::Transpluto,
    ];

    /// The bodies of every planetary ephemeris, in the usual order (see
    /// also [`Body::ASTEROIDS`]).
    pub const ALL: [Body; 13] = [
        Body::Sun,
        Body::Moon,
        Body::Mercury,
        Body::Venus,
        Body::Earth,
        Body::Mars,
        Body::Jupiter,
        Body::Saturn,
        Body::Uranus,
        Body::Neptune,
        Body::Pluto,
        Body::EarthMoonBarycenter,
        Body::SolarSystemBarycenter,
    ];

    /// NAIF IDs to try, in order of preference.
    pub(crate) fn naif_candidates(self) -> ([i32; 2], usize) {
        match self {
            Body::Sun => ([10, 0], 1),
            Body::Moon => ([301, 0], 1),
            Body::Mercury => ([199, 1], 2),
            Body::Venus => ([299, 2], 2),
            Body::Earth => ([399, 0], 1),
            Body::Mars => ([499, 4], 2),
            Body::Jupiter => ([599, 5], 2),
            Body::Saturn => ([699, 6], 2),
            Body::Uranus => ([799, 7], 2),
            Body::Neptune => ([899, 8], 2),
            Body::Pluto => ([999, 9], 2),
            Body::EarthMoonBarycenter => ([3, 0], 1),
            Body::SolarSystemBarycenter => ([0, 0], 1),
            // Horizons' IDs since 2021, then the older ones.
            Body::Chiron => ([20_002_060, 2_002_060], 2),
            Body::Ceres => ([20_000_001, 2_000_001], 2),
            Body::Pallas => ([20_000_002, 2_000_002], 2),
            Body::Juno => ([20_000_003, 2_000_003], 2),
            Body::Vesta => ([20_000_004, 2_000_004], 2),
            Body::Pholus => ([20_005_145, 2_005_145], 2),
            Body::Eris => ([20_136_199, 2_136_199], 2),
            Body::Sedna => ([20_090_377, 2_090_377], 2),
            Body::Haumea => ([20_136_108, 2_136_108], 2),
            Body::Makemake => ([20_136_472, 2_136_472], 2),
            Body::Quaoar => ([20_050_000, 2_050_000], 2),
            Body::Orcus => ([20_090_482, 2_090_482], 2),
            Body::Nessus => ([20_007_066, 2_007_066], 2),
            Body::Chariklo => ([20_010_199, 2_010_199], 2),
            Body::Eros => ([20_000_433, 2_000_433], 2),
            Body::Psyche => ([20_000_016, 2_000_016], 2),
            Body::Hygiea => ([20_000_010, 2_000_010], 2),
            Body::Astraea => ([20_000_005, 2_000_005], 2),
            Body::AsteroidLilith => ([20_001_181, 2_001_181], 2),
            // An asteroid may be in a file under its other ID.
            Body::Naif(id) => match asteroid_number(id) {
                Some(n) if id > NEW_IDS => ([id, OLD_IDS + n], 2),
                Some(n) => ([id, NEW_IDS + n], 2),
                None => ([id, 0], 1),
            },
            // Points without a place in the data files.
            _ => ([0, 0], 0),
        }
    }

    /// The named body for a [`Body::Naif`] that has one (`Naif(301)` is the
    /// Moon); any other body unchanged. Functions that treat some bodies
    /// specially call this first.
    pub(crate) fn canonical(self) -> Body {
        let Body::Naif(id) = self else {
            return self;
        };
        let has_id = |b: &&Body| {
            let (ids, _) = b.naif_candidates();
            ids[0] == id || (Body::ASTEROIDS.contains(b) && ids[1] == id)
        };
        Body::ALL
            .iter()
            .chain(&Body::ASTEROIDS)
            .find(has_id)
            .copied()
            .unwrap_or(self)
    }

    /// A number for this body that never changes between versions, for other
    /// languages and for storage: its NAIF ID (the Sun 10, the Moon 301,
    /// Mars 499, …; asteroids in Horizons' numbering, Ceres 20000001), or
    /// 2000000001 and up for the nodes, Lilith and the hypothetical planets.
    pub fn code(self) -> i32 {
        match Body::POINTS.iter().position(|&b| b == self) {
            Some(i) => FIRST_POINT_CODE + i as i32,
            None => self.naif_candidates().0[0],
        }
    }

    /// The body with this [`Body::code`]; a NAIF ID without a name gives
    /// [`Body::Naif`]. `None` for an unused number among the points.
    pub fn from_code(code: i32) -> Option<Body> {
        if code >= FIRST_POINT_CODE {
            return Body::POINTS
                .get((code - FIRST_POINT_CODE) as usize)
                .copied();
        }
        Some(Body::Naif(code).canonical())
    }

    /// The bodies without a NAIF ID. Their codes are their places in this
    /// list, so new ones go at the end.
    const POINTS: [Body; 14] = [
        Body::TrueNode,
        Body::MeanNode,
        Body::Lilith,
        Body::TrueLilith,
        Body::InterpolatedLilith,
        Body::Cupido,
        Body::Hades,
        Body::Zeus,
        Body::Kronos,
        Body::Apollon,
        Body::Admetos,
        Body::Vulkanus,
        Body::Poseidon,
        Body::Transpluto,
    ];

    /// The lunar point this is, for the nodes and Lilith.
    pub(crate) fn lunar_point(self) -> Option<crate::LunarPoint> {
        Some(match self {
            Body::TrueNode => crate::LunarPoint::TrueNode,
            Body::MeanNode => crate::LunarPoint::MeanNode,
            Body::Lilith => crate::LunarPoint::MeanApogee,
            Body::TrueLilith => crate::LunarPoint::OsculatingApogee,
            Body::InterpolatedLilith => crate::LunarPoint::InterpolatedApogee,
            _ => return None,
        })
    }

    /// The hypothetical planet this is, if it is one.
    pub(crate) fn hypothetical(self) -> Option<Hypothetical> {
        Body::HYPOTHETICAL
            .iter()
            .position(|&b| b == self)
            .map(|i| Hypothetical::ALL[i])
    }

    /// English name, e.g. `"Mars"`. For [`Body::Naif`] the name of the body
    /// or asteroid with that ID, or `"unknown"`; `Display` prints the ID instead.
    pub fn name(&self) -> &'static str {
        match self {
            Body::Sun => "Sun",
            Body::Moon => "Moon",
            Body::Mercury => "Mercury",
            Body::Venus => "Venus",
            Body::Earth => "Earth",
            Body::Mars => "Mars",
            Body::Jupiter => "Jupiter",
            Body::Saturn => "Saturn",
            Body::Uranus => "Uranus",
            Body::Neptune => "Neptune",
            Body::Pluto => "Pluto",
            Body::EarthMoonBarycenter => "Earth-Moon barycenter",
            Body::SolarSystemBarycenter => "Solar System barycenter",
            Body::Chiron => "Chiron",
            Body::Ceres => "Ceres",
            Body::Pallas => "Pallas",
            Body::Juno => "Juno",
            Body::Vesta => "Vesta",
            Body::TrueNode => "True Node",
            Body::MeanNode => "Mean Node",
            Body::Lilith => "Lilith",
            Body::TrueLilith => "True Lilith",
            Body::InterpolatedLilith => "Interpolated Lilith",
            Body::Pholus => "Pholus",
            Body::Eris => "Eris",
            Body::Sedna => "Sedna",
            Body::Haumea => "Haumea",
            Body::Makemake => "Makemake",
            Body::Quaoar => "Quaoar",
            Body::Orcus => "Orcus",
            Body::Nessus => "Nessus",
            Body::Chariklo => "Chariklo",
            Body::Eros => "Eros",
            Body::Psyche => "Psyche",
            Body::Hygiea => "Hygiea",
            Body::Astraea => "Astraea",
            Body::AsteroidLilith => "Asteroid Lilith",
            Body::Cupido => "Cupido",
            Body::Hades => "Hades",
            Body::Zeus => "Zeus",
            Body::Kronos => "Kronos",
            Body::Apollon => "Apollon",
            Body::Admetos => "Admetos",
            Body::Vulkanus => "Vulkanus",
            Body::Poseidon => "Poseidon",
            Body::Transpluto => "Transpluto",
            Body::Naif(_) => match self.canonical() {
                other @ Body::Naif(_) => other.asteroid().map_or("unknown", |a| a.1),
                named => named.name(),
            },
        }
    }
}

impl core::fmt::Display for Body {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Body::Naif(id) if self.name() == "unknown" => write!(f, "NAIF {id}"),
            _ => f.pad(self.name()),
        }
    }
}

/// Reads the [`Body::name`] or the Rust name of a body, ignoring case,
/// spaces and punctuation.
impl core::str::FromStr for Body {
    type Err = Error;

    fn from_str(s: &str) -> Result<Body> {
        let wanted = plain_name(s);
        Body::ALL
            .into_iter()
            .chain(Body::ASTEROIDS)
            .chain(Body::POINTS)
            .find(|x| plain_name(x.name()) == wanted || plain_name(&format!("{x:?}")) == wanted)
            .or_else(|| Body::named_asteroids().find(|x| plain_name(x.name()) == wanted))
            .ok_or_else(|| Error::UnknownName(s.into()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_never_change() {
        let naif = [10, 301, 199, 299, 399, 499, 599, 699, 799, 899, 999, 3, 0];
        assert_eq!(Body::ALL.map(Body::code), naif);
        let asteroids = [
            20_002_060, 20_000_001, 20_000_002, 20_000_003, 20_000_004, 20_005_145, 20_136_199,
            20_090_377, 20_136_108, 20_136_472, 20_050_000, 20_090_482, 20_007_066, 20_010_199,
            20_000_433, 20_000_016, 20_000_010, 20_000_005, 20_001_181,
        ];
        assert_eq!(Body::ASTEROIDS.map(Body::code), asteroids);
        assert_eq!(Body::TrueNode.code(), 2_000_000_001);
        assert_eq!(Body::InterpolatedLilith.code(), 2_000_000_005);
        assert_eq!(Body::Cupido.code(), 2_000_000_006);
        assert_eq!(Body::Transpluto.code(), 2_000_000_014);
        assert_eq!(Body::from_code(-31), Some(Body::Naif(-31)));
        assert_eq!(Body::from_code(2_000_000_015), None);
        assert_eq!(Body::from_code(i32::MAX), None);
    }

    #[test]
    fn asteroids_by_name() {
        assert!(Body::named_asteroids().len() > 450);
        let mut names = std::collections::HashSet::new();
        for b in Body::named_asteroids() {
            assert!(names.insert(plain_name(b.name())), "{b} twice");
            assert_eq!(b.name().parse(), Ok(b));
            assert_eq!(Body::from_code(b.code()), Some(b));
            assert_eq!(b.canonical(), b);
        }
        assert!(ASTEROIDS.is_sorted_by(|a, b| a.0 < b.0));
        assert_eq!("apollo".parse(), Ok(Body::Naif(20_001_862)));
        // The older ID of the same asteroid.
        assert_eq!(Body::Naif(2_001_862).name(), "Apollo");
        assert_eq!(Body::Naif(20_001_862).to_string(), "Apollo");
        assert_eq!(Body::Naif(20_999_999).name(), "unknown");
    }

    #[test]
    fn codes_and_names_round_trip() {
        for b in Body::ALL
            .into_iter()
            .chain(Body::ASTEROIDS)
            .chain(Body::POINTS)
        {
            assert_eq!(Body::from_code(b.code()), Some(b));
            assert_eq!(b.name().parse(), Ok(b));
        }
        assert_eq!("truenode".parse(), Ok(Body::TrueNode));
        // The Black Moon and the asteroid of the same name.
        assert_eq!("lilith".parse(), Ok(Body::Lilith));
        assert_eq!("asteroidlilith".parse(), Ok(Body::AsteroidLilith));
        assert_eq!("x".parse::<Body>(), Err(Error::UnknownName("x".into())));
    }
}
