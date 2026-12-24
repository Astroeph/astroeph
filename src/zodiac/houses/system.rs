//! The house systems and their names and codes.

use crate::error::plain_name;
use crate::{Error, Result};

/// A house system. See the module documentation for each definition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum HouseSystem {
    /// Whole-sign houses.
    WholeSign,
    /// Equal houses from the Ascendant.
    Equal,
    /// Equal houses from the MC.
    EqualMc,
    /// Equal houses with the Ascendant in the middle of house 1.
    Vehlow,
    /// Porphyry (trisected quadrants).
    Porphyry,
    /// Sripati (midpoints of Porphyry cusps).
    Sripati,
    /// Placidus (time-trisected semi-arcs of each degree).
    Placidus,
    /// Koch (birthplace system).
    Koch,
    /// Regiomontanus (equator divided).
    Regiomontanus,
    /// Campanus (prime vertical divided).
    Campanus,
    /// Alcabitius (semi-arc of the Ascendant divided).
    Alcabitius,
    /// Meridian / axial (equator projected along hour circles).
    Meridian,
    /// Morinus (equator projected along ecliptic meridians).
    Morinus,
    /// Topocentric (Polich–Page).
    Topocentric,
    /// Equal houses from 0° Aries (natural houses).
    EqualAries,
    /// Carter's poli-equatorial houses.
    Carter,
    /// Krusinski–Pisa (circle through Ascendant and zenith).
    Krusinski,
    /// Horizontal / azimuthal (horizon divided by vertical circles).
    Horizontal,
    /// APC: Ascendant parallel circle (Knegt).
    Apc,
    /// Pullen sinusoidal delta.
    PullenSd,
    /// Pullen sinusoidal ratio.
    PullenSr,
    /// Sunshine (Makransky). It needs the Sun, so it works with
    /// [`Engine::houses_at`](crate::Engine::houses_at) only, and is not in
    /// [`HouseSystem::ALL`].
    Sunshine,
}

impl HouseSystem {
    /// Every house system that needs only the time and place (all but
    /// [`HouseSystem::Sunshine`]).
    pub const ALL: [HouseSystem; 21] = [
        HouseSystem::WholeSign,
        HouseSystem::Equal,
        HouseSystem::EqualMc,
        HouseSystem::Vehlow,
        HouseSystem::Porphyry,
        HouseSystem::Sripati,
        HouseSystem::Placidus,
        HouseSystem::Koch,
        HouseSystem::Regiomontanus,
        HouseSystem::Campanus,
        HouseSystem::Alcabitius,
        HouseSystem::Meridian,
        HouseSystem::Morinus,
        HouseSystem::Topocentric,
        HouseSystem::EqualAries,
        HouseSystem::Carter,
        HouseSystem::Krusinski,
        HouseSystem::Horizontal,
        HouseSystem::Apc,
        HouseSystem::PullenSd,
        HouseSystem::PullenSr,
    ];

    /// A number for this system that never changes between versions, for
    /// other languages and for storage.
    pub fn code(self) -> i32 {
        match self {
            HouseSystem::WholeSign => 1,
            HouseSystem::Equal => 2,
            HouseSystem::EqualMc => 3,
            HouseSystem::Vehlow => 4,
            HouseSystem::Porphyry => 5,
            HouseSystem::Sripati => 6,
            HouseSystem::Placidus => 7,
            HouseSystem::Koch => 8,
            HouseSystem::Regiomontanus => 9,
            HouseSystem::Campanus => 10,
            HouseSystem::Alcabitius => 11,
            HouseSystem::Meridian => 12,
            HouseSystem::Morinus => 13,
            HouseSystem::Topocentric => 14,
            HouseSystem::EqualAries => 15,
            HouseSystem::Carter => 16,
            HouseSystem::Krusinski => 17,
            HouseSystem::Horizontal => 18,
            HouseSystem::Apc => 19,
            HouseSystem::PullenSd => 20,
            HouseSystem::PullenSr => 21,
            HouseSystem::Sunshine => 22,
        }
    }

    /// The system with this [`HouseSystem::code`].
    pub fn from_code(code: i32) -> Option<HouseSystem> {
        HouseSystem::ALL
            .into_iter()
            .chain([HouseSystem::Sunshine])
            .find(|s| s.code() == code)
    }

    /// A short English name.
    pub fn name(&self) -> &'static str {
        match self {
            HouseSystem::WholeSign => "Whole Sign",
            HouseSystem::Equal => "Equal",
            HouseSystem::EqualMc => "Equal (MC)",
            HouseSystem::Vehlow => "Vehlow",
            HouseSystem::Porphyry => "Porphyry",
            HouseSystem::Sripati => "Sripati",
            HouseSystem::Placidus => "Placidus",
            HouseSystem::Koch => "Koch",
            HouseSystem::Regiomontanus => "Regiomontanus",
            HouseSystem::Campanus => "Campanus",
            HouseSystem::Alcabitius => "Alcabitius",
            HouseSystem::Meridian => "Meridian",
            HouseSystem::Morinus => "Morinus",
            HouseSystem::Topocentric => "Topocentric",
            HouseSystem::EqualAries => "Equal (0 Aries)",
            HouseSystem::Carter => "Carter poli-equatorial",
            HouseSystem::Krusinski => "Krusinski-Pisa",
            HouseSystem::Horizontal => "Horizontal",
            HouseSystem::Apc => "APC",
            HouseSystem::PullenSd => "Pullen SD (sinusoidal delta)",
            HouseSystem::PullenSr => "Pullen SR (sinusoidal ratio)",
            HouseSystem::Sunshine => "Sunshine (Makransky)",
        }
    }
}

/// Reads the [`HouseSystem::name`] or the Rust name of a system, ignoring case,
/// spaces and punctuation.
impl core::str::FromStr for HouseSystem {
    type Err = Error;

    fn from_str(s: &str) -> Result<HouseSystem> {
        let wanted = plain_name(s);
        HouseSystem::ALL
            .into_iter()
            .chain([HouseSystem::Sunshine])
            .find(|x| plain_name(x.name()) == wanted || plain_name(&format!("{x:?}")) == wanted)
            .ok_or_else(|| Error::UnknownName(s.into()))
    }
}
