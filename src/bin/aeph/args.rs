//! Command-line arguments: the help text, the options, and parsing them
//! into dates, places, bodies, ayanamshas, house systems and output fields.

use crate::Res;
use astroeph::houses::HouseSystem;
use astroeph::hypothetical::Hypothetical;
use astroeph::smallbody::OrbitalElements;
use astroeph::time::Calendar;
use astroeph::{Ayanamsha, Body, LunarPoint, Place, Time, TimeScale};

pub const HELP: &str = "\
aeph: planetary positions, houses and events from the command line

USAGE
  aeph [COMMAND] [OPTIONS]

POSITIONS
  pos          Positions of the bodies (default command)
  star NAME    A fixed star (name, \"HIP 32349\", \"alpha CMa\", ...)
  orbit        Orbital elements, nodes and apsides     (--mean: mean ones)

CHART
  houses       House cusps and angles                      (needs --at)
  ayanamsha    Every ayanamsha at the date (no data file needed)

EVENTS (search from --date for --days)
  phases       New, first-quarter, full and last-quarter Moons   [30 d]
  seasons      Equinoxes and solstices                          [365 d]
  ingress      Sign ingresses (--helio)                        [365 d]
  stations     Retrograde and direct stations                  [365 d]
  aspects      Aspects between the -b bodies (--angles)          [30 d]
  apsides      Perigee/apogee (Moon) [30 d]; --helio: perihelion and
               aphelion of the planets                          [365 d]
  nodes        Node crossings and greatest latitudes (Moon default) [30 d]

ECLIPSES, OCCULTATIONS, TRANSITS
  eclipses     Solar and lunar eclipses; with --at: as seen from there;
               --path: central line and limits of each solar eclipse [365 d]
  occult       The Moon covering planets (-b) or a star (--star); with
               --at: disappearance and reappearance there         [365 d]
  transits     Mercury and Venus in front of the Sun; with --at: as
               seen from there                                   [20 yr]

VISIBILITY (need --at)
  rise         Rise, set and meridian transits                     [1 d]
  heliacal     First/last morning and evening visibility of planets (-b)
               or a star (--star); physical model by default,
               --av DEG or --av ptolemy: arcus visionis           [365 d]
  crescent     Young-Moon visibility (Yallop and Odeh) for the evening
               after --date (--morning: old Moon); -n for more days

OTHER
  info         The data in use and the years it covers
  help         This text

TIME
  -d, --date DATE   YYYY-MM-DD, YYYY-MM-DDTHH:MM or YYYY-MM-DDTHH:MM:SS;
                    years may be negative (astronomical: 0 = 1 BCE).
                    Default: now
      --jd JD       Julian day instead of --date
      --ts SCALE    Time scale of --date / --jd: ut (default), tt, tdb
      --tz OFFSET   Time zone of --date and of times printed, e.g. +05:45
      --julian      Read --date in the Julian calendar
  -n, --count N     Repeat N times (a table)
  -s, --step STEP   Interval between rows: 30m, 6h, 1d, 7d, 1y (default 1d)
      --days N      Length of a search, in days ([defaults] above)

PLACE AND CENTRE
      --at LAT,LON[,HEIGHT_M]   Place (north and east positive). With
                    pos: topocentric positions
      --helio       pos, ingress, apsides: from the Sun's centre (geometric)
      --bary        pos: from the solar-system barycentre (geometric)

BODIES
  -b, --bodies LIST Comma list. Planets: sun, moon, mercury … pluto, earth
                    (helio/bary only). Points: rahu, ketu, meanrahu,
                    lilith, oscapogee, intlilith (interpolated).
                    Minor planets: chiron, ceres, pallas, juno, vesta,
                    pholus, eris, sedna, haumea, makemake, quaoar, orcus,
                    nessus, chariklo, eros, psyche, hygiea, astraea,
                    asteroidlilith, or asteroids (all of those). Over 450
                    more by name (apollo, sappho, toro, karma, ...) with
                    the optional asteroid file: --data FILE
                    Hypothetical: cupido, hades, zeus,
                    kronos, apollon, admetos, vulkanus, poseidon,
                    transpluto. Any body in a loaded NASA file: naif:ID
                    (`aeph info` lists the IDs in your files). Your orbit: elements.
                    Groups: planets, all. Default: Sun–Pluto, Rahu, Ketu
      --elements EPOCH,Q,E,I,NODE,PERI,TP
                    An asteroid or comet from JPL-style perihelion elements
                    (JD, AU, degrees, JD), integrated with the planets
      --mean-elements EPOCH,A,E,I,NODE,PERI,M
                    The same from mean-anomaly elements (asteroids)
      --star NAME   occult, heliacal: a star instead of planets

ZODIAC AND HOUSES
      --sid NAME    Sidereal zodiac with this ayanamsha (lahiri, lahiri-iae,
                    kp, raman, fagan, yukteshwar, true-chitra, ...;
                    `aeph ayanamsha` lists them). Default: tropical
      --hsys NAME   House system (placidus, koch, whole-sign, equal,
                    porphyry, sripati, campanus, regiomontanus, ...)

OUTPUT
      --fields LIST pos: columns to print, from
                      lon lat dist speed sign ra dec const
                      alt az house sector           (these need --at)
                      mag phase elong diam          (planets)
                    Default: lon,sign,lat,dist,speed (--eq: ra,dec,dist,speed)
      --eq          pos: right ascension / declination instead of longitude
      --angles LIST aspects: angles in degrees (default 0,60,90,120,180)
      --dec         Decimal degrees instead of degrees-minutes-seconds
      --csv         Comma-separated values

DATA
      --data FILE   An .aeph or .bsp file; repeat for several files.
                    Or set AEPH_DATA=file1:file2. Files of asteroids are
                    used together with the built-in planets. Built with the `embedded`
                    feature, no file is needed for 1850-2149.
";

/// Where positions are seen from.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Center {
    /// The Earth's centre, or the `--at` place.
    Earth,
    /// The Sun's centre.
    Sun,
    /// The solar-system barycentre.
    Barycenter,
}

/// A column of `pos`.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Field {
    Lon,
    Lat,
    Dist,
    Speed,
    Sign,
    Ra,
    Dec,
    Alt,
    Az,
    House,
    Sector,
    Mag,
    Phase,
    Elong,
    Diam,
    Constellation,
}

impl Field {
    const ALL: [(Field, &'static str); 16] = [
        (Field::Lon, "lon"),
        (Field::Lat, "lat"),
        (Field::Dist, "dist"),
        (Field::Speed, "speed"),
        (Field::Sign, "sign"),
        (Field::Ra, "ra"),
        (Field::Dec, "dec"),
        (Field::Alt, "alt"),
        (Field::Az, "az"),
        (Field::House, "house"),
        (Field::Sector, "sector"),
        (Field::Mag, "mag"),
        (Field::Phase, "phase"),
        (Field::Elong, "elong"),
        (Field::Diam, "diam"),
        (Field::Constellation, "const"),
    ];

    /// The name used in `--fields` and as the CSV column header.
    pub fn name(self) -> &'static str {
        Field::ALL
            .iter()
            .find(|(f, _)| *f == self)
            .map_or("?", |(_, n)| n)
    }
}

/// The parsed command line.
pub struct Opts {
    pub cmd: String,
    pub arg: Option<String>,
    pub date: Option<String>,
    pub jd: Option<f64>,
    pub scale: TimeScale,
    pub tz_h: f64,
    pub julian: bool,
    pub count: usize,
    pub step_s: f64,
    pub days: Option<f64>,
    pub at: Option<Place>,
    pub center: Center,
    pub bodies: Option<String>,
    pub elements: Option<OrbitalElements>,
    pub star: Option<String>,
    pub sid: Option<Ayanamsha>,
    pub hsys: HouseSystem,
    pub fields: Option<Vec<Field>>,
    pub eq: bool,
    pub angles: Option<Vec<f64>>,
    pub av: Option<String>,
    pub morning: bool,
    pub path: bool,
    pub mean: bool,
    pub dec: bool,
    pub csv: bool,
    pub data: Vec<String>,
}

pub fn parse_args(args: Vec<String>) -> Res<Opts> {
    let mut o = Opts {
        cmd: "pos".into(),
        arg: None,
        date: None,
        jd: None,
        scale: TimeScale::UT1,
        tz_h: 0.0,
        julian: false,
        count: 1,
        step_s: 86_400.0,
        days: None,
        at: None,
        center: Center::Earth,
        bodies: None,
        elements: None,
        star: None,
        sid: None,
        hsys: HouseSystem::Placidus,
        fields: None,
        eq: false,
        angles: None,
        av: None,
        morning: false,
        path: false,
        mean: false,
        dec: false,
        csv: false,
        data: Vec::new(),
    };
    let mut it = args.into_iter().peekable();
    let mut positional = Vec::new();
    while let Some(a) = it.next() {
        let mut val = |name: &str| it.next().ok_or(format!("{name} needs a value"));
        match a.as_str() {
            "-h" | "--help" => o.cmd = "help".into(),
            "-d" | "--date" => o.date = Some(val(&a)?),
            "--jd" => o.jd = Some(num(&val(&a)?, "--jd")?),
            "--ts" => o.scale = parse_scale(&val(&a)?)?,
            "--tz" => o.tz_h = parse_tz(&val(&a)?)?,
            "--julian" => o.julian = true,
            "-n" | "--count" => {
                o.count = val(&a)?
                    .parse()
                    .map_err(|_| "--count needs a whole number")?;
            }
            "-s" | "--step" => o.step_s = parse_step(&val(&a)?)?,
            "--days" => o.days = Some(num(&val(&a)?, "--days")?),
            "--at" => o.at = Some(parse_place(&val(&a)?)?),
            "--helio" => o.center = Center::Sun,
            "--bary" => o.center = Center::Barycenter,
            "-b" | "--bodies" | "--body" => o.bodies = Some(val(&a)?),
            "--elements" => o.elements = Some(parse_elements(&val(&a)?, false)?),
            "--mean-elements" => o.elements = Some(parse_elements(&val(&a)?, true)?),
            "--star" => o.star = Some(val(&a)?),
            "--sid" => o.sid = Some(parse_ayanamsha(&val(&a)?)?),
            "--hsys" => o.hsys = parse_hsys(&val(&a)?)?,
            "--fields" => o.fields = Some(parse_fields(&val(&a)?)?),
            "--eq" => o.eq = true,
            "--angles" => o.angles = Some(parse_angles(&val(&a)?)?),
            "--av" => o.av = Some(val(&a)?),
            "--morning" => o.morning = true,
            "--path" => o.path = true,
            "--mean" => o.mean = true,
            "--dec" => o.dec = true,
            "--csv" => o.csv = true,
            "--data" => o.data.push(val(&a)?),
            s if s.starts_with('-')
                && s.len() > 1
                && !s[1..].starts_with(|c: char| c.is_ascii_digit()) =>
            {
                return Err(format!("unknown option `{s}` (try `aeph help`)"));
            }
            _ => positional.push(a),
        }
    }
    let mut p = positional.into_iter();
    if let Some(c) = p.next() {
        o.cmd = c.to_ascii_lowercase();
    }
    let rest: Vec<String> = p.collect();
    if !rest.is_empty() {
        o.arg = Some(rest.join(" "));
    }
    if o.count == 0 || o.count > 100_000 {
        return Err("--count must be 1 to 100000".into());
    }
    Ok(o)
}

pub fn num(s: &str, what: &str) -> Res<f64> {
    s.trim()
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or(format!("{what}: `{s}` is not a number"))
}

/// Comma-separated numbers, exactly `n` of them.
fn numbers(s: &str, n: usize, what: &str) -> Res<Vec<f64>> {
    let v: Vec<f64> = s.split(',').map(|x| num(x, what)).collect::<Res<_>>()?;
    if v.len() != n {
        return Err(format!("{what} needs {n} comma-separated numbers"));
    }
    Ok(v)
}

pub fn parse_scale(s: &str) -> Res<TimeScale> {
    match norm(s).as_str() {
        "ut" | "ut1" | "utc" => Ok(TimeScale::UT1),
        "tt" | "et" => Ok(TimeScale::TT),
        "tdb" => Ok(TimeScale::TDB),
        _ => Err(format!("--ts: unknown time scale `{s}` (ut, tt, tdb)")),
    }
}

pub fn parse_tz(s: &str) -> Res<f64> {
    let s = s.trim();
    let (sign, rest) = match s.strip_prefix('-') {
        Some(r) => (-1.0, r),
        None => (1.0, s.strip_prefix('+').unwrap_or(s)),
    };
    let h = match rest.split_once(':') {
        Some((h, m)) => num(h, "--tz")? + num(m, "--tz")? / 60.0,
        None => num(rest, "--tz")?,
    };
    if h > 14.0 {
        return Err("--tz must be between -14:00 and +14:00".into());
    }
    Ok(sign * h)
}

pub fn parse_step(s: &str) -> Res<f64> {
    let s = s.trim();
    let (n, unit) = s.split_at(s.find(|c: char| c.is_ascii_alphabetic()).unwrap_or(s.len()));
    let n = if n.is_empty() { 1.0 } else { num(n, "--step")? };
    let mul = match unit {
        "s" => 1.0,
        "m" | "min" => 60.0,
        "h" => 3600.0,
        "" | "d" => 86_400.0,
        "w" => 7.0 * 86_400.0,
        "y" => 365.25 * 86_400.0,
        _ => return Err(format!("--step: unknown unit `{unit}` (s, m, h, d, w, y)")),
    };
    if n <= 0.0 {
        return Err("--step must be positive".into());
    }
    Ok(n * mul)
}

pub fn parse_place(s: &str) -> Res<Place> {
    let v: Vec<&str> = s.split(',').collect();
    if !(2..=3).contains(&v.len()) {
        return Err("--at needs LAT,LON or LAT,LON,HEIGHT_M".into());
    }
    let h = if v.len() == 3 {
        num(v[2], "--at")?
    } else {
        0.0
    };
    Place::new(num(v[0], "--at")?, num(v[1], "--at")?, h).map_err(|e| format!("--at: {e}"))
}

/// `--elements EPOCH,Q,E,I,NODE,PERI,TP` (perihelion) or
/// `--mean-elements EPOCH,A,E,I,NODE,PERI,M` (mean anomaly).
pub fn parse_elements(s: &str, mean_anomaly: bool) -> Res<OrbitalElements> {
    let what = if mean_anomaly {
        "--mean-elements"
    } else {
        "--elements"
    };
    let v = numbers(s, 7, what)?;
    if mean_anomaly {
        OrbitalElements::from_mean_anomaly(v[0], v[1], v[2], v[3], v[4], v[5], v[6])
            .map_err(|e| format!("{what}: {e}"))
    } else {
        Ok(OrbitalElements {
            epoch_jd: v[0],
            q_au: v[1],
            eccentricity: v[2],
            i_deg: v[3],
            node_deg: v[4],
            peri_deg: v[5],
            tp_jd: v[6],
        })
    }
}

pub fn parse_fields(s: &str) -> Res<Vec<Field>> {
    s.split(',')
        .map(|w| {
            let w = norm(w);
            Field::ALL
                .iter()
                .find(|(_, n)| *n == w)
                .map(|(f, _)| *f)
                .ok_or(format!(
                    "--fields: unknown field `{w}` (lon lat dist speed sign ra dec \
                     alt az house sector mag phase elong diam)"
                ))
        })
        .collect()
}

pub fn parse_angles(s: &str) -> Res<Vec<f64>> {
    let v: Vec<f64> = s
        .split(',')
        .map(|x| num(x, "--angles"))
        .collect::<Res<_>>()?;
    if v.iter().any(|a| !(0.0..=180.0).contains(a)) {
        return Err("--angles must be between 0 and 180".into());
    }
    Ok(v)
}

pub fn norm(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .flat_map(|c| c.to_lowercase())
        .collect()
}

pub fn parse_ayanamsha(s: &str) -> Res<Ayanamsha> {
    let alias = match norm(s).as_str() {
        "kp" | "krishnamurti" => Some(Ayanamsha::Krishnamurti),
        "iae" | "lahiriiae" => Some(Ayanamsha::LahiriIae),
        "fagan" | "faganbradley" => Some(Ayanamsha::FaganBradley),
        "raman" => Some(Ayanamsha::Raman),
        "yukteshwar" | "yukteswar" => Some(Ayanamsha::Yukteshwar),
        _ => None,
    };
    if let Some(a) = alias {
        return Ok(a);
    }
    pick(
        s,
        &Ayanamsha::ALL,
        |a| a.name(),
        "ayanamsha",
        "`aeph ayanamsha` lists them",
    )
}

pub fn parse_hsys(s: &str) -> Res<HouseSystem> {
    // The one system that needs the Sun is not in the list of the others.
    let mut all = HouseSystem::ALL.to_vec();
    all.push(HouseSystem::Sunshine);
    pick(
        s,
        &all,
        |h| h.name(),
        "house system",
        "e.g. placidus, whole-sign, koch",
    )
}

/// The item whose normalized name equals, then starts with, then contains
/// the query; an error if none or several match.
pub fn pick<T: Copy>(
    q: &str,
    all: &[T],
    name: impl Fn(&T) -> &'static str,
    what: &str,
    hint: &str,
) -> Res<T> {
    let q = norm(q);
    if q.is_empty() {
        return Err(format!("empty {what}"));
    }
    for test in [
        &(|n: &str| n == q) as &dyn Fn(&str) -> bool,
        &|n: &str| n.starts_with(&q),
        &|n: &str| n.contains(&q),
    ] {
        let hits: Vec<&T> = all.iter().filter(|x| test(&norm(name(x)))).collect();
        match hits.len() {
            0 => continue,
            1 => return Ok(*hits[0]),
            _ => {
                let names: Vec<&str> = hits.iter().map(|x| name(x)).collect();
                return Err(format!("{what} `{q}` is ambiguous: {}", names.join(", ")));
            }
        }
    }
    Err(format!("unknown {what} `{q}` ({hint})"))
}

/// What can be listed with --bodies.
#[derive(Clone, Copy, PartialEq)]
pub enum Item {
    Body(Body),
    Point(LunarPoint),
    Ketu,
    Hypothetical(Hypothetical),
    /// A body by NAIF ID, from a loaded NASA file (asteroids, moons, …).
    Naif(i32),
    /// The orbit given with `--elements` / `--mean-elements`.
    Elements,
}

pub const PLANETS: [Body; 10] = [
    Body::Sun,
    Body::Moon,
    Body::Mercury,
    Body::Venus,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

pub fn body_name(b: Body) -> &'static str {
    b.name()
}

pub fn item_name(i: Item) -> String {
    match i {
        Item::Body(b) => body_name(b).into(),
        Item::Point(LunarPoint::TrueNode) => "Rahu".into(),
        Item::Point(LunarPoint::MeanNode) => "Rahu(mean)".into(),
        Item::Point(LunarPoint::MeanApogee) => "Lilith".into(),
        Item::Point(LunarPoint::InterpolatedApogee) => "Lilith(int)".into(),
        Item::Point(_) => "Apogee".into(),
        Item::Ketu => "Ketu".into(),
        Item::Hypothetical(h) => h.name().into(),
        Item::Naif(id) => format!("NAIF {id}"),
        Item::Elements => "Object".into(),
    }
}

pub fn parse_items(list: Option<&str>) -> Res<Vec<Item>> {
    let mut default: Vec<Item> = PLANETS.iter().map(|&b| Item::Body(b)).collect();
    default.push(Item::Point(LunarPoint::TrueNode));
    default.push(Item::Ketu);
    let Some(list) = list else { return Ok(default) };
    let mut out = Vec::new();
    for w in list.split(',') {
        match norm(w).as_str() {
            "all" => {
                out.extend(default.iter().copied());
                out.push(Item::Point(LunarPoint::MeanNode));
                out.push(Item::Point(LunarPoint::MeanApogee));
            }
            "asteroids" => out.extend(Body::ASTEROIDS.iter().map(|&b| Item::Body(b))),
            "planets" => out.extend(PLANETS.iter().map(|&b| Item::Body(b))),
            "rahu" | "truenode" | "node" => out.push(Item::Point(LunarPoint::TrueNode)),
            "meanrahu" | "meannode" => out.push(Item::Point(LunarPoint::MeanNode)),
            "ketu" => out.push(Item::Ketu),
            "lilith" | "apogee" | "meanapogee" => out.push(Item::Point(LunarPoint::MeanApogee)),
            "intlilith" => out.push(Item::Point(LunarPoint::InterpolatedApogee)),
            "oscapogee" => out.push(Item::Point(LunarPoint::OsculatingApogee)),
            "elements" | "object" => out.push(Item::Elements),
            n if n.starts_with("naif") => {
                let id = n[4..]
                    .parse()
                    .map_err(|_| format!("`{w}`: use naif:ID (`aeph info` lists them)"))?;
                out.push(Item::Naif(id));
            }
            n => match Hypothetical::ALL.iter().find(|h| norm(h.name()) == n) {
                Some(&h) => out.push(Item::Hypothetical(h)),
                None => out.push(Item::Body(parse_body(n)?)),
            },
        }
    }
    Ok(out)
}

/// The planets of a `-b` list (an error for anything else), or `default`.
pub fn parse_planets(list: Option<&str>, default: &[Body]) -> Res<Vec<Body>> {
    match list {
        None => Ok(default.to_vec()),
        Some(l) => l.split(',').map(parse_body).collect(),
    }
}

pub fn parse_body(s: &str) -> Res<Body> {
    let n = norm(s);
    PLANETS
        .iter()
        .chain(&[Body::Earth])
        .chain(&Body::ASTEROIDS)
        .copied()
        .find(|&b| norm(body_name(b)) == n)
        .or_else(|| Body::named_asteroids().find(|b| norm(b.name()) == n))
        .ok_or(format!(
            "unknown body `{s}` (sun, moon, mercury … pluto, earth, chiron, ceres … \
             asteroidlilith, asteroids, rahu, ketu, meanrahu, lilith, cupido … transpluto, naif:ID, elements)"
        ))
}

pub fn parse_date(o: &Opts) -> Res<Time> {
    if let Some(jd) = o.jd {
        return Time::from_jd(o.scale, jd, 0.0).map_err(|e| format!("--jd: {e}"));
    }
    let Some(s) = &o.date else {
        return now();
    };
    let s = s.trim();
    let (d, t) = s.split_once(['T', ' ']).unwrap_or((s, "00:00"));
    let (neg, d) = match d.strip_prefix('-') {
        Some(r) => (true, r),
        None => (false, d),
    };
    let dp: Vec<&str> = d.split('-').collect();
    let tp: Vec<&str> = t.split(':').collect();
    if dp.len() != 3 || !(2..=3).contains(&tp.len()) {
        return Err(format!("--date `{s}`: use YYYY-MM-DD[THH:MM[:SS]]"));
    }
    let bad = || format!("--date `{s}` is not a valid date");
    let y: i32 = dp[0].parse().map_err(|_| bad())?;
    let y = if neg { -y } else { y };
    let mo: u32 = dp[1].parse().map_err(|_| bad())?;
    let da: u32 = dp[2].parse().map_err(|_| bad())?;
    let h: u32 = tp[0].parse().map_err(|_| bad())?;
    let mi: u32 = tp[1].parse().map_err(|_| bad())?;
    let se: f64 = if tp.len() == 3 {
        tp[2].parse().map_err(|_| bad())?
    } else {
        0.0
    };
    let cal = if o.julian {
        Calendar::Julian
    } else {
        Calendar::Gregorian
    };
    // Local clock time → UT: build it as the local time, then shift.
    let local = if o.scale == TimeScale::UT1 && y >= 1961 && !o.julian {
        Time::from_utc(y, mo, da, h, mi, se)
    } else {
        Time::from_calendar(o.scale, y, mo, da, h, mi, se, cal)
    }
    .map_err(|e| format!("--date `{s}`: {e}"))?;
    local
        .add_seconds(-o.tz_h * 3600.0)
        .map_err(|e| e.to_string())
}

#[cfg(not(target_arch = "wasm32"))]
pub fn now() -> Res<Time> {
    Time::now().map_err(|e| e.to_string())
}

#[cfg(target_arch = "wasm32")]
pub fn now() -> Res<Time> {
    Err("no clock here: give --date".into())
}

pub fn times(o: &Opts) -> Res<Vec<Time>> {
    let t0 = parse_date(o)?;
    (0..o.count)
        .map(|i| {
            t0.add_seconds(i as f64 * o.step_s)
                .map_err(|e| e.to_string())
        })
        .collect()
}

/// The search span: `--date` plus `--days` (or `default_days`).
pub fn span(o: &Opts, default_days: f64) -> Res<(Time, Time)> {
    let t0 = parse_date(o)?;
    let days = o.days.unwrap_or(default_days);
    if !(days > 0.0 && days <= 366.0 * 200.0) {
        return Err("--days must be between 0 and 73200".into());
    }
    Ok((
        t0,
        t0.add_seconds(days * 86_400.0).map_err(|e| e.to_string())?,
    ))
}
