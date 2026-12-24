//! The `aeph` command-line tool: runs the real binary.

mod common;
use common::data_file;
use std::process::Command;

fn aeph(args: &[&str]) -> (bool, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_aeph"))
        .args(args)
        .env_remove("AEPH_DATA")
        .output()
        .expect("run aeph");
    (
        out.status.success(),
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[test]
fn help_and_errors() {
    let (ok, out, _) = aeph(&["help"]);
    assert!(ok && out.contains("POSITIONS") && out.contains("ECLIPSES, OCCULTATIONS"));
    for bad in [
        &["frobnicate"][..],
        &["--date", "2026-13-40"],
        &["--sid", "xyz"],
        &["--sid", "babylonian"], // ambiguous
        &["-b", "foo"],
        &["--step", "5q"],
        &["--count", "0"],
        &["--tz", "+25:00"],
        &["--at", "95,10"],
        &["--date"],
        &["--ts", "gps"],
        &["--fields", "lon,colour"],
        &["--angles", "200"],
        &["--elements", "1,2,3"],
        &["-b", "naif:x"],
    ] {
        let (ok, _, err) = aeph(bad);
        assert!(!ok, "{bad:?} should fail");
        assert!(err.starts_with("aeph: "), "{bad:?}: {err}");
    }
}

#[test]
fn ayanamsha_table_needs_no_data() {
    let (ok, out, _) = aeph(&["ayanamsha", "--date", "2026-12-15", "--csv"]);
    assert!(ok);
    let lahiri = out.lines().find(|l| l.starts_with("Lahiri,")).unwrap();
    let v: f64 = lahiri.split(',').nth(2).unwrap().parse().unwrap();
    assert!((v - 24.2361).abs() < 0.0005, "{lahiri}");
    assert_eq!(out.lines().count(), 1 + astroeph::Ayanamsha::ALL.len());
}

#[test]
fn positions_houses_eclipses_with_data() {
    let path = data_file();
    let d = ["--data", path.as_str()];
    // Sun at J2000.0: apparent longitude 280.3689°.
    let (ok, out, err) = aeph(&[&d[..], &["--jd", "2451545.0", "-b", "sun", "--csv"]].concat());
    assert!(ok, "{err}");
    let lon: f64 = out
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap()
        .parse()
        .unwrap();
    assert!((lon - 280.3689).abs() < 1e-3, "{out}");
    let place = [
        "--at",
        "27.7172,85.324",
        "--tz",
        "+05:45",
        "--date",
        "2026-12-15T06:00",
    ];
    let (ok, out, err) = aeph(
        &[
            &d[..],
            &["houses", "--sid", "lahiri", "--hsys", "whole"],
            &place[..],
        ]
        .concat(),
    );
    assert!(ok, "{err}");
    assert!(
        out.contains("Whole Sign") && out.contains("Ascendant"),
        "{out}"
    );
    let (ok, out, err) = aeph(
        &[
            &d[..],
            &["eclipses", "--date", "2026-01-01", "--days", "365"],
        ]
        .concat(),
    );
    assert!(ok, "{err}");
    assert_eq!(out.lines().count(), 4, "{out}");
    // Outside the data: a helpful message naming the DE441 file.
    let (ok, _, err) = aeph(&[&d[..], &["--date", "-3000-03-21", "-b", "sun"]].concat());
    assert!(!ok && err.contains("de441_3001bce-2002bce.aeph"), "{err}");
}

/// The first data line of `out` split at commas.
fn csv_row(out: &str, n: usize) -> Vec<String> {
    out.lines()
        .nth(n)
        .unwrap_or_default()
        .split(',')
        .map(str::to_string)
        .collect()
}

#[test]
fn events_eclipses_and_sky_with_data() {
    let path = data_file();
    let d = ["--data", path.as_str()];
    let run = |args: &[&str]| {
        let (ok, out, err) = aeph(&[&d[..], args].concat());
        assert!(ok, "{args:?}: {err}");
        out
    };
    // Equinoxes and solstices of 2026 (USNO: Mar 20 14:46, Jun 21 08:24,
    // Sep 23 00:05, Dec 21 20:50 UT).
    let out = run(&["seasons", "--date", "2026-01-01"]);
    for t in [
        "2026-03-20 14:4",
        "2026-06-21 08:2",
        "2026-09-23 00:0",
        "2026-12-21 20:5",
    ] {
        assert!(out.contains(t), "{t}: {out}");
    }
    // Mercury: three retrograde periods in 2026, six stations.
    let out = run(&["stations", "-b", "mercury", "--date", "2026-01-01"]);
    assert_eq!(out.matches("stationary").count(), 6, "{out}");
    // New Moon 2026 Dec 9 00:52 UT as a Sun–Moon conjunction.
    let out = run(&[
        "aspects",
        "-b",
        "sun,moon",
        "--angles",
        "0",
        "--date",
        "2026-12-01",
    ]);
    assert!(
        out.contains("2026-12-09 00:5") && out.contains("conjunction Moon"),
        "{out}"
    );
    // Earth at perihelion 2026 Jan 3 17 UT.
    let out = run(&["apsides", "--helio", "-b", "earth", "--date", "2026-01-01"]);
    assert!(
        out.contains("2026-01-03 17:") && out.contains("perihelion"),
        "{out}"
    );
    // Sign ingresses of the Sun: twelve in a year.
    let out = run(&["ingress", "-b", "sun", "--date", "2026-01-01", "--csv"]);
    assert_eq!(out.lines().count(), 13, "{out}");
    // Moon's nodes: two crossings and two extremes in a month.
    let out = run(&["nodes", "--date", "2026-12-01"]);
    assert_eq!(out.matches("node at").count(), 2, "{out}");

    // The 2026 August 12 total eclipse: partial (magnitude ≈ 0.999) in
    // Madrid, maximum near 18:32 UT; a central line over the Arctic.
    let out = run(&[
        "eclipses",
        "--date",
        "2026-08-01",
        "--days",
        "30",
        "--at",
        "40.4168,-3.7038",
    ]);
    assert!(
        out.contains("2026-08-12 18:3") && out.contains("solar  partial"),
        "{out}"
    );
    let out = run(&["eclipses", "--date", "2026-08-01", "--days", "30", "--path"]);
    assert!(
        out.contains("central line") && out.contains("limit:") && out.contains(" km  total"),
        "{out}"
    );
    let out = run(&["occult", "--date", "2026-01-01", "--days", "60"]);
    assert!(out.contains("Moon occults Mars"), "{out}");
    let out = run(&["transits", "--date", "2030-01-01"]);
    assert!(
        out.contains("2032-11-13") && out.contains("2039-11-07") && !out.contains("Venus"),
        "{out}"
    );
    let out = run(&[
        "transits",
        "-b",
        "venus",
        "--date",
        "2004-01-01",
        "--at",
        "27.7,85.3",
    ]);
    assert!(
        out.contains("2004-06-08") && out.contains("Sun at"),
        "{out}"
    );
    let out = run(&["pos", "--date", "2026-12-10", "--fields", "const", "--csv"]);
    assert!(out.contains(",Sun,Ophiuchus"), "{out}");
    // Known by name, but not in the built-in data.
    let (ok, _, err) = aeph(&[&d[..], &["pos", "-b", "apollo", "--date", "2026-12-10"]].concat());
    assert!(!ok && err.contains("Apollo"), "{err}");
    let out = run(&["star", "rho Aql"]);
    assert!(out.contains("Delphinus"), "{out}");

    // Young Moon from Mecca: not visible the evening after the 2026 Dec 9
    // new Moon, easily the next evening.
    let out = run(&[
        "crescent",
        "--at",
        "21.4225,39.8262",
        "--date",
        "2026-12-09",
        "-n",
        "2",
        "--csv",
    ]);
    assert_eq!(csv_row(&out, 1)[6], "F", "{out}");
    assert_eq!(csv_row(&out, 2)[6], "A", "{out}");
    // Venus 2026 (Kathmandu): no morning event before the October
    // inferior conjunction.
    let out = run(&[
        "heliacal",
        "-b",
        "venus",
        "--at",
        "27.7172,85.324",
        "--date",
        "2026-01-01",
        "--csv",
    ]);
    let morning_before_oct = out
        .lines()
        .filter(|l| l.contains("morning") && l.as_bytes()[5..7] < *b"10".as_slice())
        .count();
    assert_eq!(morning_before_oct, 0, "{out}");
    // Mars' osculating orbit: a = 1.5237 AU, e = 0.0934.
    let out = run(&["orbit", "-b", "mars", "--date", "2026-12-15", "--csv"]);
    let r = csv_row(&out, 1);
    let a: f64 = r[2].parse().unwrap();
    let e: f64 = r[3].parse().unwrap();
    assert!(
        (a - 1.5237).abs() < 0.001 && (e - 0.0934).abs() < 0.001,
        "{out}"
    );
}

#[test]
fn position_options_with_data() {
    let path = data_file();
    let d = ["--data", path.as_str()];
    let run = |args: &[&str]| {
        let (ok, out, err) = aeph(&[&d[..], args].concat());
        assert!(ok, "{args:?}: {err}");
        out
    };
    let lon = |out: &str, n: usize| -> f64 { csv_row(out, n)[2].parse().unwrap() };
    let t = ["--date", "2026-12-15T06:00", "--csv"];
    // Heliocentric Earth = geometric geocentric Sun + 180°, to aberration
    // (20″) and light-time.
    let helio = run(&[&t[..], &["--helio", "-b", "earth"]].concat());
    let geo = run(&[&t[..], &["-b", "sun"]].concat());
    let diff = (lon(&helio, 1) - lon(&geo, 1) - 180.0).rem_euclid(360.0);
    assert!(diff.min(360.0 - diff) < 0.01, "{helio}{geo}");
    // Barycentric: the Sun is within 0.01 AU of the barycentre.
    let out = run(&[&t[..], &["--bary", "-b", "sun"]].concat());
    let r: f64 = csv_row(&out, 1)[4].parse().unwrap();
    assert!(r < 0.01, "{out}");
    // Hypothetical: Cupido's circle of 41 AU around the Sun.
    let out = run(&[&t[..], &["--helio", "-b", "cupido"]].concat());
    assert_eq!(csv_row(&out, 1)[4], "41.000000000", "{out}");
    // J2000.0 TT is 64.2 s before 2000-01-01 12:00 UT.
    let out = run(&["--jd", "2451545.0", "--ts", "tt", "-b", "sun", "--csv"]);
    assert!(out.contains("2000-01-01 11:58:56 UT"), "{out}");
    // Columns: magnitude of the Sun, houses and horizon need --at.
    let out = run(&[
        &t[..],
        &[
            "-b",
            "sun",
            "--fields",
            "lon,mag,alt,house",
            "--at",
            "27.7172,85.324",
        ],
    ]
    .concat());
    assert_eq!(
        csv_row(&out, 0)[2..],
        ["longitude", "magnitude", "altitude_deg", "house"],
        "{out}"
    );
    let mag: f64 = csv_row(&out, 1)[3].parse().unwrap();
    assert!((mag + 26.75).abs() < 0.1, "{out}");
    let (ok, _, err) = aeph(&[&d[..], &["-b", "sun", "--fields", "house"]].concat());
    assert!(!ok && err.contains("needs a place"), "{err}");
    // An asteroid from mean-anomaly elements integrates and prints.
    let out = run(&[
        "--date",
        "2025-06-01",
        "-b",
        "elements",
        "--mean-elements",
        "2460600.5,2.7666,0.0796,10.588,80.25,73.29,145.0",
        "--csv",
    ]);
    assert!(out.contains(",Object,"), "{out}");
}

/// What `aeph` prints with the test data.
fn printed(args: &[&str]) -> String {
    let path = data_file();
    let (ok, out, err) = aeph(&[&["--data", path.as_str()], args].concat());
    assert!(ok, "{args:?}: {err}");
    out
}

#[test]
fn retrograde_ingress_names_the_sign_before() {
    let span = ["--date", "2024-08-01", "--days", "30"];
    let out = printed(&[&["ingress", "-b", "mercury"], &span[..]].concat());
    assert!(out.contains("enters Leo (retrograde)"), "{out}");
}

#[test]
fn angles_round_to_the_next_sign_and_to_0() {
    // 0.3″ and 0.0015″ before the equinox: 0° Aries, not 30° Pisces.
    for time in ["2026-03-20T14:45:50", "2026-03-20T14:45:57.42"] {
        let out = printed(&["-b", "sun", "--date", time]);
        assert!(out.contains(" 0°00′00″ Ari"), "{out}");
        for how in [&["--fields", "lon,sign,ra"][..], &["--csv"], &["--dec"]] {
            let out = printed(&[&["-b", "sun", "--date", time], how].concat());
            for wrong in ["360", "24h", " 30°", " 30.0"] {
                assert!(!out.contains(wrong), "{wrong}: {out}");
            }
        }
    }
}

/// The speed in the sidereal zodiac leaves out the 50″ a year (0.000038° a
/// day) of the equinox.
#[test]
fn sidereal_speed() {
    let speed = |zodiac: &[&str]| -> f64 {
        let args = ["-b", "uranus", "--date", "2026-03-15", "--csv"];
        let row = csv_row(&printed(&[&args[..], zodiac].concat()), 1);
        row[row.len() - 1].parse().unwrap()
    };
    let slower = speed(&[]) - speed(&["--sid", "lahiri"]);
    assert!((slower - 0.000_038).abs() < 1.5e-5, "{slower}");
}

/// Inside the polar circle Placidus has no cusps, but the Sun rises and
/// sets, so it has a house. Sunshine is the one system not in the list of
/// the others.
#[test]
fn polar_and_sunshine_houses() {
    let what = ["-b", "sun,rahu", "--fields", "lon,house", "--csv"];
    let place = ["--at", "69.65,18.96", "--date", "2026-03-15T12:00"];
    let row = csv_row(&printed(&[&what[..], &place].concat()), 1);
    assert_eq!(row[row.len() - 1], "9.4058", "{row:?}");
    let place = ["--at", "27.7,85.3", "--date", "2026-03-15T12:00"];
    let out = printed(&[&["houses", "--hsys", "sunshine"], &place[..]].concat());
    assert!(out.contains("Sunshine"), "{out}");
}

/// The Sun sets during the eclipse, before its maximum.
#[test]
fn eclipse_at_sunset() {
    let place = ["--at", "34.973,46.168"];
    let span = ["--date", "2136-03-25", "--days", "20"];
    let out = printed(&[&["eclipses"], &place[..], &span].concat());
    assert!(out.contains("2136-04-01 15:22:17"), "{out}");
}
