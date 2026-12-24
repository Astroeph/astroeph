//! Hypothetical bodies against positions printed from the Witte/Sieggrün
//! ephemerides (Niebo Gwiaździste 1937–38) and by Astro Computing Services
//! (Journal of Geocosmic Research 1975); see `src/bodies/hypothetical.rs`.

use astroeph::hypothetical::Hypothetical::{self, *};
use astroeph::{Body, Calendar, Engine, Time, TimeScale, Zodiac};

fn sign(s: usize, d: f64, m: f64) -> f64 {
    30.0 * s as f64 + d + m / 60.0
}

#[test]
fn uranian_points_match_printed_ephemerides() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let (ar, ta, ge, le, vi, li, aq, pi) = (0, 1, 2, 4, 5, 6, 10, 11);
    // (JD UT, body, printed geocentric longitude, tolerance in degrees).
    // These agree with Witte's 1959 table, which the model follows, within
    // 0.05°, except: the 1937 June 15 set (0.24°–0.43° off, all bodies the
    // same way, so an older edition), Hades 1876 (1.08°) and Poseidon 1937
    // May 22 (1.57°).
    let rows: [(f64, Hypothetical, f64, f64); 20] = [
        (2_428_700.118_055_6, Cupido, sign(vi, 5.0, 5.0), 0.45),
        (2_406_096.293_75, Cupido, sign(ge, 12.0, 40.0), 0.05),
        (2_428_700.118_055_6, Hades, sign(ar, 16.0, 1.0), 0.45),
        (2_428_676.333_333_3, Hades, sign(ar, 16.0, 5.0), 0.05),
        (2_404_454.447_916_7, Hades, sign(aq, 7.0, 53.0), 0.05),
        (2_406_474.007_638_9, Hades, sign(aq, 12.0, 27.0), 1.1),
        (2_406_096.293_75, Hades, sign(aq, 12.0, 40.0), 0.05),
        (2_428_700.118_055_6, Zeus, sign(le, 13.0, 14.0), 0.45),
        (2_428_624.5, Zeus, sign(le, 13.0, 15.0), 0.05),
        (2_428_790.5, Zeus, sign(le, 15.0, 2.0), 0.05),
        (2_406_096.293_75, Zeus, sign(ge, 25.0, 13.0), 0.05),
        (2_428_700.118_055_6, Kronos, sign(ta, 14.0, 19.0), 0.45),
        (2_428_624.5, Kronos, sign(ta, 13.0, 33.0), 0.05),
        (2_406_474.007_638_9, Kronos, sign(ar, 2.0, 13.0), 0.05),
        (2_406_096.293_75, Kronos, sign(ar, 1.0, 38.0), 0.05),
        (2_428_700.118_055_6, Vulkanus, sign(ge, 16.0, 1.0), 0.45),
        (2_406_096.293_75, Vulkanus, sign(ta, 13.0, 20.0), 0.05),
        (2_428_676.333_333_3, Poseidon, sign(li, 4.0, 37.0), 1.6),
        (2_406_096.293_75, Poseidon, sign(vi, 3.0, 21.0), 0.05),
        (2_406_096.293_75, Admetos, sign(pi, 7.0, 31.0), 0.05),
    ];
    for (jd, body, want, tol) in rows {
        let t = Time::from_jd(TimeScale::UT1, jd, 0.0).unwrap();
        let p = eph.hypothetical_position(body, t).unwrap();
        let (lon, lat, d) = (p.longitude_deg, p.latitude_deg, p.distance_au);
        let err = ((lon - want + 180.0).rem_euclid(360.0) - 180.0).abs();
        assert!(
            err < tol,
            "{} at {jd}: {lon:.3} vs {want:.3} ({err:.3}°)",
            body.name()
        );
        assert!(lat.abs() < 0.01 && d > 30.0);
    }
    // Apollon (single printed value) and Transpluto give sane results.
    let t = Time::from_jd(TimeScale::UT1, 2_406_096.293_75, 0.0).unwrap();
    let lon = eph.hypothetical_position(Apollon, t).unwrap().longitude_deg;
    assert!((lon - sign(le, 2.0, 48.0)).abs() < 0.05, "{lon}");
    let p = eph.hypothetical_position(Transpluto, t).unwrap();
    let (lon, d) = (p.longitude_deg, p.distance_au);
    assert!(lon.is_finite() && (50.0..110.0).contains(&d));
}

/// Witte's own first table, "Der Lauf des Cupido im Jahre 1923–24"
/// (*Astrologische Blätter* 5, Heft 4, July 1923, p. 213): geocentric
/// longitudes in Leo every ten days through the retrograde loop. The model
/// (fitted to the 1959 yearly table) runs a constant 2′ ahead of it; the
/// loop's shape agrees within ±2′ of that offset (the table is rounded to
/// 1′ and gives no time of day; Cupido moves up to 1.6′ a day).
#[test]
fn cupido_follows_witte_1923_loop() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    // (Gregorian date, minutes of arc in Leo)
    let rows: [(i32, u32, u32, f64, f64); 28] = [
        (1923, 6, 8, 16.0, 7.0),
        (1923, 6, 18, 16.0, 19.0),
        (1923, 6, 29, 16.0, 31.0),
        (1923, 7, 9, 16.0, 45.0),
        (1923, 7, 19, 17.0, 0.0),
        (1923, 7, 30, 17.0, 16.0),
        (1923, 8, 9, 17.0, 32.0),
        (1923, 8, 21, 17.0, 51.0),
        (1923, 8, 31, 18.0, 7.0),
        (1923, 9, 11, 18.0, 22.0),
        (1923, 9, 21, 18.0, 36.0),
        (1923, 10, 1, 18.0, 49.0),
        (1923, 10, 11, 19.0, 0.0),
        (1923, 10, 21, 19.0, 9.0),
        (1923, 10, 31, 19.0, 15.0),
        (1923, 11, 10, 19.0, 19.0),
        (1923, 11, 20, 19.0, 20.0),
        (1923, 11, 30, 19.0, 19.0),
        (1923, 12, 10, 19.0, 16.0),
        (1923, 12, 20, 19.0, 10.0),
        (1923, 12, 30, 19.0, 2.0),
        (1924, 1, 9, 18.0, 52.0),
        (1924, 1, 19, 18.0, 41.0),
        (1924, 1, 28, 18.0, 29.0),
        (1924, 2, 7, 18.0, 17.0),
        (1924, 2, 17, 18.0, 4.0),
        (1924, 2, 27, 17.0, 52.0),
        (1924, 3, 9, 17.0, 40.0),
    ];
    let diffs: Vec<f64> = rows
        .iter()
        .map(|&(y, m, d, deg, min)| {
            let t = Time::from_calendar(
                TimeScale::UT1,
                y,
                m,
                d,
                12,
                0,
                0.0,
                astroeph::Calendar::Gregorian,
            )
            .unwrap();
            let lon = eph.hypothetical_position(Cupido, t).unwrap().longitude_deg;
            (lon - sign(4, deg, min)) * 60.0
        })
        .collect();
    let mean = diffs.iter().sum::<f64>() / diffs.len() as f64;
    assert!((1.0..3.0).contains(&mean), "offset {mean:.2}′");
    for d in &diffs {
        assert!((d - mean).abs() < 2.0, "{d:.2}′ vs {mean:.2}′");
    }
}

/// The Hamburg School's yearly ephemeris, "Ephemerides of the
/// Trans-Neptunian Planets" in *Rules for Planetary Pictures* (Niggemann,
/// 1959): each body's longitude, to 1′, on the day the Sun passes it, every
/// fifth year 1880–1990. The model is fitted to these rows (see
/// `src/bodies/hypothetical.rs`); the test keeps it there.
#[test]
fn uranian_points_follow_witte_conjunction_table() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let bodies = [
        Cupido, Hades, Zeus, Kronos, Apollon, Admetos, Vulkanus, Poseidon,
    ];
    // Tolerance in minutes of arc: the table's 1′ rounding, and the slow
    // wave in Cupido's and Hades's columns that uniform motion cannot follow.
    let tol = [5.0, 3.5, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6];
    // Year, then each body's longitude in minutes of arc from 0° Aries
    // (-1: unreadable in the scan, or out of line with its neighbours).
    let rows: [(i32, [i32; 8]); 23] = [
        (1880, [4698, 19024, 5312, 249, 7555, 20386, 2712, 9369]),
        (1885, [5112, 19330, 5553, 459, 7743, 20561, 2875, 9515]),
        (1890, [5526, 19635, 5794, 669, 7931, 20736, 3039, 9660]),
        (1895, [5940, 19941, 6035, 880, 8119, 20912, 3202, 9806]),
        (1900, [6354, 20249, 6277, 1090, 8306, 21087, 3366, 9951]),
        (1905, [6767, 20553, 6518, 1300, 8494, 21263, 3529, 10097]),
        (1910, [7180, 20859, 6759, 1510, 8682, 21438, 3692, 10242]),
        (1915, [7593, 21164, 7000, 1721, 8870, 14, 3856, 10388]),
        (1920, [8006, 21472, 7241, 1931, 9057, 189, 4019, 10533]),
        (1925, [8419, 175, 7482, 2141, 9245, 364, 4183, 10679]),
        (1930, [8833, 481, 7724, 2351, 9433, 540, 4346, 10824]),
        (1935, [9247, 786, 7965, 2561, -1, 715, 4510, 10970]),
        (1940, [9661, 1091, 8206, 2771, 9808, -1, 4674, 11115]),
        (1945, [10076, 1396, 8448, 2982, 9996, 1066, 4837, 11261]),
        (1950, [10492, 1701, 8689, 3192, 10184, 1241, 5001, 11406]),
        (1955, [10907, 2006, 8930, 3403, 10372, 1417, 5164, 11552]),
        (1960, [11322, 2311, 9170, 3613, 10559, 1592, 5328, 11697]),
        (1965, [11737, 2615, 9410, 3823, 10747, 1767, 5491, 11843]),
        (1970, [12152, 2920, 9652, 4034, 10935, 1943, 5655, 11988]),
        (1975, [12567, 3226, 9894, 4245, 11122, 2119, 5818, 12134]),
        (1980, [12982, 3531, 10135, 4455, 11309, 2294, 5981, 12280]),
        (1985, [13397, 3836, 10376, 4666, 11498, 2470, 6145, 12426]),
        (1990, [13812, 4141, 10617, 4876, 11685, 2645, 6308, 12572]),
    ];
    for (year, values) in rows {
        let start =
            Time::from_calendar(TimeScale::TT, year, 1, 1, 0, 0, 0.0, Calendar::Gregorian).unwrap();
        let end = Time::from_calendar(
            TimeScale::TT,
            year + 1,
            1,
            1,
            0,
            0,
            0.0,
            Calendar::Gregorian,
        )
        .unwrap();
        for ((body, minutes), tol) in bodies.iter().zip(values).zip(tol) {
            if minutes < 0 {
                continue;
            }
            let want = f64::from(minutes) / 60.0;
            let pass = eph
                .longitude_crossings(Body::Sun, want, start, end, Zodiac::Tropical)
                .unwrap();
            let lon = eph
                .hypothetical_position(*body, pass[0].time)
                .unwrap()
                .longitude_deg;
            let err = ((lon - want + 180.0).rem_euclid(360.0) - 180.0) * 60.0;
            assert!(err.abs() < tol, "{} {year}: {err:+.1}′", body.name());
        }
    }
}
