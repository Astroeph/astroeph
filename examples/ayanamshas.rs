//! Print every built-in ayanamsha (mean and true) at a date.
//! `cargo run --example ayanamshas [year month day]`
use astroeph::{Ayanamsha, Calendar, Time, TimeScale};

fn main() -> Result<(), astroeph::Error> {
    let a: Vec<i32> = std::env::args()
        .skip(1)
        .filter_map(|x| x.parse().ok())
        .collect();
    let (y, m, d) = if a.len() == 3 {
        (a[0], a[1] as u32, a[2] as u32)
    } else {
        (2026, 12, 14)
    };
    let t = Time::from_calendar(TimeScale::TT, y, m, d, 0, 0, 0.0, Calendar::Gregorian)?;
    let dms = |x: f64| {
        let s = (x.abs() * 3600.0).round() as i64;
        format!(
            "{}{:>3}° {:02}′ {:02}″",
            if x < 0.0 { "-" } else { " " },
            s / 3600,
            s / 60 % 60,
            s % 60
        )
    };
    println!("{y}-{m:02}-{d:02} 0h TT");
    for a in Ayanamsha::ALL {
        let v = a.value(t)?;
        println!(
            "{:<30} mean {}   true {}",
            a.name(),
            dms(v.mean_deg),
            dms(v.true_deg)
        );
    }
    Ok(())
}
