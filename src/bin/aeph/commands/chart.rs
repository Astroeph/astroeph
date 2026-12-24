//! The chart: `houses` and the `ayanamsha` table.

use super::need_place;
use crate::Res;
use crate::args::{Opts, parse_date, times};
use crate::output::{fmt_deg, fmt_sign, fmt_time, header, zodiac};
use astroeph::{Ayanamsha, Engine};

pub fn cmd_houses(eph: &Engine, o: &Opts) -> Res<()> {
    let p = need_place(o, "houses")?;
    let ts = times(o)?;
    if o.csv {
        out!(
            "time,system,{}asc,mc,armc,vertex",
            (1..=12).map(|i| format!("h{i},")).collect::<String>()
        );
    }
    for t in ts {
        let h = eph
            .houses_at(&p, t, o.hsys, zodiac(o))
            .map_err(|e| format!("houses: {e}"))?;
        if o.csv {
            let c: Vec<String> = h.cusps_deg.iter().map(|&c| fmt_deg(c, o)).collect();
            out!(
                "{},{},{},{},{},{},{}",
                fmt_time(t, o.tz_h),
                o.hsys.name(),
                c.join(","),
                fmt_deg(h.angles.ascendant_deg, o),
                fmt_deg(h.angles.mc_deg, o),
                fmt_deg(h.angles.armc_deg, o),
                fmt_deg(h.angles.vertex_deg, o)
            );
            continue;
        }
        header(o, t)?;
        out!(
            "{} houses at {:.4}, {:.4}",
            o.hsys.name(),
            p.latitude_deg,
            p.longitude_deg
        );
        for (i, c) in h.cusps_deg.iter().enumerate() {
            out!(
                "  house {:>2}  {:>16}  {}",
                i + 1,
                fmt_deg(*c, o),
                fmt_sign(*c, o)
            );
        }
        let a = &h.angles;
        out!(
            "  Ascendant {:>16}  {}",
            fmt_deg(a.ascendant_deg, o),
            fmt_sign(a.ascendant_deg, o)
        );
        out!(
            "  MC        {:>16}  {}",
            fmt_deg(a.mc_deg, o),
            fmt_sign(a.mc_deg, o)
        );
        out!(
            "  Vertex    {:>16}  {}",
            fmt_deg(a.vertex_deg, o),
            fmt_sign(a.vertex_deg, o)
        );
        out!("  ARMC      {:>16}", fmt_deg(a.armc_deg, o));
        if o.count > 1 {
            out!();
        }
    }
    Ok(())
}

pub fn cmd_ayanamsha(o: &Opts) -> Res<()> {
    let t = parse_date(o)?;
    if o.csv {
        out!("name,mean_deg,true_deg");
    } else {
        out!("{}", fmt_time(t, o.tz_h));
        out!("{:<44}{:>17}{:>17}", "ayanamsha", "mean", "true");
    }
    for a in Ayanamsha::ALL {
        let v = a.value(t).map_err(|e| e.to_string())?;
        if o.csv {
            out!("{},{:.8},{:.8}", a.name(), v.mean_deg, v.true_deg);
        } else {
            out!(
                "{:<44}{:>17}{:>17}",
                a.name(),
                fmt_deg(v.mean_deg, o),
                fmt_deg(v.true_deg, o)
            );
        }
    }
    Ok(())
}
