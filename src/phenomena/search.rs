//! Root finding and event search on a time axis.
//!
//! [`brent`] finds where a continuous function changes sign inside a bracket
//! (R. P. Brent, *Algorithms for Minimization without Derivatives*,
//! Prentice-Hall 1973, ch. 4: inverse quadratic interpolation and secant
//! steps safeguarded by bisection; guaranteed to converge). [`crossings`]
//! samples a function on a grid and refines every sign change with it.
//! The scan used by the event searches also follows a function that moves
//! too fast for the grid and finds two crossings hidden between two samples.

use crate::{Error, Result, Time};

const DAY: f64 = 86_400.0;

/// A root of `f` in `[a, b]`, given `fa = f(a)` and `fb = f(b)` of opposite
/// signs (or one of them zero), to within `tol` in `x`.
pub fn brent<F>(mut f: F, a: f64, b: f64, fa: f64, fb: f64, tol: f64) -> Result<f64>
where
    F: FnMut(f64) -> Result<f64>,
{
    if !(a.is_finite() && b.is_finite() && fa.is_finite() && fb.is_finite() && tol > 0.0) {
        return Err(Error::NotFinite);
    }
    if fa == 0.0 {
        return Ok(a);
    }
    if fb == 0.0 {
        return Ok(b);
    }
    if (fa > 0.0) == (fb > 0.0) {
        return Err(Error::OutOfRange(
            "brent: the bracket does not contain a sign change",
        ));
    }
    let (mut a, mut b, mut fa, mut fb) = (a, b, fa, fb);
    // b: best estimate; a: previous b; c: point with f of opposite sign to b.
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    for _ in 0..200 {
        if (fb > 0.0) == (fc > 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let m = 0.5 * (c - b);
        if m.abs() <= tol1 || fb == 0.0 {
            return Ok(b);
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            // Interpolation: secant if a == c, else inverse quadratic.
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {
                let qa = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * m * qa * (qa - r) - (b - a) * (r - 1.0));
                q = (qa - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * m * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        } else {
            d = m;
            e = m;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol1 { d } else { tol1.copysign(m) };
        fb = f(b)?;
    }
    Err(Error::NoConvergence)
}

/// Every place in `[start, end]` where `f` changes sign, found by sampling
/// every `step` and refining with [`brent`] to `tol`. Returns `(x, rising)`
/// pairs, `rising` meaning `f` goes from negative to positive. Sign changes
/// closer together than `step` can be missed.
///
/// `valid(fa, fb)` can reject a sign change (for example a jump of an angle
/// through ±180°, which is not a root).
pub fn crossings<F, V>(
    mut f: F,
    start: f64,
    end: f64,
    step: f64,
    tol: f64,
    mut valid: V,
) -> Result<Vec<(f64, bool)>>
where
    F: FnMut(f64) -> Result<f64>,
    V: FnMut(f64, f64) -> bool,
{
    if !(start.is_finite() && end.is_finite() && step > 0.0) || end < start {
        return Err(Error::OutOfRange(
            "crossings: need start <= end and step > 0",
        ));
    }
    let mut out = Vec::new();
    let mut x0 = start;
    let mut f0 = f(x0)?;
    while x0 < end {
        let x1 = (x0 + step).min(end);
        if x1 <= x0 {
            return Err(Error::OutOfRange("crossings: step too small"));
        }
        let f1 = f(x1)?;
        let changes = (f0 < 0.0 && f1 >= 0.0) || (f0 >= 0.0 && f1 < 0.0);
        if changes && valid(f0, f1) {
            let x = brent(&mut f, x0, x1, f0, f1, tol)?;
            out.push((x, f1 > f0));
        }
        x0 = x1;
        f0 = f1;
    }
    Ok(out)
}

/// Samples closer together than this are not split further, s.
const SMALLEST_STEP: f64 = 1e-3;

/// Most samples added between two regular ones. No built-in body needs more
/// than 3 in 1850–2149; without an end, a series used millions of years
/// outside its range could take minutes.
const MOST_SPLITS: u32 = 200;

/// The levels a [`Scan`] looks for in the values of a function.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Levels {
    /// The value 0 of a plain number.
    Zero,
    /// `offset` plus every multiple of `spacing`, of an angle in degrees
    /// (`spacing` divides 360).
    Angle { spacing: f64, offset: f64 },
}

impl Levels {
    /// How far `v` is above the nearest level.
    fn above(self, v: f64) -> f64 {
        match self {
            Levels::Zero => v,
            Levels::Angle { spacing, offset } => {
                (v - offset + 0.5 * spacing).rem_euclid(spacing) - 0.5 * spacing
            }
        }
    }

    /// The change from `a` to `b`, the short way round for an angle.
    fn change(self, a: f64, b: f64) -> f64 {
        match self {
            Levels::Zero => b - a,
            Levels::Angle { .. } => (b - a + 180.0).rem_euclid(360.0) - 180.0,
        }
    }

    /// Whether `s`, from [`Levels::above`], is too far from a level to be on
    /// its way through it (an angle wraps halfway between two levels).
    fn far(self, s: f64) -> bool {
        match self {
            Levels::Zero => false,
            Levels::Angle { spacing, .. } => s.abs() > 0.25 * spacing,
        }
    }
}

/// A passage through a level.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    /// When.
    pub x: f64,
    /// `true` if the function grows through the level.
    pub rising: bool,
    /// The level.
    pub level: f64,
}

/// Finds the passages of a smooth function through some [`Levels`], from
/// samples given to it in time order.
///
/// Two samples between which the function moves by more than `limit` get
/// more samples between them. A sign change between two samples is refined
/// with [`brent`]. A turning point between two samples on the same side of a
/// level can hide two passages; it is looked for only where the bend of the
/// function (its second difference over the neighbouring samples, with a
/// wide margin) can reach the level, so it costs nothing elsewhere.
#[derive(Debug, Clone)]
pub(crate) struct Scan {
    levels: Levels,
    limit: f64,
    tol: f64,
    /// The last three samples, `(x, value)`, newest last.
    last: [Option<(f64, f64)>; 3],
    /// Samples added since the last regular one.
    splits: u32,
    found: Vec<Crossing>,
}

impl Scan {
    pub(crate) fn new(levels: Levels, limit: f64, tol: f64) -> Scan {
        Scan {
            levels,
            limit,
            tol,
            last: [None; 3],
            splits: 0,
            found: Vec::new(),
        }
    }

    /// The next sample: `v` = `f(x)`.
    pub(crate) fn push<F>(&mut self, f: &mut F, x: f64, v: f64) -> Result<()>
    where
        F: FnMut(f64) -> Result<f64>,
    {
        self.splits = 0;
        self.push_split(f, x, v)
    }

    /// [`Scan::push`] for regular and added samples.
    fn push_split<F>(&mut self, f: &mut F, x: f64, v: f64) -> Result<()>
    where
        F: FnMut(f64) -> Result<f64>,
    {
        while let Some((xa, va)) = self.last[2] {
            let (dx, dv) = (x - xa, self.levels.change(va, v));
            if dv.abs() <= self.limit || dx <= SMALLEST_STEP {
                break;
            }
            let middle = xa + 0.5 * dx;
            // Far from J2000 the times themselves are coarser than that.
            if middle <= xa || middle >= x {
                break;
            }
            self.splits += 1;
            if self.splits > MOST_SPLITS {
                return Err(Error::OutOfRange("too far away in time to search"));
            }
            let vm = f(middle)?;
            self.push_split(f, middle, vm)?;
        }
        self.look(f, Some((x, v)))?;
        self.last = [self.last[1], self.last[2], Some((x, v))];
        Ok(())
    }

    /// The passages found, in time order, after the last sample.
    pub(crate) fn finish<F>(mut self, f: &mut F) -> Result<Vec<Crossing>>
    where
        F: FnMut(f64) -> Result<f64>,
    {
        self.look(f, None)?;
        Ok(self.found)
    }

    /// Looks between the last two samples; `next` is the one after them.
    fn look<F>(&mut self, f: &mut F, next: Option<(f64, f64)>) -> Result<()>
    where
        F: FnMut(f64) -> Result<f64>,
    {
        let [before, Some((xa, va)), Some((xb, vb))] = self.last else {
            return Ok(());
        };
        let levels = self.levels;
        let (sa, sb) = (levels.above(va), levels.above(vb));
        if levels.far(sa) || levels.far(sb) {
            return Ok(());
        }
        let level = va - sa;
        if (sa < 0.0) != (sb < 0.0) {
            return self.refine(f, level, (xa, sa), (xb, sb));
        }
        // On the same side: a turning point must reach the level.
        let (h, change) = (xb - xa, levels.change(va, vb).abs());
        let nearer = sa.abs().min(sb.abs());
        let bend = |p: (f64, f64), q: (f64, f64), r: (f64, f64)| -> f64 {
            let (a, b) = (levels.change(p.1, q.1), levels.change(q.1, r.1));
            ((b / (r.0 - q.0) - a / (q.0 - p.0)) / (0.5 * (r.0 - p.0)) * h * h).abs()
        };
        let bend = match (before, next) {
            (None, None) => self.limit,
            (p, n) => p
                .map_or(0.0, |p| bend(p, (xa, va), (xb, vb)))
                .max(n.map_or(0.0, |n| bend((xa, va), (xb, vb), n))),
        };
        // A parabola turns between the samples only if its change is at most
        // half its second difference, and reaches at most an eighth of that
        // beyond the nearer one: four times as much is allowed here.
        if change > 2.0 * bend || nearer >= 0.5 * bend {
            return Ok(());
        }
        let Some((xm, sm)) = self.beyond(f, (xa, sa), (xb, sb))? else {
            return Ok(());
        };
        self.refine(f, level, (xa, sa), (xm, sm))?;
        self.refine(f, level, (xm, sm), (xb, sb))
    }

    /// The passage between two samples `(x, height above the level)` on
    /// either side of the level.
    fn refine<F>(&mut self, f: &mut F, level: f64, a: (f64, f64), b: (f64, f64)) -> Result<()>
    where
        F: FnMut(f64) -> Result<f64>,
    {
        let levels = self.levels;
        let x = brent(|x| Ok(levels.above(f(x)?)), a.0, b.0, a.1, b.1, self.tol)?;
        self.found.push(Crossing {
            x,
            rising: b.1 > a.1,
            level,
        });
        Ok(())
    }

    /// A point `(x, height above the level)` between two samples on the same
    /// side of a level where the function is on the other side, if it turns
    /// back in between and gets there: golden-section search, stopped at the
    /// first such point.
    fn beyond<F>(&self, f: &mut F, a: (f64, f64), b: (f64, f64)) -> Result<Option<(f64, f64)>>
    where
        F: FnMut(f64) -> Result<f64>,
    {
        const NUDGE: f64 = 1.0;
        let ((mut xa, sa), (mut xb, sb)) = (a, b);
        if xb - xa < 4.0 * NUDGE {
            return Ok(None);
        }
        let below = sa < 0.0;
        // Distance from the level, negative beyond it.
        let mut left = |x: f64| -> Result<(f64, f64)> {
            let s = self.levels.above(f(x)?);
            Ok((s, if below { -s } else { s }))
        };
        // The function must head for the level from both ends.
        for (x, s) in [(xa + NUDGE, sa), (xb - NUDGE, sb)] {
            let (at, distance) = left(x)?;
            if (at < 0.0) != below {
                return Ok(Some((x, at)));
            }
            if distance >= s.abs() {
                return Ok(None);
            }
        }
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let (mut c, mut d) = (xb - g * (xb - xa), xa + g * (xb - xa));
        let (mut fc, mut fd) = (left(c)?, left(d)?);
        loop {
            for (x, (s, _)) in [(c, fc), (d, fd)] {
                if (s < 0.0) != below {
                    return Ok(Some((x, s)));
                }
            }
            if xb - xa < NUDGE {
                return Ok(None);
            }
            if fc.1 < fd.1 {
                (xb, d, fd) = (d, c, fc);
                c = xb - g * (xb - xa);
                fc = left(c)?;
            } else {
                (xa, c, fc) = (c, d, fd);
                d = xa + g * (xb - xa);
                fd = left(d)?;
            }
        }
    }
}

/// Samples `f` every `step` in `[start, end]` for a [`Scan`].
pub(crate) fn scan<F>(
    mut f: F,
    start: f64,
    end: f64,
    step: f64,
    levels: Levels,
    limit: f64,
    tol: f64,
) -> Result<Vec<Crossing>>
where
    F: FnMut(f64) -> Result<f64>,
{
    let mut scan = Scan::new(levels, limit, tol);
    for_steps(start, end, step, |x| {
        let v = f(x)?;
        scan.push(&mut f, x, v)
    })?;
    scan.finish(&mut f)
}

/// Calls `visit` at `start`, then every `step`, then at `end`.
pub(crate) fn for_steps<F>(start: f64, end: f64, step: f64, mut visit: F) -> Result<()>
where
    F: FnMut(f64) -> Result<()>,
{
    let mut x = start;
    visit(x)?;
    while x < end {
        let next = (x + step).min(end);
        if next <= x {
            return Err(Error::OutOfRange("search step too small"));
        }
        x = next;
        visit(x)?;
    }
    Ok(())
}

/// `x + pad` (`pad` may be negative), or, if the ephemeris data end between
/// the two, the last point they hold, to a minute. `probe` computes
/// something at a time and fails where the data do not reach. An error if
/// they do not hold `x` itself.
///
/// Searches look a little beyond the time span asked for; this keeps a span
/// that the data hold from failing because of that.
pub(crate) fn reach<F>(mut probe: F, x: f64, pad: f64) -> Result<f64>
where
    F: FnMut(f64) -> Result<()>,
{
    let mut held = |x: f64| match probe(x) {
        Ok(()) => Ok(true),
        Err(Error::NoCoverage { .. }) => Ok(false),
        Err(e) => Err(e),
    };
    // A second to spare, for rounding and for slopes taken around a point.
    if held(x + pad + pad.signum())? {
        return Ok(x + pad);
    }
    let (mut inside, mut outside) = (0.0, pad);
    while (outside - inside).abs() > 60.0 {
        let middle = 0.5 * (inside + outside);
        if held(x + middle)? {
            inside = middle;
        } else {
            outside = middle;
        }
    }
    let x1 = x + inside - inside.signum() * inside.abs().min(1.0);
    probe(x)?;
    Ok(x1)
}

/// Where a function is least.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Minimum {
    At(f64),
    /// It still falls at this time, where the ephemeris data end.
    Beyond(f64),
}

/// `found`, a minimum of `f` looked for within `half` of `x`; if that needed
/// more than the ephemeris holds, the minimum in the part that it does.
pub(crate) fn minimum_held<F>(found: Result<f64>, mut f: F, x: f64, half: f64) -> Result<Minimum>
where
    F: FnMut(f64) -> Result<f64>,
{
    match found {
        Err(Error::NoCoverage { .. }) => {}
        found => return Ok(Minimum::At(found?)),
    }
    let mut probe = |x: f64| f(x).map(|_| ());
    let a = reach(&mut probe, x, -half)?;
    let b = reach(&mut probe, x, half)?;
    if a > x - half && f(a)? < f(a + 1.0)? {
        return Ok(Minimum::Beyond(a));
    }
    if b < x + half && f(b)? < f(b - 1.0)? {
        return Ok(Minimum::Beyond(b));
    }
    Ok(Minimum::At(minimize(f, a, b)?))
}

/// [`reach`] for a [`Time`].
pub(crate) fn reach_time<F>(probe: F, t: Time, pad: f64) -> Result<Time>
where
    F: FnMut(f64) -> Result<()>,
{
    let x = t.tdb_seconds();
    let x1 = reach(probe, x, pad)?;
    if x1 == x + pad {
        t.add_seconds(pad)
    } else if x1 == x {
        Ok(t)
    } else {
        Time::from_tdb_seconds(x1)
    }
}

/// Minimum of a smooth function with a single minimum in `[a, b]` near
/// `guess` (such as a squared Moon–shadow distance): secant steps on its
/// central-difference slope, to 1 ms. Falls back to [`minimize`] if the
/// steps leave `[a, b]`, stall, or settle on a maximum.
pub(crate) fn minimize_smooth<F: FnMut(f64) -> Result<f64>>(
    mut f: F,
    a: f64,
    b: f64,
    guess: f64,
) -> Result<f64> {
    let mut slope = |x: f64| -> Result<f64> { Ok(f(x + 0.5)? - f(x - 0.5)?) };
    let (mut x0, mut x1) = (guess, guess + 600.0);
    let (mut d0, mut d1) = (slope(x0)?, slope(x1)?);
    for _ in 0..12 {
        if d1 == d0 {
            break;
        }
        let x2 = x1 - d1 * (x1 - x0) / (d1 - d0);
        if !(a..=b).contains(&x2) {
            break;
        }
        if (x2 - x1).abs() < 1e-3 {
            // A minimum: the slope rises through zero.
            if (d1 - d0) / (x1 - x0) > 0.0 {
                return Ok(x2);
            }
            break;
        }
        (x0, d0) = (x1, d1);
        x1 = x2;
        d1 = slope(x1)?;
    }
    minimize(f, a, b)
}

/// Minimum of a unimodal function on `[a, b]` (golden-section search
/// followed by a root of the central-difference derivative), to ~1 ms.
pub(crate) fn minimize<F: FnMut(f64) -> Result<f64>>(
    mut f: F,
    mut a: f64,
    mut b: f64,
) -> Result<f64> {
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (f(c)?, f(d)?);
    while b - a > 60.0 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = f(c)?;
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = f(d)?;
        }
    }
    let mut df = |x: f64| -> Result<f64> { Ok(f(x + 0.5)? - f(x - 0.5)?) };
    let (da, db) = (df(a)?, df(b)?);
    if da < 0.0 && db > 0.0 {
        brent(df, a, b, da, db, 1e-3)
    } else {
        Ok(0.5 * (a + b))
    }
}

/// Root of `f` in the 0.4 day before `x` (`f(x) < 0`, `f` rising backwards).
pub(crate) fn root_before<F: FnMut(f64) -> Result<f64>>(mut f: F, x: f64) -> Result<f64> {
    if let Some(r) = secant_contact(&mut f, x, -1.0)? {
        return Ok(r);
    }
    let (fa, fb) = (f(x - 0.4 * DAY)?, f(x)?);
    if !(fa > 0.0 && fb < 0.0) {
        return Err(Error::OutOfRange("eclipse contact not bracketed"));
    }
    brent(f, x - 0.4 * DAY, x, fa, fb, 1e-3)
}

pub(crate) fn root_after<F: FnMut(f64) -> Result<f64>>(mut f: F, x: f64) -> Result<f64> {
    if let Some(r) = secant_contact(&mut f, x, 1.0)? {
        return Ok(r);
    }
    let (fa, fb) = (f(x)?, f(x + 0.4 * DAY)?);
    if !(fa < 0.0 && fb > 0.0) {
        return Err(Error::OutOfRange("eclipse contact not bracketed"));
    }
    brent(f, x, x + 0.4 * DAY, fa, fb, 1e-3)
}

/// A contact on one side (`dir` = ±1) of greatest eclipse `x`: there the
/// contact function only grows away from `x`, smoothly and convexly (a
/// hyperbola in time), so secant steps from points 2 h and 1 h out converge
/// to its single root in a few steps. `None` (the caller then brackets and
/// searches) if a step leaves the 0.4-day half-window or does not settle.
fn secant_contact<F: FnMut(f64) -> Result<f64>>(
    f: &mut F,
    x: f64,
    dir: f64,
) -> Result<Option<f64>> {
    let inside = |t: f64| (t - x) * dir > 0.0 && (t - x) * dir < 0.4 * DAY;
    let (mut x0, mut x1) = (x + dir * 7200.0, x + dir * 3600.0);
    let (mut f0, mut f1) = (f(x0)?, f(x1)?);
    for _ in 0..12 {
        if f1 == f0 {
            return Ok(None);
        }
        let x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
        if !inside(x2) {
            return Ok(None);
        }
        if (x2 - x1).abs() < 1e-3 {
            return Ok(Some(x2));
        }
        (x0, f0) = (x1, f1);
        x1 = x2;
        f1 = f(x1)?;
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn brent_finds_simple_roots() {
        let r = brent(|x| Ok(x * x - 2.0), 0.0, 2.0, -2.0, 2.0, 1e-14).unwrap();
        assert!((r - 2f64.sqrt()).abs() < 1e-13);
        let r = brent(
            |x: f64| Ok(x.cos() - x),
            0.0,
            1.0,
            1.0,
            1f64.cos() - 1.0,
            1e-14,
        )
        .unwrap();
        assert!((r - 0.739_085_133_215_160_6).abs() < 1e-13);
        // A step function: must still converge (by bisection) to the jump.
        let r = brent(
            |x| Ok(if x < 0.3 { -1.0 } else { 1.0 }),
            0.0,
            1.0,
            -1.0,
            1.0,
            1e-12,
        )
        .unwrap();
        assert!((r - 0.3).abs() < 1e-11);
        assert!(brent(Ok, 1.0, 2.0, 1.0, 2.0, 1e-9).is_err());
    }

    #[test]
    fn crossings_of_a_sine() {
        let c = crossings(|x: f64| Ok(x.sin()), 0.5, 10.0, 0.1, 1e-12, |_, _| true).unwrap();
        assert_eq!(c.len(), 3);
        assert!((c[0].0 - core::f64::consts::PI).abs() < 1e-11 && !c[0].1);
        assert!((c[1].0 - 2.0 * core::f64::consts::PI).abs() < 1e-11 && c[1].1);
        assert!((c[2].0 - 3.0 * core::f64::consts::PI).abs() < 1e-11 && !c[2].1);
    }

    /// Ways through multiples of 30° of `f`, sampled every day for 40 days.
    fn ways<F: FnMut(f64) -> Result<f64>>(f: F) -> Vec<(f64, bool, f64)> {
        let levels = Levels::Angle {
            spacing: 30.0,
            offset: 0.0,
        };
        scan(f, 0.0, 40.0 * DAY, DAY, levels, 7.5, 1e-3)
            .unwrap()
            .iter()
            .map(|c| (c.x / DAY, c.rising, c.level.round().rem_euclid(360.0)))
            .collect()
    }

    /// An asteroid passing the Earth: 178° back in days, most of it at 415°
    /// a day.
    #[test]
    fn scan_follows_a_fast_angle() {
        let half = 178.0 / core::f64::consts::PI / 415.0;
        let f = |x: f64| {
            let turned = ((x / DAY - 20.3) / half).atan().to_degrees() * 178.0 / 180.0;
            Ok((275.0 - turned).rem_euclid(360.0))
        };
        let found = ways(f);
        let levels: Vec<f64> = found.iter().map(|c| c.2).collect();
        assert_eq!(
            levels,
            [360.0, 330.0, 300.0, 270.0, 240.0, 210.0].map(|l| l % 360.0)
        );
        assert!(found.iter().all(|c| !c.1));
        // The middle, 275°, is at 20.3 days; 270° comes minutes later.
        assert!((found[3].0 - 20.3).abs() < 0.02, "{found:?}");
    }

    /// A turning point just past a level, between two samples: found in the
    /// first step, the last one and any other; one just short of it is not.
    /// Found by fuzzing: millions of years away the splitting never ended.
    #[test]
    fn scan_gives_up_on_a_function_it_cannot_follow() {
        let noise = |x: f64| Ok(if x.to_bits() % 2 == 0 { 1.0 } else { -1.0 });
        for start in [0.0, 1.09e14, 1e17] {
            let end = start + 40.0 * DAY;
            let found = scan(noise, start, end, DAY, Levels::Zero, 0.5, 1.0);
            assert!(!matches!(found, Ok(f) if f.len() > 100), "{start}");
        }
        let steep = |x: f64| Ok(x - 1e6);
        let found = scan(steep, 0.0, 40.0 * DAY, DAY, Levels::Zero, 0.5, 1.0);
        assert!(matches!(found, Err(Error::OutOfRange(_))));
    }

    #[test]
    fn scan_finds_both_sides_of_a_turning_point() {
        for turn in [0.3, 0.9, 7.5, 20.02, 39.1, 39.97] {
            for (sign, level) in [(1.0, 60.0), (-1.0, 0.0)] {
                for depth in [1e-7, 1e-3, 0.006] {
                    let f = |x: f64| {
                        let d = x / DAY - turn;
                        Ok((level + sign * (depth - 0.1 * d * d)).rem_euclid(360.0))
                    };
                    let half = (depth / 0.1f64).sqrt();
                    let inside = [turn - half, turn + half]
                        .iter()
                        .filter(|x| (0.0..=40.0).contains(*x))
                        .count();
                    let found = ways(f);
                    let near = found.iter().filter(|c| c.2 == level).count();
                    assert_eq!(near, inside, "{turn} {sign} {depth}: {found:?}");
                }
                let short = |x: f64| {
                    let d = x / DAY - turn;
                    Ok((level - sign * (1e-6 + 0.1 * d * d)).rem_euclid(360.0))
                };
                assert!(ways(short).iter().all(|c| c.2 != level), "{turn} {sign}");
            }
        }
    }

    /// Data that hold only times between −1000 and 5000 s.
    fn held(x: f64) -> Result<f64> {
        if (-1000.0..=5000.0).contains(&x) {
            Ok(x)
        } else {
            Err(Error::NoCoverage {
                naif_id: 301,
                tdb_seconds: x,
            })
        }
    }

    #[test]
    fn reach_stops_where_the_data_do() {
        let probe = |x: f64| held(x).map(|_| ());
        assert_eq!(reach(probe, 100.0, 4000.0).unwrap(), 4100.0);
        let end = reach(probe, 100.0, DAY).unwrap();
        assert!((4930.0..5000.0).contains(&end), "{end}");
        let start = reach(probe, 100.0, -DAY).unwrap();
        assert!((-1000.0..-930.0).contains(&start), "{start}");
        assert_eq!(reach(probe, 5000.0, DAY).unwrap(), 5000.0);
        assert!(reach(probe, 5001.0, DAY).is_err());
        assert!(reach(|_| Err(Error::NotFinite), 0.0, DAY).is_err());
    }

    /// A minimum is found if the data hold it, and otherwise known to be
    /// beyond their end.
    #[test]
    fn minimum_near_the_end_of_the_data() {
        for (goal, inside) in [(4000.0, true), (4900.0, true), (6000.0, false)] {
            let f = |x: f64| Ok((held(x)? - goal).powi(2));
            let found = minimum_held(minimize(f, -900.0, 9000.0), f, 3000.0, 5000.0).unwrap();
            match found {
                Minimum::At(x) => assert!(inside && (x - goal).abs() < 0.01, "{x}"),
                Minimum::Beyond(x) => assert!(!inside && x > 4930.0, "{x}"),
            }
        }
    }

    #[test]
    fn minimize_parabola() {
        let x = minimize(|x| Ok((x - 1234.5) * (x - 1234.5)), 0.0, 5000.0).unwrap();
        assert!((x - 1234.5).abs() < 1e-3);
    }
}
