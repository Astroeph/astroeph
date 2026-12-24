"""Boss 1910 places (equinox and epoch 1900) to the FK5 system, equinox and epoch J2000.

1. Every printed row is checked against itself: annual variation = precession +
   proper motion, with the book's precession (p. XXVIII).
2. The elliptic aberration, part of old mean places, is removed (constants of
   the FK4: Explanatory Supplement to the Astronomical Almanac, 1992, ch. 3).
3. The star is placed at 1900 and at J2000 and precessed with Newcomb's angles.
4. The catalogue's systematic difference from the FK5 is removed at both dates
   with eight smooth terms in the place on the sky. They were fitted
   to the 1,019 stars in both catalogues whose printed rows could be read by
   machine. Stars left out of the fit then differ from the FK5 at J2000 by
   0.57" (median; 95 % within 1.7") where the book claims a probable error of
   the centennial motion up to 0.27", as it does for the stars used here.
"""
import math

SEC = math.pi / 648000
YEARS = 99.9991  # 1900.0 to J2000
E_TERMS = (-1.62557e-6, -0.31919e-6, -0.13843e-6)
SMOOTH = {  # arcsec: (RA cos Dec, Dec)
    1900: ((0.25890, 0.13867, -0.18615, -0.45815, 0.12517, -0.08709, -0.09395, 0.73122),
           (0.28422, 0.04028, -0.19829, -0.03480, 0.53718, -0.03264, -0.02765, -0.01997)),
    2000: ((0.57368, -0.19566, -0.48973, -0.64963, 0.28960, -0.30697, -0.06416, -0.00551),
           (0.75471, 0.37581, -0.35570, -0.48640, -0.09204, -0.28532, 0.12562, 0.07257)),
}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b, k=1.0):
    return [x + k * y for x, y in zip(a, b)]


def unit(a):
    n = math.sqrt(dot(a, a))
    return [x / n for x in a]


def east_north(ra, dec):
    return ([-math.sin(ra), math.cos(ra), 0.0],
            [-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])


def precess(v):
    """Newcomb's precession, 1900 to 2000."""
    zeta = (2304.250 + 0.302 + 0.018) * SEC
    z = zeta + 0.791 * SEC
    theta = (2004.682 - 0.426 - 0.042) * SEC
    x, y, w = v
    x, y = x * math.cos(zeta) - y * math.sin(zeta), x * math.sin(zeta) + y * math.cos(zeta)
    x, w = x * math.cos(theta) - w * math.sin(theta), x * math.sin(theta) + w * math.cos(theta)
    return [x * math.cos(z) - y * math.sin(z), x * math.sin(z) + y * math.cos(z), w]


def to_fk5(v, year):
    """Precess a 1900 direction and remove the systematic difference of `year`."""
    v = unit(precess(v))
    ra, dec = math.atan2(v[1], v[0]), math.asin(v[2])
    s, c = math.sin(dec), math.cos(dec)
    terms = (1, s, s * s, s ** 3, c * math.cos(ra), c * math.sin(ra),
             s * c * math.cos(ra), s * c * math.sin(ra))
    east, north = east_north(ra, dec)
    d_ra, d_dec = (dot(terms, k) * SEC for k in SMOOTH[year])
    return unit(add(add(v, east, d_ra), north, d_dec))


def sexagesimal(text):
    a, b, c = text.split()
    return (-1 if a[0] == "-" else 1) * (abs(int(a)) + int(b) / 60 + float(c) / 3600)


def j2000(ra_hms, var_ra, pm_ra, dec_dms, var_dec, pm_dec):
    """(RA deg, Dec deg, pm RA* and Dec mas/yr) at J2000 from a printed row."""
    ra, dec = math.radians(15 * sexagesimal(ra_hms)), math.radians(sexagesimal(dec_dms))
    var_ra, pm_ra, var_dec, pm_dec = map(float, (var_ra, pm_ra, var_dec, pm_dec))
    assert abs(var_ra - pm_ra - 3.07234 - 1.33646 * math.sin(ra) * math.tan(dec)) < 1.5e-4, "misread RA row"
    assert abs(var_dec - pm_dec - 20.0468 * math.cos(ra)) < 1.5e-3, "misread Dec row"
    u = [math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)]
    u = unit(add(add(u, E_TERMS, -1), u, dot(u, E_TERMS)))
    east, north = east_north(ra, dec)
    moved = add(add(u, east, 15 * pm_ra * math.cos(dec) * SEC * YEARS), north, pm_dec * SEC * YEARS)
    start, end = to_fk5(u, 1900), to_fk5(moved, 2000)
    v = [(b - a) / YEARS for a, b in zip(start, end)]
    ra, dec = math.atan2(end[1], end[0]), math.asin(end[2])
    east, north = east_north(ra, dec)
    return (round(math.degrees(ra) % 360, 6), round(math.degrees(dec), 6),
            round(dot(v, east) / SEC * 1000, 1), round(dot(v, north) / SEC * 1000, 1))


def stars(path):
    """(name, designation, HIP, magnitude, J2000 astrometry) of each row."""
    for line in open(path, encoding="utf-8"):
        if not line.startswith("#"):
            name, bayer, hip, _, mag, *row = line.rstrip("\n").split("\t")
            yield name, bayer, int(hip), float(mag), j2000(*row)
