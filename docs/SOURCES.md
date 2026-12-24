# Sources (clean-room bibliography)

Every algorithm and constant in this crate comes from the public documents
below. No source code, header, data file or file layout from Swiss Ephemeris,
Moshier's routines, IAU SOFA or ERFA was copied or ported.

| Module | What | Source |
|---|---|---|
| `spk` | DAF file layout (file record, summary records, word addressing, endianness) | NAIF, *DAF Required Reading*, NASA/JPL |
| `spk` | SPK segment types 2 and 3 (Chebyshev records, directory `INIT, INTLEN, RSIZE, N`), segment precedence | NAIF, *SPK Required Reading*, NASA/JPL |
| `body` | NAIF integer body IDs | NAIF, *NAIF Integer ID codes Required Reading* |
| `cheb` | Clenshaw recurrence for Chebyshev series and its derivative | C. W. Clenshaw, *Math. Tables Aids Comput.* 9 (1955) 118–120; Press et al., *Numerical Recipes* 3rd ed. §5.4, §5.8 |
| `time` | Calendar ↔ day-number arithmetic (March-based eras) | Derived from the Julian/Gregorian calendar rules; era form after H. Hinnant, *chrono-Compatible Low-Level Date Algorithms* (public domain); checked against J. Meeus, *Astronomical Algorithms* 2nd ed. (1998) ch. 7 examples |
| `time` | TT = TAI + 32.184 s; TDB − TT series | G. H. Kaplan, *USNO Circular 179* (2005), §2, eq. 2.6 (after Fairhead & Bretagnon 1990) |
| `time` | TAI − UTC 1961–1971 (offsets and rates) | USNO/BIH TAI−UTC table; verified by the absence of jumps in ΔT derived with it from IERS EOP C04 |
| `time` | Leap seconds 1972 onwards | IERS Bulletin C, `Leap_Second.dat` (issued July 2026, valid to 2027-06-28) |
| `deltat` | Measured ΔT, 1962–2026 (monthly) | IERS EOP 20 C04 series (UT1−UTC), `ΔT = 32.184 + (TAI−UTC) − (UT1−UTC)` |
| `deltat` | Historical ΔT polynomials | F. Espenak & J. Meeus, *Five Millennium Canon of Solar Eclipses*, NASA/TP-2006-214141 (2006) |
| `deltat` | Long-term parabola, uncertainty scale | L. V. Morrison & F. R. Stephenson, *J. Hist. Astron.* 35 (2004) 327–336 |
| `frames` | Frame bias ξ0, η0, dα0 and `B = R1(−η0)R2(ξ0)R3(dα0)` | G. Petit & B. Luzum (eds.), *IERS Conventions (2010)*, IERS TN 36, §5.4.4 |
| `frames` | Obliquity at J2000, ε0 = 84381.406″ (IAU 2006) | IERS Conventions (2010) §5.6.4; Hilton et al., *Celest. Mech. Dyn. Astron.* 94 (2006) 351 |
| `engine` | Light-time iteration; relativistic aberration | Kaplan, *USNO Circular 179* (2005) §7; *Explanatory Supplement to the Astronomical Almanac*, 3rd ed. (2013) ch. 7 |
| `engine` | Gravitational light deflection (Sun, Jupiter, Saturn) | S. A. Klioner, *AJ* 125 (2003) 1580; Kaplan, *USNO Circular 179* (2005) ch. 7; *Explanatory Supplement* 3rd ed. (2013) ch. 7. None behind the body's disc: geometry, and JPL Horizons (Uranus, June 2029); radii: IAU 2015 Resolution B3 (Sun), Archinal et al., *Celest. Mech. Dyn. Astron.* 130:22 (2018) |
| `engine`, `lunar` | GM of Sun, planets, Earth + Moon | R. S. Park et al., "The JPL Planetary and Lunar Ephemerides DE440 and DE441", *AJ* 161:105 (2021) |
| `precnut` | Fundamental arguments of nutation (Delaunay, planetary, p_A) | IERS Conventions (2010) eqs. 5.43, 5.44 (Simon et al. 1994; Souchay et al. 1999) |
| `precnut`, `nutation_table` | IAU 2000A_R06 nutation series (1320 arguments) | IERS Conventions (2010) Tables 5.3a, 5.3b (`tab5.3a.txt`, `tab5.3b.txt`, IERS Conventions Centre) |
| `precnut` | IAU 2006 precession: Fukushima–Williams angles γ̄, φ̄, ψ̄, mean obliquity ε_A; matrix `R1(−ε)R3(−ψ)R1(φ̄)R3(γ̄)` | IERS Conventions (2010) eq. 5.40 and §5.6.4 (Hilton et al. 2006; Fukushima 2003; Williams 1994) |
| `precnut` | Earth rotation angle; GMST polynomial; equation of the equinoxes with complementary terms | IERS Conventions (2010) eq. 5.15 and Table 5.2e (`tab5.2e.txt`) |
| `frames` | Frames of date; ecliptic of date as the equator of date rotated by the obliquity | IERS Conventions (2010) §5.4.4, §5.6.4 |
| `observer` | WGS 84 ellipsoid and geodetic → Cartesian; ITRS → GCRS `(NPB)ᵀ R3(−GAST) W`, `W = R3(−s′)R2(xₚ)R1(yₚ)`, `s′ = −47 µas t` | NGA.STND.0036 (WGS 84, 2014); IERS Conventions (2010) eqs. 5.1, 5.3, 5.13 |
| `lunar` | Mean longitude, mean anomaly and mean node of the Moon | J. Meeus, *Astronomical Algorithms* 2nd ed. (1998) eqs. 47.1, 47.4, 47.7 (checked with examples 47.a, 22.a) |
| `lunar` | Mean inclination of the Moon's orbit, 5.145° (mean apogee reduced to the ecliptic) | NASA NSSDCA, *Moon Fact Sheet* |
| `lunar` | Osculating node and apogee from position and velocity | D. A. Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed. (2013) §2.5 |
| `houses` | Horizon, meridian, prime vertical and ecliptic geometry; Ascendant, MC, Vertex, East point; semi-arcs `cos SA = −tan φ tan δ` | W. M. Smart, *Textbook on Spherical Astronomy*, 6th ed. (1977) ch. I–II; Meeus (1998) ch. 13 |
| `houses` | House-system definitions (stated in the module docs) | Regiomontanus (1467); Campanus (13th c.); Placidus, *Primum Mobile* (1657); Koch & Knappich (1960s); Alcabitius (10th c.); Morin, *Astrologia Gallica* (1661); Polich & Page, *The Topocentric System of Houses* (1964); Śrīpati, *Śrīpati Paddhati*; summary: R. W. Holden, *The Elements of House Division* (1977) |
| `houses` tests | Sidereal time 13h10m46.1351s and obliquity 23°26′36.850″ on 1987 Apr 10 | Meeus (1998) examples 12.a, 22.a |
| `search` | Root finding (inverse quadratic interpolation, secant, bisection safeguard) | R. P. Brent, *Algorithms for Minimization without Derivatives* (1973) ch. 4 |
| `riseset` | Rise/set conventions, `h₀`, twilight depths (6°, 12°, 18°) | Meeus (1998) ch. 15; *Explanatory Supplement* 3rd ed. (2013) ch. 7 |
| `riseset` | Refraction: Bennett (apparent → true), Saemundsson (true → apparent), pressure/temperature factor | G. G. Bennett, *J. Navigation* 35 (1982) 255; T. Saemundsson, *Sky & Telescope* 72 (1986) 70; as in Meeus (1998) ch. 16 |
| `riseset` | Sun radius 695 700 km; Moon radius 1737.4 km | IAU 2015 Resolution B3; Archinal et al., *Celest. Mech. Dyn. Astron.* 130:22 (2018) |
| tests | Airless elevation and hour angle at event times | JPL Horizons API, retrieved 2026-12-12 |
| `events` | Moon phases, equinoxes and solstices (definitions; test values) | Meeus (1998) ch. 27, 49, examples 27.a, 49.a |
| `eclipses` | Fundamental-plane shadow geometry, penumbral/umbral cones, eclipse magnitude definitions | W. Chauvenet, *Manual of Spherical and Practical Astronomy* (1891) vol. I; *Explanatory Supplement* 3rd ed. (2013) ch. 11 |
| `eclipses` | Earth's shadow enlargement 1/85 of the Earth's radius (default) or 1/50 of the shadow radii | A. Danjon, *L'Astronomie* 65 (1951) 51; Chauvenet (1891) |
| tests | Solar and lunar eclipses 2021–2030 (type, TD of greatest eclipse, magnitude) | F. Espenak, NASA GSFC eclipse decade tables, retrieved 2026-12-12 |
| `stars` | Space motion, apparent place of stars | *Explanatory Supplement* 3rd ed. (2013) ch. 7; G. H. Kaplan, USNO Circular 179 (2005) ch. 3, 7; test: Meeus (1998) example 23.a |
| `stars` | Star astrometry, V magnitudes, radial velocities, HD numbers | W. Fricke et al., *Fifth Fundamental Catalogue (FK5)*, Veröff. Astron. Rechen-Inst. Heidelberg 32 (1988) and 33 (1991), VizieR I/149A and I/175, retrieved 2026-12-16 |
| `stars` | 64 stars the FK5 leaves out | L. Boss, *Preliminary General Catalogue of 6188 Stars for the Epoch 1900*, Carnegie Institution of Washington, Publ. 115 (1910), read from the page images of archive.org `preliminarygener00carn`, retrieved 2026-12-16; precession constants from its p. XXVIII and table p. XXVII |
| `smallbody` | Two-body motion (Kepler, hyperbolic, Barker) | Meeus (1998) ch. 30, 33, 34; *Explanatory Supplement* 3rd ed. (2013) ch. 8 |
| `smallbody` | Dormand–Prince 5(4) integrator | J. R. Dormand, P. J. Prince, J. Comp. Appl. Math. 6 (1980) 19 |
| `smallbody` | Schwarzschild (1PN) solar term | IERS Conventions (2010), TN 36, eq. 10.12 |
| `smallbody` | Planetary GM values | R. S. Park et al., AJ 161:105 (2021) (DE440) |
| `smallbody` | J2000 ecliptic of orbital elements, obliquity 84381.448″ | JPL SBDB documentation; NAIF ECLIPJ2000 frame definition |
| tests | Osculating elements; geometric geocentric vectors | JPL SBDB API and Horizons API, retrieved 2026-12-12 |
| `visibility` | Planetary V magnitudes, Eq. 2–17 | A. Mallama, J. L. Hilton, *Astronomy and Computing* 25 (2018) 10 (arXiv:1808.01973) |
| `visibility` | Saturn and Uranus pole directions | B. A. Archinal et al., *Celest. Mech. Dyn. Astron.* 130:22 (2018) (IAU WGCCRE 2015) |
| `visibility` | New-crescent visibility: best time, W′, q-test, categories | B. D. Yallop, HM Nautical Almanac Office Technical Note 69 (1997, rev. 1998), Eq. 3.8–3.10, 4.1, 6.1, Table 5; test: Table 4 |
| tests | APmag, illumination, elongation, phase | JPL Horizons API, retrieved 2026-12-12 |
| tests | Apparent geocentric ecliptic longitudes of Sun and Moon at event times | JPL Horizons API, retrieved 2026-12-12 |
| `sidereal` | Lahiri ayanamsha: "23° 15′ 0″ on 21st March, 1956", mean rate "about 50″.27" per year; the value is the true one, at 0h UT | *Report of the Calendar Reform Committee*, Government of India / CSIR (1955), Part A, Final Recommendations, item 7; A. K. Bhatnagar, IAU Symposium 141 (1990), p. 186 |
| `sidereal` | Carrying an ayanamsha to other dates: fixed 0° point through IAU 2006 precession; true = mean + Δψ | IERS Conventions (2010) §5.6.4 |
| `sidereal` | Fagan–Bradley: SVP at 335° 57′ 28.64″ (ayanamsha 24° 02′ 31.36″) for B1950.0 | C. Fagan & D. Bradley, *American Astrology* (1950s); C. Fagan & R. C. Firebrace, *A Primer of Sidereal Astrology* (1971) |
| `sidereal` | Yukteshwar: "the Vernal Equinox now to be 20°54′36″ distant from the first point of Aries", introduction dated 26th Falgun, A.D. 1894 | Swami Sri Yukteswar Giri, *The Holy Science* (1894), Introduction (archive.org full text, retrieved 2026-12-14) |
| `sidereal` | Raman: (year − 397) × 50⅓″; example 1918 → 21° 15′ 57″ | B. V. Raman, *Hindu Predictive Astrology* (1938); *A Manual of Hindu Astrology* (1935) |
| `sidereal` | Krishnamurti (new KP): 22° 22′ 30″ on 1900 Apr 15 + 50.2388475″ T + 0.000111″ T² | K. Balachandran, "A Review of KP Ayanamsas" |
| `sidereal` | Star anchors: Spica 180° (Chitrapaksha), ζ Psc 359°50′ (*Sūrya Siddhānta* VIII, Burgess tr. 1860), δ Cnc 106° (P. V. R. Narasimha Rao), λ Sco 240° (K. Chandra Hari), Aldebaran 45° (C. Fagan, *Zodiacs Old and New*, 1951), Sgr A* 240° | as listed; star data van Leeuwen (2007) I/311 (λ Sco HIP 85927 retrieved 2026-12-14 via the CfA VizieR mirror) |
| `stars` | Sgr A* position and proper motion | M. J. Reid & A. Brunthaler, *ApJ* 616, 872 (2004) |
| `visibility` | Sun V = −26.76 at 1 AU | C. N. A. Willmer, *ApJS* 236:47 (2018) |
| `visibility` | Moon V(1,0) = 0.21, phase law 0.026\|α\| + 4×10⁻⁹ α⁴ | C. W. Allen, *Astrophysical Quantities*, 3rd ed. (1973) §68 |
| `visibility` | Equatorial radii | Archinal et al., *Celest. Mech. Dyn. Astron.* 130:22 (2018); IAU 2015 Resolution B3 |
| tests | Sun, Moon, Jupiter, Pluto APmag and angular diameter | JPL Horizons API, retrieved 2026-12-14 |
| `coords` | Horizon/equator/ecliptic triangles | W. M. Smart (1977) ch. II; Meeus (1998) eqs. 13.1–13.6, examples 13.a, 13.b |
| `coords` | Equation of time = apparent − mean solar time | Meeus (1998) ch. 28, example 28.a; *Explanatory Supplement* 3rd ed. (2013) ch. 7 |
| `orbits` | State vector ↔ Keplerian elements | D. A. Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed. (2013) §2.5, §2.6 |
| `orbits` | Mean planetary elements and rates, 3000 BC – AD 3000 (Tables 2a and 2b) | E. M. Standish, *Keplerian Elements for Approximate Positions of the Major Planets*, JPL SSD (retrieved 2026-12-14) |
| tests | Osculating elements (μ = GM_Sun + GM_planet; Moon: GM_Earth + GM_Moon) | JPL Horizons API, retrieved 2026-12-14 |
| `events` | Distance extrema as roots of r·v; node passages as roots of ecliptic latitude | Definitions; tests: Meeus (1998) examples 50.a, 51.a |
| `houses` | Carter poli-equatorial (cusps at equal right ascension from the Ascendant) | C. E. O. Carter, *Essays on the Foundations of Astrology* (1947) |
| `houses` | Krusiński (great circle through the Ascendant and zenith, divided equally) | B. Krusiński, J. Pisa (1994–1995), as published by the authors |
| `houses` | Gauquelin sectors (36, Placidus principle on the diurnal and nocturnal arcs) | M. Gauquelin, *L'influence des astres* (1955) |
| `eclipses` | Local lunar eclipse visibility (Moon's topocentric altitude at each phase) | Definition; geometry from `riseset` |
| `occultations` | Fundamental-plane test d = \|r_moon × û\| < R_E + R_M + ρ; local contacts where topocentric separation = lunar semi-diameter | Definitions; Meeus (1998) ch. 9 for the separation formula; test: JPL Horizons (Mars, 2022-12-08, Los Angeles), retrieved 2026-12-14 |
| `heliacal` | Arcus visionis method; Ptolemy's values Saturn 11°, Jupiter 10°, Mars 11½°, Venus 5°, Mercury 10° | Ptolemy, *Almagest* XIII.7, tr. G. J. Toomer (1984); O. Neugebauer, *A History of Ancient Mathematical Astronomy* (1975) |
| `stars` | IAU star names and HIP numbers (332 built-in stars) | IAU Catalog of Star Names (WGSN, 2022-04-04 version), retrieved 2026-12-14 |
| `stars` | Bayer, Flamsteed and letter designations of 1,184 FK5 stars without an IAU name | Wikidata (CC0 1.0), retrieved 2026-12-19 by HD number; checked by place where Wikidata gives one (within 1′ of the FK5) and, with the same method, against 242 IAU-listed designations |
| `stars` | Sgr A* position and proper motion | M. J. Reid & A. Brunthaler, *ApJ* 616, 872 (2004) |
| `sidereal` | Galactic Centre mid-Mula 246°40′, equatorial (E. Wilhelm); 0° Capricorn (D. Cochrane) | Wilhelm: his instructions quoted in H. Malaska, "Tertiary Progressions and Trigger Transits in Vedic Astrology" (2014, saptarishisshop.com), read 2026-12-16; Cochrane: as commonly cited, primary text not checked |
| `sidereal` | Polar longitude (*dhruvaka*) of a star | *Sūrya Siddhānta* ch. VIII, tr. E. Burgess (1860), notes |
| `smallbody` | Two-body Kepler orbit for user-supplied elements | Standard two-body motion; Meeus (1998) ch. 30, 33, 34 |
| `centers` | Centres of Jupiter, Saturn and Pluto from their systems' barycentres: our own trigonometric series | Fitted by `tools/gen_planet_centers.py` to JPL's satellite ephemerides jup348 (its Jupiter is JUP365), sat459 and plu060, NAIF `generic_kernels/spk/satellites/`, retrieved 2026-12-19 |
| tests | Planet centres 599, 699, 999 | The same files; JPL Horizons vectors and apparent places, retrieved 2026-12-15 and 2026-12-19 |
| `houses` | Horizontal (azimuthal) | G. Bates, "The Astronomy of Houses", Urania Trust (2016) |
| `houses` | APC (Ascendant parallel circle) | L. Knegt; Werkgemeenschap van Astrologen, *Sectortabellen voor het APC-systeem*; I. de Boer, "APC Houses", ingmardeboer.nl (2002) (test values) |
| `houses` | Sunshine | B. Makransky, "The Sunshine House System", *Intuition in Astrology* (dearbrutus.com); *Primary Directions* (1988) |
| `houses` | Pullen SD, SR | W. D. Pullen, "Sinusoidal House Systems", astrolog.org/astrolog/astsine.htm (SD 1994, SR 2016) |
| `sidereal` | Babylonian zodiac (value in −100, carried with precession) | P. J. Huber, *Centaurus* 5 (1958) 192; J. P. Britton, *Arch. Hist. Exact Sci.* 64 (2010) 617; Huber's 4°28′ in −100 confirmed in N. Kollerstrom, *Culture and Cosmos* 1 no. 2 (1997) |
| `sidereal` | Sūrya Siddhānta libration (600 per Mahāyuga, bhuja × 3/10), sidereal year | *Sūrya Siddhānta* III.9–12, I.34, tr. E. Burgess, *JAOS* 6 (1860) |
| `sidereal` | Galactic pole (ICRS) | *The Hipparcos and Tycho Catalogues*, ESA SP-1200 (1997) vol. 1 §1.5.3; Blaauw et al., *MNRAS* 121 (1960) 123 |
| `sidereal` | Fixed-ecliptic projection | Definition (IAU 2006 precession, `frames`) |
| `smallbody` | Comet non-gravitational acceleration g(r) and A1–A3 | B. G. Marsden, Z. Sekanina, D. K. Yeomans, *AJ* 78 (1973) 211 |
| `spk` | SPK types 1 and 21 (modified difference arrays) | NAIF *SPK Required Reading*; F. T. Krogh, JPL TM 33-479 (1971); test: Horizons Ceres SPK and vectors, retrieved 2026-12-15 |
| `eclipses` | Central line point and path width (shadow axis ∩ WGS 84 ellipsoid; cone section projected on the horizon) | Chauvenet (1891); *Explanatory Supplement* (2013) ch. 11; test: F. Espenak, NASA GSFC path table for 2024 Apr 08 |
| `eclipses` | Which new and full Moons can bring an eclipse (argument of latitude), largest terms of their times | J. Meeus, *Astronomical Algorithms*, 2nd ed. ch. 49, 54 |
| `eclipses` | Northern and southern limits of the path (points of the umbral cone's edge where the distance to it is stationary in time) | Chauvenet (1891), on the limits of eclipses; own derivation in `limits.rs`; test: F. Espenak, NASA GSFC path tables of 12 eclipses 2003–2027, retrieved 2026-12-19 |
| `transits` | Contacts and greatest transit of Mercury and Venus; Sun's semi-diameter 959.63″ and that of Venus with its clouds 8.41″ at 1 AU | Definitions: F. Espenak, NASA GSFC, *Key to Catalog of Transits*; semi-diameter: A. Auwers, *Astron. Nachr.* 128 (1891) 361; compare 960.12″ from transits, M. Emilio et al., *ApJ* 750 (2012) 135; Venus: J. Meeus, *Astronomical Algorithms*, 2nd ed. ch. 55; tests: F. Espenak, NASA GSFC, *Seven Century Catalog of Mercury Transits*, *Six Millennium Catalog of Venus Transits*, *2012 Transit of Venus* Tables 2 and 3, retrieved 2026-12-19 |
| `constellations` | Boundaries of the 88 constellations, equinox 1875, and how to look a place up | E. Delporte, *Délimitation scientifique des constellations* (Cambridge 1930); N. G. Roman, *PASP* 99 (1987) 695, VizieR VI/42, retrieved 2026-12-19 |
| `occultations` | Central line (target → Moon line ∩ ellipsoid) | Definition; geometry as `eclipses` |
| `deltat` | User ΔT | Definition |
| `format` | Signs; weekday | Standard divisions; JD weekday rule (Meeus 1998 ch. 7) |
| `vislimit` | Dark sky, moonlight, air masses, nL ↔ mag/arcsec² | K. Krisciunas, B. E. Schaefer, *PASP* 103 (1991) 1033 (eqs. 1–3, 8, 9, 14, 15, 19, 21; Table 2 = test) |
| `vislimit` | Hecht threshold, naked-eye limit, night extinction factor | B. E. Schaefer, *PASP* 102 (1990) 212 (eqs. 2, 3, 18; p. 215 example = test); S. Hecht, *JOSA* 32 (1942) 42 |
| `vislimit` | Twilight sky, heliacal criterion | B. E. Schaefer, *JHA* 18 (Archaeoastronomy 11) (1987) S19 (eqs. 1–2; Table 3 Sirius, Izar = tests); extinction values: *JHA* 17 (1986) S32 Table 1 |
| `vislimit` | Daylight sky (sunlight scattered as in KS91 eq. 15), Sun V = −26.74 | Krisciunas & Schaefer 1991; P. Willmer, *ApJS* 236 (2018) 47 |
| `aeph` | Orbits of Chiron, Ceres, Pallas, Juno, Vesta, Pholus | JPL Horizons SPK files (`EPHEM_TYPE=SPK`, 1599-12-31 to 2500-01-01); test: Horizons vectors, 360 rows; both retrieved 2026-12-16 |
| `aeph` | Orbits of Eris, Sedna, Haumea, Makemake, Quaoar, Orcus, Nessus, Chariklo, Eros, Psyche, Hygiea, Astraea, Lilith (1181) | JPL Horizons SPK files (same span); test: Horizons vectors, 780 rows; both retrieved 2026-12-19 |
| `visibility` | H and G of those 13, diameters of Chariklo, Eros, Psyche, Hygiea, Astraea, Lilith | JPL Small-Body Database API, retrieved 2026-12-19; test: Horizons APmag and phase, 78 rows |
| `visibility` | Diameters the database does not list | Eris: B. Sicardy et al., *Nature* 478 (2011) 493; Sedna: A. Pál et al., *A&A* 541 (2012) L6; Haumea: T. Müller et al., *Icarus* 334 (2019) 39; Makemake: M. E. Brown, *ApJL* 767 (2013) L7; Quaoar: C. L. Pereira et al., *A&A* 673 (2023) L4; Orcus: S. Fornasier et al., *A&A* 555 (2013) A15; Nessus: R. Duffard et al., *A&A* 564 (2014) A92 |
| `visibility` | H, G and diameters of the first six | JPL Small-Body Database API, retrieved 2026-12-16; test: Horizons APmag and phase, 36 rows |
| `eclipses` | Saros series numbers | G. van den Bergh, *Periodicity and Variation of Solar (and Lunar) Eclipses* (1955); test: series numbers of NASA's Five Millennium Canons, all 23,962 eclipses |
| `deltat` | Change of ΔT with the tidal acceleration | F. Espenak, "Polynomial Expressions for Delta T", NASA GSFC eclipse web site |
| `lunar` | Interpolated apogee | Own method: Lagrange interpolation through the Moon's actual apogee passages, after removing the mean apogee (Meeus ch. 47) |
| `asteroid_table` | Names, H, G and diameters of 456 asteroids | JPL Small-Body Database, query API, retrieved 2026-12-19 |
| `smallbody` | Asteroid magnitudes, H–G system | E. Bowell et al., in *Asteroids II* (Univ. Arizona Press 1989) 524–556; test: JPL Horizons APmag of Ceres |
| `smallbody` | Comet total magnitude `M1 + 5 log Δ + k1 log r` | JPL Small-Body Database / Horizons convention; test: Horizons T-mag of 2P/Encke |
| `sidereal` | Invariable plane: node 107°34′56″, inclination 1°34′43.3″ on the J2000 ecliptic | J.-L. Souami, J. Souchay, *A&A* 543 (2012) A133; test: DE440 total angular momentum (0.04″) |
| `sidereal` | Babylonian (Kugler): ayanamsha −4°36′ in −120 | F. X. Kugler, *Sternkunde und Sterndienst in Babel* I (Münster 1907) p. 173 |
| `sidereal` | Lahiri (IAE): mean-ayanamsha polynomial, true = mean + nutation; 23°15′00″ true on 1956 Mar 21 | *Indian Astronomical Ephemeris* 2022, Positional Astronomy Centre, Kolkata, "Indian Calendar" notes (pp. ≈379–380); *Report of the Calendar Reform Committee* (CSIR 1955), recommendation 7 |
| `sidereal` | DeLuce: 26°24′47″ in 1900, 50¼″/yr | R. DeLuce, *Constellational Astrology According to the Hindu System* (1963), ch. "The Ayanamsha" (Internet Archive scan) |
| `sidereal` | Sūrya Siddhānta junction stars (polar longitudes and latitudes), SS Chitra and Revati, `polar_to_ecliptic` | E. Burgess, W. D. Whitney, "Translation of the Sûrya-Siddhânta", *JAOS* 6 (1860) VIII.1–9 and notes pp. 319–328 (Internet Archive `jstor-592174`); test: Burgess's reduction of Citrā, 180°48′, 1°50′ S |
| `sidereal` | Chandra Hari: zero at AD 238 Mar 23 (Kali 3339); 46°40′ at Kali epoch (test) | K. Chandra Hari, "True Rationale of Sūrya Siddhānta", *IJHS* 32 (1997) 183–190; "On the Origin of Sidereal Zodiac and Astronomy", *IJHS* 33 (1998) 257–266 |
| `sidereal` | True Sheoran: δ Cnc at 103°29′32.9375″ (nakshatra zodiac); calibration −4173 Jan 21 solstice at 330° (test) | S. Sheoran, *The Science of Time and Timeline of World History* (2017) ch. 5, pp. 89–91, Table 1.16 |
| `sidereal` | Zero point at the mean Sun of 499: Sun's mean longitude; check | J. Meeus, *Astronomical Algorithms*, 2nd ed., eq. 25.2; Āryabhaṭīya, Kālakriyā 10; *Sūrya Siddhānta* I.34 (Burgess); check: Mercier, op. cit., note 61 |
| `sidereal` | Zero in Śaka 444 (AD 522) | Gaṇeśa Daivajña, *Grahalāghava*, ed. Kapileśvara Śāstrī (archive.org in.ernet.dli.2015.281234), verse on the ayanāṃśa with commentary: none in Śaka 444; (Śaka − 444)/60 in degrees |
| `sidereal` | Galactic pole 90° from Sgr A* | M. T. Karim & E. E. Mamajek, *MNRAS* 465 (2017) 472 (arXiv:1610.08125) |
| `sidereal` | Hipparchus (−9°23′ in −127) | R. Mercier, "On the originality of Indian mathematical astronomy", §8.g (raymondm.co.uk/Indian1.pdf) |
| `sidereal` | Aryabhata: zero at noon 499 Mar 21 | W. E. Clark, *The Āryabhaṭīya of Āryabhaṭa* (1930), Kālakriyā 10; Mercier, op. cit. |
| `sidereal` | Kugler 2 (−5°9′ in −100), Kugler 3 (−4°20.5′ in −102) | F. X. Kugler, *Sternkunde und Sterndienst in Babel* I (1907) pp. 121, 172–173 |
| `sidereal` | Djwhal Khul: ayanamsha 30° at 2117.0 | P. Lindsay, "Aquarius 2,117 AD: Beginning of the Age of Aquarius" (2006, rev. 2020) |
| `sidereal` | Gil Brand: Galactic Centre at 4°22′37″ Sagittarius (golden section of 0° Scorpio–0° Aquarius) | R. Gil Brand, "Der siderische Zodiak", Deutscher Astrologen-Verband (15 Sept. 2020), astrologenverband.de |
| `sidereal` | Fiorenza: galactic equator's node at 5° Sagittarius (crosses the solstice in 1998) | N. A. Fiorenza, "Sidereal Astrology & Earth's Precessional Cross", lunarplanner.com (2001–2009; Internet Archive copy of 2010) |
| `sidereal` | Lahiri 1940: `22°26′45.50″ + 50.25748″T + 0.00011115″T²`, T Julian years from 1900 Jan 1 12h; +52.2″ for the 1956 Government value | N. C. Lahiri, *Panchanga Darpan* (Astro-Research Bureau, Calcutta; 1st ed. 1940, 2nd ed. 1967), Introduction (Internet Archive, Digital Library of India) |
| `sidereal` | Lahiri VP285: zero at the vernal equinox of AD 285 (Spica at 180° in both zodiacs) | *Lahiri's Indian Ephemeris of Planets' Positions for 2019* (Astro Research Bureau, 2018), Introduction and p. 5; *Report of the Calendar Reform Committee* (CSIR 1955) App. 5-B |
| `sidereal` | KP Senthilathiban: `85606.70378147″ + 5028.796195″T + 1.1054348″T²` (zero at the equinox of AD 291 March 21 04:09 UT), worked example 2019 Apr 15 | K. Senthilathiban, *Study of KP Ayanamsa with Modern Precession Theories* (2019) eqn. 18, pp. 170–171 |
| `hypothetical` | Transpluto orbit (a 77.755 AU, e 0.300, ϖ 0.7°, T 1772.76, P 685.65 yr; 124.4° at 1947.0) | É. Sevin, *Comptes rendus de l'Académie des Sciences* 223 (1946) 653–655 |
| `hypothetical` | Witte/Sieggrün distances | L. B. Finley, "Astronomical data for the transneptunian factors of Alfred Witte and Friedrich Sieggrün", Uranian Institute (rev. 2019) |
| `hypothetical` | Witte/Sieggrün motion (period and longitude at J1900.0, fitted) | "Ephemerides of the Trans-Neptunian Planets", in H. Niggemann (ed.), *Rules for Planetary Pictures* (New York, 1959), table pages before p. VII; positions at solar conjunction, 1880–1990 |
| `hypothetical` | Zero points fitted to printed geocentric positions (tests) | *Niebo Gwiaździste* 3 (1937) no. 5 p. 36, nos. 7–8 pp. 54–55; 4 (1938) no. 6 p. 63; *Journal of Geocosmic Research* 1 (1975) no. 3 p. 49 (Internet Archive scans) |
| `visibility` | Odeh crescent criterion (Eq. 2, zones A–D; topocentric airless ARCV, topocentric W) | M. Sh. Odeh, "New criterion for lunar crescent visibility", *Experimental Astronomy* 18 (2004) 39–64, §5; test: Table VI records 491, 547, 598, 657 |
| `aeph` | Chebyshev interpolation at Chebyshev–Gauss nodes | J. C. Mason & D. C. Handscomb, *Chebyshev Polynomials* (2003) |
| `aeph` | Classical Runge–Kutta integration | W. Kutta, *Z. Math. Phys.* 46 (1901) 435 |
| `aeph` | Range coding | G. N. N. Martin, "Range encoding: an algorithm for removing redundancy from a digitised message", Video & Data Recording Conf., Southampton (1979) |
| `aeph` | CRC-32 | ISO 3309 / ITU-T V.42 |
| constants | c = 299 792.458 km/s; au = 149 597 870.700 km | SI Brochure 9th ed. (BIPM 2019); IAU 2012 Resolution B2 |
| tests | Reference vectors and apparent places | NASA/JPL Horizons API (DE441), retrieved 2026-12-12 |
| tests | Polar motion at the test dates | IERS EOP 20 C04 |

## Regenerating the generated tables

* `src/generated/deltat_table.rs`: download the IERS EOP 20 C04 series
  (`eopc04.1962-now`) from `https://hpiers.obspm.fr/iers/eop/eopc04/`, then
  `python3 -I tools/gen_deltat.py eopc04.1962-now src/generated/deltat_table.rs`. For
  every 1st of the month at 0h UTC it stores
  `ΔT = 32.184 + (TAI − UTC) − (UT1 − UTC)`, and checks that daily ΔT has no
  jumps larger than ~4 ms (a jump would mean a wrong TAI−UTC row).
* `src/generated/star_catalog.rs`: download and gunzip
  `https://vizier.cfa.harvard.edu/ftp/cats/I/149A/catalog.gz` and
  `https://vizier.cfa.harvard.edu/ftp/cats/I/175/fk5e.dat.gz`, then
  `python3 -I tools/gen_star_catalog.py tools/named_stars.tsv catalog fk5e.dat tools/boss1910_stars.tsv tools/star_designations.tsv src/generated/star_catalog.rs`.
  `named_stars.tsv` pairs each IAU name with its FK5 number;
  `star_designations.tsv` has the designations of the other stars;
  `boss1910_stars.tsv` has the printed rows of the stars from the Boss
  catalogue, which `boss1910.py` checks and brings to the FK5 system.
* `src/generated/planet_center_table.rs`: download `jup348.bsp`, `sat459.bsp`
  and `plu060.bsp` (266 MB) from
  `https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/satellites/`, then
  `python3 -I tools/gen_planet_centers.py jup348.bsp sat459.bsp plu060.bsp src/generated/planet_center_table.rs`
  (needs numpy).
* `src/generated/nutation_table.rs`: download `tab5.3a.txt`, `tab5.3b.txt` and
  `tab5.2e.txt` from
  `https://iers-conventions.obspm.fr/content/chapter5/additional_info/`, then
  `python3 -I tools/gen_nutation.py tab5.3a.txt tab5.3b.txt tab5.2e.txt src/generated/nutation_table.rs`.
  (Note: Table 5.3b lists its sine column before its cosine column.)

## Ayanamshas still to source

Every ayanamsha in `Ayanamsha::ALL` (42) is defined from its author's own
publication or an independent scholarly source (table above). No such
source was found for Usha–Shashi, J. N. Bhasin, Sassanian, Valens,
Sundara Rajan, Eta Piscium and Skydram: the only
definitions online come from other ephemeris software, not from their
authors (searched again 2026-12-15: Internet Archive, Google Books,
HathiTrust, the inventors' sites). Use `Ayanamsha::Custom`, `Linear`, `Star` or
`PolarStar` for them.
