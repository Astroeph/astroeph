"""Generate src/generated/star_catalog.rs: the IAU-named stars, from the FK5 and Boss
(1910), and every other star of the FK5 to magnitude 6.

Usage: python3 -I tools/gen_star_catalog.py tools/named_stars.tsv catalog fk5e.dat tools/boss1910_stars.tsv tools/star_designations.tsv src/generated/star_catalog.rs

Input files (gunzip both):
  catalog   https://vizier.cfa.harvard.edu/ftp/cats/I/149A/catalog.gz   FK5 Part I
  fk5e.dat  https://vizier.cfa.harvard.edu/ftp/cats/I/175/fk5e.dat.gz   FK5 Part II
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boss1910


def fk5_stars(path, plx, rv):
    """FK5 number -> HD number, V, (RA deg, Dec deg, pm RA* and Dec mas/yr, parallax mas, km/s)."""
    stars = {}
    for line in open(path, encoding="latin-1"):
        def f(first, last):
            return line[first - 1:last].strip()
        if not f(1, 4):
            continue
        ra = 15 * (int(f(6, 7)) + int(f(9, 10)) / 60 + float(f(12, 17)) / 3600)
        dec = int(f(28, 29)) + int(f(31, 32)) / 60 + float(f(34, 38)) / 3600
        if f(27, 27) == "-":
            dec = -dec
        pm_ra = float(f(19, 25)) * 150 * math.cos(math.radians(dec))  # s/century -> mas/yr
        pm_dec = float(f(40, 46)) * 10  # arcsec/century -> mas/yr
        stars[int(f(1, 4))] = (int(f(167, 172) or 0), float(f(124, 128)), (
            round(ra, 8), round(dec, 8), round(pm_ra, 2), round(pm_dec, 2),
            round(float(f(*plx) or 0) * 1000, 1), float(f(*rv) or 0)))
    return stars


def entry(name, bayer, hip, hd, v, catalogue, star):
    bayer = "" if bayer == "-" else bayer
    return name, (f'    NamedStar {{\n        name: "{name}",\n        bayer: "{bayer}",\n'
                  f"        hip: {hip},\n        hd: {hd},\n        magnitude: {v!r},\n"
                  f"        catalogue: Catalogue::{catalogue},\n"
                  f"        star: j2000({', '.join(map(repr, star))}),\n    }},")


def packed_stars(path, plx, rv, names, faintest=6.0):
    """The stars to magnitude `faintest` in the units they are printed in: FK5 number -> Rust text."""
    stars = {}
    for line in open(path, encoding="latin-1"):
        def f(first, last):
            return line[first - 1:last].strip()
        if not f(1, 4) or float(f(124, 128)) > faintest:
            continue
        hd = int(f(167, 172) or 0)
        name = names.get(hd) or (f"HD {hd}" if hd else f"FK5 {int(f(1, 4))}")
        assert len(name) <= 12 and name.isascii(), name
        ra = round(((int(f(6, 7)) * 60 + int(f(9, 10))) * 60 + float(f(12, 17))) * 1000)
        dec = round(((int(f(28, 29)) * 60 + int(f(31, 32))) * 60 + float(f(34, 38))) * 100)
        values = (hd, ra, -dec if f(27, 27) == "-" else dec, round(float(f(19, 25)) * 1000),
                  round(float(f(40, 46)) * 100), round(float(f(124, 128)) * 100),
                  round(float(f(*plx) or 0) * 10000), round(float(f(*rv) or 0) * 10))
        stars[int(f(1, 4))] = f'    star(b"{name:<12}", {", ".join(map(str, values))}),'
    return stars


def main(names_path, part1, part2, boss_path, designations_path, out_path):
    columns = (part1, (139, 144), (147, 152)), (part2, (139, 145), (147, 153))
    fk5 = fk5_stars(*columns[0]) | fk5_stars(*columns[1])
    designations = {}
    for line in open(designations_path, encoding="utf-8"):
        if not line.startswith("#"):
            hd, name = line.rstrip("\n").split("\t")
            designations[int(hd)] = name
    others = packed_stars(*columns[0], designations) | packed_stars(*columns[1], designations)
    rows = []
    for line in open(names_path, encoding="utf-8"):
        if line.startswith("#"):
            continue
        name, bayer, hip, number = line.rstrip("\n").split("\t")
        hd, v, star = fk5[int(number)]
        rows.append(entry(name, bayer, hip, hd, v, "Fk5", star))
        others.pop(int(number), None)
    for name, bayer, hip, v, star in boss1910.stars(boss_path):
        rows.append(entry(name, bayer, hip, 0, v, "Boss1910", star + (0.0, 0.0)))
    rows = [text for _, text in sorted(rows)]
    with open(out_path, "w", encoding="utf-8") as out:
        out.write(
            "//! The built-in stars (generated; do not edit).\n"
            "//!\n"
            "//! Names: IAU Catalog of Star Names, IAU Working Group on Star Names,\n"
            "//! version of 2022-04-04. Positions, motions, V magnitudes, parallaxes,\n"
            "//! radial velocities and HD numbers: W. Fricke et al., *Fifth Fundamental\n"
            "//! Catalogue (FK5)*, Veröff. Astron. Rechen-Inst. Heidelberg 32 (1988) and\n"
            "//! 33 (1991), VizieR I/149A and I/175 (CfA mirror, retrieved 2026-12-16).\n"
            "//! Stars the FK5 leaves out: L. Boss, *Preliminary General Catalogue of 6188\n"
            "//! Stars for the Epoch 1900* (Carnegie Institution of Washington, 1910),\n"
            "//! brought to the FK5 system by `tools/boss1910.py`.\n"
            "//! Designations of the stars without an IAU name: Wikidata (CC0), retrieved\n"
            "//! 2026-12-19.\n"
            "//! Regenerate with `tools/gen_star_catalog.py`.\n\n"
            "#![allow(clippy::approx_constant)] // catalogue values, not constants\n\n"
            "use crate::stars::{Catalogue, NamedStar, PackedStar, j2000};\n\n"
            f"/// {len(rows)} IAU-named stars, sorted by name.\n"
            f"pub static NAMED_STARS: [NamedStar; {len(rows)}] = [\n" + "\n".join(rows) + "\n];\n\n"
            "#[allow(clippy::too_many_arguments)]\n"
            "const fn star(\n    designation: &[u8; 12],\n    hd: u32,\n    ra: u32,\n    dec: i32,\n"
            "    pm_ra: i32,\n    pm_dec: i32,\n    magnitude: i16,\n    parallax: u16,\n"
            "    radial_velocity: i16,\n) -> PackedStar {\n    PackedStar {\n        designation: *designation,\n"
            "        hd,\n        ra,\n        dec,\n        pm_ra,\n        pm_dec,\n        magnitude,\n"
            "        parallax,\n        radial_velocity,\n    }\n}\n\n"
            f"/// {len(others)} more stars of the FK5, to magnitude 6, in its order.\n"
            "#[rustfmt::skip]\n"
            f"pub(crate) static OTHER_STARS: [PackedStar; {len(others)}] = [\n"
            + "\n".join(others[k] for k in sorted(others)) + "\n];\n")
    print(f"{len(rows)} named stars and {len(others)} others")


if __name__ == "__main__":
    main(*sys.argv[1:])
