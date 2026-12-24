"""Generate src/generated/constellation_table.rs: the official constellation boundaries.

Usage: python3 -I tools/gen_constellations.py data.dat src/generated/constellation_table.rs

Input: https://vizier.cfa.harvard.edu/VizieR/ftp/cats/VI/42/data.dat
(N. G. Roman, PASP 99, 695 (1987): the boundaries of E. Delporte, 1930, equinox 1875,
from north to south). Only the table is used, not the programs beside it.
"""
import sys

NAMES = """And Andromeda|Ant Antlia|Aps Apus|Aqr Aquarius|Aql Aquila|Ara Ara|Ari Aries|Aur Auriga
Boo Boötes|Cae Caelum|Cam Camelopardalis|Cnc Cancer|CVn Canes Venatici|CMa Canis Major
CMi Canis Minor|Cap Capricornus|Car Carina|Cas Cassiopeia|Cen Centaurus|Cep Cepheus|Cet Cetus
Cha Chamaeleon|Cir Circinus|Col Columba|Com Coma Berenices|CrA Corona Australis
CrB Corona Borealis|Crv Corvus|Crt Crater|Cru Crux|Cyg Cygnus|Del Delphinus|Dor Dorado|Dra Draco
Equ Equuleus|Eri Eridanus|For Fornax|Gem Gemini|Gru Grus|Her Hercules|Hor Horologium|Hya Hydra
Hyi Hydrus|Ind Indus|Lac Lacerta|Leo Leo|LMi Leo Minor|Lep Lepus|Lib Libra|Lup Lupus|Lyn Lynx
Lyr Lyra|Men Mensa|Mic Microscopium|Mon Monoceros|Mus Musca|Nor Norma|Oct Octans|Oph Ophiuchus
Ori Orion|Pav Pavo|Peg Pegasus|Per Perseus|Phe Phoenix|Pic Pictor|Psc Pisces
PsA Piscis Austrinus|Pup Puppis|Pyx Pyxis|Ret Reticulum|Sge Sagitta|Sgr Sagittarius|Sco Scorpius
Scl Sculptor|Sct Scutum|Ser Serpens|Sex Sextans|Tau Taurus|Tel Telescopium|Tri Triangulum
TrA Triangulum Australe|Tuc Tucana|UMa Ursa Major|UMi Ursa Minor|Vel Vela|Vir Virgo|Vol Volans
Vul Vulpecula"""

names = [n.split(" ", 1) for n in NAMES.replace("\n", "|").split("|")]
assert len(names) == 88
index = {a: i for i, (a, _) in enumerate(names)}

rows = []
for line in open(sys.argv[1], encoding="ascii"):
    low, up, dec, name = line.split()
    # Printed to 0.0001 h and degrees; the boundaries are whole seconds and arcminutes.
    row = [float(low) * 3600, float(up) * 3600, float(dec) * 60]
    assert all(abs(x - round(x)) < 0.19 for x in row), line
    rows.append([round(x) for x in row] + [index[name]])
assert len(rows) == 357 and {r[3] for r in rows} == set(range(88))
assert all(a[2] >= b[2] for a, b in zip(rows, rows[1:]))

with open(sys.argv[2], "w", encoding="utf-8") as f:
    f.write('''//! The constellations and their boundaries (generated; do not edit).
//!
//! E. Delporte, *Délimitation scientifique des constellations* (Cambridge
//! 1930, for the IAU), as arranged by N. G. Roman, *PASP* 99, 695 (1987),
//! VizieR VI/42 (CfA mirror, retrieved 2026-12-19).
//! Regenerate with `tools/gen_constellations.py`.

use crate::constellations::Constellation;

/// The 88 constellations, sorted by name.
pub static CONSTELLATIONS: [Constellation; 88] = [
''')
    for a, n in names:
        f.write(f'    Constellation {{ name: "{n}", abbreviation: "{a}" }},\n')
    f.write('''];

/// Southern boundaries from north to south, equator and equinox of 1875:
/// from and to right ascension (seconds of time), declination (arcminutes),
/// and the constellation north of it.
pub static BOUNDARIES: [(u32, u32, i16, u8); 357] = [
''')
    for r in rows:
        f.write(f"    ({r[0]}, {r[1]}, {r[2]}, {r[3]}),\n")
    f.write("];\n")
