"""Generate src/generated/asteroid_table.rs: names, brightness and size of asteroids.

Usage: python3 -I tools/gen_asteroids.py sbdb.json numbers.txt src/generated/asteroid_table.rs

Input: the answer of JPL's Small-Body Database query API for all named asteroids,
https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=pdes,name,H,G,diameter,class,q,ad
&sb-kind=a&sb-ns=n&sb-cdata={"AND":["name|DF"]}
and the numbers of those wanted. The bodies that `Body` names itself are left out.
"""
import json
import sys

OWN = {2060, 1, 2, 3, 4, 5145, 136199, 90377, 136108, 136472, 50000, 90482, 7066, 10199, 433, 16, 10, 5, 1181}
# Names that `Body` already gives to something else.
TAKEN = {"cupido", "hades", "zeus", "kronos", "apollon", "admetos", "vulkanus", "poseidon", "lilith"}

answer = json.load(open(sys.argv[1], encoding="utf-8"))
assert answer["fields"][:5] == ["pdes", "name", "H", "G", "diameter"]
known = {int(r[0]): r for r in answer["data"]}
wanted = sorted({int(n) for n in open(sys.argv[2]).read().split()} - OWN)
rows = []
for number in wanted:
    if number not in known:
        continue  # has no name
    _, name, h, g, size = known[number][:5]
    assert name.lower() not in TAKEN and name.isascii() and '"' not in name, name
    # Where the database lists no G, the IAU default 0.15.
    rows.append(f'    ({number}, "{name}", {float(h)}, {float(g or 0.15)}, {float(size or 0)}),\n')

with open(sys.argv[3], "w", encoding="utf-8") as f:
    f.write("//! Asteroids of the optional data file (generated; do not edit).\n"
            "//! Source: JPL Small-Body Database, retrieved 2026-12-19.\n"
            "//! Generator: tools/gen_asteroids.py\n\n"
            "/// `(number, name, H, G, diameter in km or 0 if not known)`, by number.\n"
            f"pub(crate) static ASTEROIDS: [(i32, &str, f64, f64, f64); {len(rows)}] = [\n")
    f.writelines(rows)
    f.write("];\n")
