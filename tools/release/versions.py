#!/usr/bin/env python3
"""The version number of every AstroEph package, which are always the same.

versions.py check VERSION FOLDER   fails if one of them has another version
versions.py set VERSION FOLDER     writes the version into all of them

FOLDER holds the repositories beside each other.
"""

import re
import sys
from pathlib import Path

NUMBER = r"\d+\.\d+\.\d+"
PLACES = [
    ("astroeph/Cargo.toml", r'^version = "(%s)"'),
    ("astroeph-c/Cargo.toml", r'^version = "(%s)"'),
    ("astroeph-c/src/interface.rs", r'VERSION: &str = "(%s)"'),
    ("astroeph-node/native/Cargo.toml", r'^version = "(%s)"'),
    ("astroeph-node/package.json", r'^  "version": "(%s)"'),
    ("astroeph-wasm/package.json", r'^  "version": "(%s)"'),
    ("astroeph-python/pyproject.toml", r'^version = "(%s)"'),
    ("astroeph-java/native/Cargo.toml", r'^version = "(%s)"'),
    ("astroeph-java/build.gradle.kts", r'^version = "(%s)"'),
    ("astroeph-dart/pubspec.yaml", r"^version: (%s)$"),
    ("astroeph-swift/tools/bundle-info.sh", r'"version": "(%s)"'),
]


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("check", "set"):
        sys.exit(__doc__)
    action, version, folder = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    if not re.fullmatch(NUMBER, version):
        sys.exit(f"{version} is not a version like 1.2.3")
    wrong = 0
    for name, pattern in PLACES:
        text = (folder / name).read_text(encoding="utf-8")
        found = list(re.finditer(pattern % NUMBER, text, re.MULTILINE))
        if len(found) != 1:
            sys.exit(f"{name}: expected one version number, found {len(found)}")
        start, end = found[0].span(1)
        if action == "set":
            (folder / name).write_text(text[:start] + version + text[end:], encoding="utf-8")
        elif text[start:end] != version:
            wrong += 1
            print(f"{name} has version {text[start:end]}, not {version}", file=sys.stderr)
    sys.exit(1 if wrong else 0)


main()
