#!/usr/bin/env bash
# Puts the final packages together from what the CI jobs compiled, checks that
# every system is in them, and tests them on this computer (Linux, x86-64).
#
#   pack.sh VERSION BUILT OUT
#
# BUILT holds the artifacts of the CI run, each in its folder. The
# repositories lie beside this one. Needs Node.js, PHP with ffi, Java, Gradle,
# Dart and Python.
set -euo pipefail
version=$1
built=$(cd "$2" && pwd)
mkdir -p "$3"
out=$(cd "$3" && pwd)
all=$(cd "$(dirname "$0")/../../.." && pwd)

expect() { # what, folder, names
  local got
  got=$(cd "$2" && find . -mindepth 1 -maxdepth 1 | sed 's#^\./##' | sort | tr '\n' ' ')
  [ "$got" = "$3 " ] || { echo "$1 has: $got, expected: $3" >&2; exit 1; }
}

collect() { # to, from...
  mkdir -p "$1"
  for folder in "${@:2}"; do cp -r "$folder/." "$1/"; done
}

echo "::group::Node.js"
cd "$all/astroeph-node"
collect prebuilds "$built"/node-*
expect Node.js prebuilds "darwin-arm64 darwin-x64 linux-arm64 linux-x64 win32-x64"
npm install --no-audit --no-fund
npx tsc -p .
npm test
npm pack --pack-destination "$out"
echo "::endgroup::"

echo "::group::WebAssembly"
cp "$built/wasm-package/astroeph-wasm-$version.tgz" "$out/"
echo "::endgroup::"

echo "::group::Python"
mkdir -p "$out/python"
for wheel in "$built"/python-*/*.whl; do
  # Those named linux_x86_64 were only for tests: PyPI wants manylinux.
  case $wheel in *-linux_*) ;; *) cp "$wheel" "$out/python/" ;; esac
done
prefix=astroeph-$version-py3-none
expect Python "$out/python" "$prefix-macosx_10_12_x86_64.whl $prefix-macosx_11_0_arm64.whl $prefix-manylinux_2_28_aarch64.whl $prefix-manylinux_2_28_x86_64.whl $prefix-win_amd64.whl"
python3 -m venv "$built/venv"
"$built/venv/bin/pip" install -q twine pytest
"$built/venv/bin/twine" check --strict "$out"/python/*
"$built/venv/bin/pip" install -q --no-index "$out/python/$prefix-manylinux_2_28_x86_64.whl"
cp -r "$all/astroeph-python/tests" "$built/python-tests"
(cd "$built" && venv/bin/python -m pytest -q python-tests)
echo "::endgroup::"

echo "::group::PHP"
cd "$all/astroeph-php"
collect prebuilt "$built"/php-linux-* "$built"/php-windows-* "$built"/php-macos-*
expect PHP prebuilt "linux-arm64 linux-x64 macos-arm64 macos-x64 windows-x64"
php -d ffi.enable=true tests/run.php
zip -qr "$out/php-prebuilt.zip" prebuilt
echo "::endgroup::"

echo "::group::Java"
cd "$all/astroeph-java"
collect prebuilt "$built"/java-*
expect Java prebuilt "android linux-arm64 linux-x64 macos-arm64 macos-x64 windows-x64"
expect Android prebuilt/android "arm64-v8a armeabi-v7a x86_64"
gradle --no-daemon build publishToMavenLocal "-Dmaven.repo.local=$built/maven"
java -cp "build/libs/astroeph-$version.jar" examples/BirthChart.java
(cd "$built/maven" && find com -name 'maven-metadata*' -delete && zip -qr "$out/maven.zip" com/astroeph)
echo "::endgroup::"

echo "::group::Dart"
cd "$all/astroeph-dart"
collect prebuilt "$built"/dart-*
expect Dart prebuilt "android-arm android-arm64 android-x64 ios-arm64 ios_simulator-arm64 ios_simulator-x64 linux-arm64 linux-x64 macos-arm64 macos-x64 windows-x64"
dart pub get
dart analyze
dart test
rm -rf .dart_tool pubspec.lock
tar czf "$out/dart.tar.gz" --exclude=.git --exclude=.github -C "$all" astroeph-dart
echo "::endgroup::"

echo "::group::Swift"
"$all/astroeph-swift/tools/release.sh" "$built" "https://github.com/Astroeph/astroeph-swift/releases/download/$version"
cp "$built"/release/CAstroEph.*.zip "$out/"
echo "::endgroup::"

cd "$out"
find . -type f ! -name SHA256SUMS | sort | xargs sha256sum > SHA256SUMS
cat SHA256SUMS
