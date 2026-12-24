#!/usr/bin/env bash
# Signs the Java and Android packages and publishes them on Maven Central.
#
#   maven.sh VERSION maven.zip
#
# Environment: MAVEN_USERNAME and MAVEN_PASSWORD (a token of
# central.sonatype.com), GPG_KEY (the signing key as text), GPG_PASSPHRASE.
set -euo pipefail
version=$1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
if curl -sfo /dev/null "https://repo1.maven.org/maven2/com/astroeph/astroeph/$version/astroeph-$version.pom"; then
  echo "$version is already on Maven Central"
  exit
fi

export GNUPGHOME=$work/gnupg
mkdir -m 700 "$GNUPGHOME"
gpg --batch --quiet --import <<< "$GPG_KEY"
unzip -q "$2" -d "$work/files"
cd "$work/files"
find com -type f | while read -r file; do
  gpg --batch --quiet --pinentry-mode loopback --passphrase-fd 3 --armor --detach-sign "$file" 3<<< "$GPG_PASSPHRASE"
  gpg --batch --quiet --verify "$file.asc" "$file"
  md5sum "$file" | cut -d ' ' -f 1 | tr -d '\n' > "$file.md5"
  sha1sum "$file" | cut -d ' ' -f 1 | tr -d '\n' > "$file.sha1"
done
zip -qr "$work/bundle.zip" com

api=https://central.sonatype.com/api/v1/publisher
# In a file, so that the token is not among the arguments of a command.
printf 'header = "Authorization: Bearer %s"\n' \
  "$(printf '%s:%s' "$MAVEN_USERNAME" "$MAVEN_PASSWORD" | base64 -w 0)" > "$work/login"
id=$(curl -sSf --config "$work/login" -F "bundle=@$work/bundle.zip" \
  "$api/upload?name=astroeph-$version&publishingType=AUTOMATIC")
echo "Deployment $id"
for _ in $(seq 60); do
  answer=$(curl -sS --retry 3 --config "$work/login" -X POST "$api/status?id=$id")
  state=$(jq -r .deploymentState <<< "$answer")
  echo "$state"
  case $state in
    PUBLISHING | PUBLISHED) exit ;;
    FAILED) jq .errors <<< "$answer"; exit 1 ;;
  esac
  sleep 10
done
echo "Maven Central has not checked it within 10 minutes" >&2
exit 1
