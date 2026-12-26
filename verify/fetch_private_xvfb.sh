#!/usr/bin/env bash
# Download and extract the packages the desktop wizard check needs into a private directory,
# without root and without changing the system (Debian/Ubuntu package lists must be present).
# Each archive is checked against the SHA-256 of the signed package lists before extraction.
#
# Usage: fetch_private_xvfb.sh ROOT
set -euo pipefail
export LC_ALL=C.UTF-8
root=${1:?destination root}
[[ ! -e $root || -z $(ls -A "$root" 2>/dev/null) ]] || { echo "$root must be empty" >&2; exit 2; }
work=$(mktemp -d "${TMPDIR:-/tmp}/xvfb-packages.XXXXXX")
trap 'rm -rf "$work"' EXIT
cd "$work"
apt-get download xvfb xserver-common libxfont2 x11-xkb-utils twm
mkdir -p "$root"
for package in *.deb; do
    name=${package%%_*}
    # Read the whole listing: closing it early would fail under pipefail (SIGPIPE).
    expected=$(apt-cache show --no-all-versions "$name" | awk '$1 == "SHA256:" {print $2}')
    [[ $(sha256sum "$package" | cut -d' ' -f1) == "$expected" ]] || { echo "checksum mismatch: $package" >&2; exit 1; }
    dpkg -x "$package" "$root"
done
ls -l "$root/usr/bin/Xvfb" "$root/usr/bin/xkbcomp" "$root/usr/bin/twm"
