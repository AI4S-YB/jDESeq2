#!/usr/bin/env bash
# Run a command inside a private user + mount namespace in which packages that were merely
# extracted (dpkg -x, no root) behave like an installed X server:
#   /usr/bin/xkbcomp appears through an overlay on /usr/bin, and /tmp/.X11-unix is a private
#   1777 directory (WSLg's is shared and mode 0777, so a user X server cannot bind a socket).
# Nothing is installed and no path outside this namespace is modified.
#
# Usage: desktop_xvfb_namespace.sh ROOT CMD...   (ROOT: see fetch_private_xvfb.sh)
set -euo pipefail
root=${1:?private package root}; shift
[[ -x $root/usr/bin/Xvfb && -x $root/usr/bin/xkbcomp ]] || {
    echo "missing Xvfb or xkbcomp under $root" >&2; exit 2; }
state=$(mktemp -d /tmp/deseq-xvfb-ns.XXXXXX)
trap 'rm -rf "$state"' EXIT
mkdir "$state/upper" "$state/work" "$state/x11u"
chmod 1777 "$state/x11u"
cp "$root/usr/bin/xkbcomp" "$state/upper/xkbcomp"
export LD_LIBRARY_PATH="$root/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
unshare --user --map-root-user --mount --propagation private bash -c '
  set -e
  mount -t overlay overlay -o "lowerdir=/usr/bin,upperdir='$state'/upper,workdir='$state'/work" /usr/bin
  mount --bind "'"$state"'/x11u" /tmp/.X11-unix
  exec "$@"' namespace "$@"
