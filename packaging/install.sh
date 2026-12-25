#!/usr/bin/env bash
set -euo pipefail

package_root=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
prefix=${1:-/usr/local}
destdir=${DESTDIR:-}

if [[ "$prefix" != /* ]]; then
  echo "error: prefix must be an absolute path" >&2
  exit 2
fi
if [[ -n "$destdir" && "$destdir" != /* ]]; then
  echo "error: DESTDIR must be an absolute path" >&2
  exit 2
fi

install_root="${destdir}${prefix}"
manifest="$install_root/share/phylocore/install-manifest.txt"

install -d "$install_root/bin" \
         "$install_root/share/doc/phylocore" \
         "$install_root/share/phylocore/baseline"

install -m 0755 "$package_root/bin/phylocore" "$install_root/bin/phylocore"
install -m 0644 "$package_root/README.md" "$install_root/share/doc/phylocore/README.md"
install -m 0644 "$package_root/LICENSE" "$install_root/share/doc/phylocore/LICENSE"
install -m 0644 "$package_root/API.md" "$install_root/share/doc/phylocore/API.md"
install -m 0644 "$package_root/RELEASE_NOTES.md" "$install_root/share/doc/phylocore/RELEASE_NOTES.md"
install -m 0644 "$package_root/RELEASE_INFO.txt" "$install_root/share/doc/phylocore/RELEASE_INFO.txt"
cp -a "$package_root/share/phylocore/baseline/." "$install_root/share/phylocore/baseline/"

(
  cd "$install_root"
  {
    printf '%s\n' bin/phylocore
    printf '%s\n' share/doc/phylocore/README.md
    printf '%s\n' share/doc/phylocore/LICENSE
    printf '%s\n' share/doc/phylocore/API.md
    printf '%s\n' share/doc/phylocore/RELEASE_NOTES.md
    printf '%s\n' share/doc/phylocore/RELEASE_INFO.txt
    find share/phylocore/baseline -type f -print | sort
  } > share/phylocore/install-manifest.txt
)

echo "Installed PHYLOCORE to $install_root"
