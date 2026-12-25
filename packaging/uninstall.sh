#!/usr/bin/env bash
set -euo pipefail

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

if [[ ! -f "$manifest" ]]; then
  echo "error: no PHYLOCORE installation manifest found at $manifest" >&2
  exit 1
fi

while IFS= read -r relative_path; do
  [[ -n "$relative_path" ]] || continue
  case "$relative_path" in
    /*|*..*) echo "error: unsafe manifest entry: $relative_path" >&2; exit 1 ;;
  esac
  rm -f "$install_root/$relative_path"
done < "$manifest"

rm -f "$manifest"
rmdir --ignore-fail-on-non-empty \
  "$install_root/share/phylocore/baseline" \
  "$install_root/share/phylocore" \
  "$install_root/share/doc/phylocore" \
  "$install_root/bin" 2>/dev/null || true

echo "Uninstalled PHYLOCORE from $install_root"
