#!/usr/bin/env bash
set -euo pipefail

package_root=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cd "$package_root"

sha256sum -c SHA256SUMS
[[ -s API.md && -s RELEASE_NOTES.md ]]
bin/phylocore --version | grep -q '^PHYLOCORE '

work=$(mktemp -d)
trap 'rm -r "$work"' EXIT
cp share/phylocore/baseline/input.phy "$work/infile"

bin/phylocore distance "$work/infile" --model p --output "$work/distances.txt" >/dev/null
diff -u share/phylocore/baseline/expected-distances.txt "$work/distances.txt"

bin/phylocore build "$work/distances.txt" --method nj --output "$work/tree.nwk" >/dev/null
diff -u share/phylocore/baseline/expected-tree.nwk "$work/tree.nwk"

bin/phylocore fit "$work/tree.nwk" --distances "$work/distances.txt" \
  --objective fitch-margoliash --power 2 --nonnegative --output "$work/fitted.nwk" \
  >"$work/fit.log"
grep -q 'converged=yes' "$work/fit.log"
[[ -s "$work/fitted.nwk" ]]

echo "PHYLOCORE release package verification passed"
