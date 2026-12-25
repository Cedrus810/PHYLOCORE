#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

cat > "$work/infile" <<'EOF'
4 20
a         ACGTACGTACGTACGTACGT
b         ACGTACGTACGTACGTACGA
c         ACGTACGTACGTACGTTCGT
d         ACGTTCGTACGTACGTTCGA
EOF

cd "$work"

# Use sequential input: classic PHYLIP names occupy ten columns.
printf 'I\nY\n' | "$root/upstream/exe/dnadist" > dnadist.log 2>&1

cat > expected-distances.txt <<'EOF'
    4
a          0.000000 0.053035 0.053158 0.183095
b          0.053035 0.000000 0.113409 0.113409
c          0.053158 0.113409 0.000000 0.113705
d          0.183095 0.113409 0.113705 0.000000
EOF

diff -u expected-distances.txt outfile

# neighbor truncates its default outfile, so give it a separate input copy.
cp outfile distances.txt
cp distances.txt infile
printf 'R\nY\n' | "$root/upstream/exe/neighbor" > neighbor.log 2>&1

expected_tree='(c:0.02432,(b:0.02412,d:0.08929):0.03253,a:0.02883);'
actual_tree=$(cat outtree)
if [[ "$actual_tree" != "$expected_tree" ]]; then
  printf 'Unexpected tree:\n  actual:   %s\n  expected: %s\n' \
    "$actual_tree" "$expected_tree" >&2
  exit 1
fi

printf 'PHYLIP dnadist -> neighbor smoke test passed.\n'
printf 'Distance matrix:\n'
cat distances.txt
printf 'Tree: %s\n' "$actual_tree"
