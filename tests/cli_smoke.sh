#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: $0 /path/to/phylocore" >&2
  exit 2
fi

bin=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

"$bin" --version | grep -q '^PHYLOCORE '

cat > "$work/aligned.fasta" <<'EOF'
>a
ACGTACGTACGTACGTACGT
>b
ACGTACGTACGTACGTACGA
>c
ACGTACGTACGTACGTTCGT
>d
ACGTTCGTACGTACGTTCGA
EOF

"$bin" distance "$work/aligned.fasta" --model p --output "$work/distances.txt" >/dev/null
"$bin" build "$work/distances.txt" --method nj --output "$work/tree.nwk" >/dev/null
"$bin" build "$work/distances.txt" --method dynamic-nj --output "$work/dynamic-nj.nwk" >/dev/null
"$bin" build "$work/distances.txt" --method bionj --output "$work/bionj.nwk" >/dev/null
"$bin" build "$work/distances.txt" --method upgma --output "$work/upgma.nwk" >/dev/null
"$bin" fit "$work/tree.nwk" --distances "$work/distances.txt" \
  --objective fitch-margoliash --power 2 --nonnegative --output "$work/fitted.nwk" \
  >"$work/fit.log"
"$bin" fit "$work/upgma.nwk" --distances "$work/distances.txt" --search nni \
  --output "$work/searched.nwk" >"$work/search.log"
grep -q 'local_optimum=yes' "$work/search.log"
[[ -s "$work/searched.nwk" ]]
"$bin" fit "$work/upgma.nwk" --distances "$work/distances.txt" --search spr \
  --output "$work/spr.nwk" >"$work/spr.log"
grep -q 'local_optimum=yes' "$work/spr.log"
[[ -s "$work/spr.nwk" ]]
"$bin" bootstrap "$work/aligned.fasta" --model phylip-k80 --method nj \
  --replicates 10 --seed 42 --output-dir "$work/bootstrap" >/dev/null
"$bin" bootstrap "$work/aligned.fasta" --model phylip-k80 --method nj \
  --replicates 10 --seed 42 --output-dir "$work/bootstrap-repeat" >/dev/null
"$bin" consensus "$work/bootstrap/trees.nwk" --method majority \
  --output "$work/majority.nwk" --support-output "$work/support.tsv" >/dev/null
"$bin" consensus "$work/bootstrap/trees.nwk" --method strict \
  --output "$work/strict.nwk" >/dev/null
"$bin" treedist "$work/bootstrap/trees.nwk" --metric rf \
  --output "$work/rf.txt" >/dev/null
"$bin" treedist "$work/bootstrap/trees.nwk" --metric weighted-rf --normalized \
  --output "$work/weighted-rf-normalized.txt" >/dev/null

[[ $(grep -c ';$' "$work/bootstrap/trees.nwk") -eq 10 ]]
[[ -s "$work/bootstrap/metadata.json" ]]
grep -q '"valid_replicates": 10' "$work/bootstrap/metadata.json"
grep -q '"failed_replicates": 0' "$work/bootstrap/metadata.json"
grep -q '^# phylocore_split_support v1$' "$work/bootstrap/support.tsv"
# Masks depend on the taxon order of the source, so compare the support values only.
diff <(tail -n +4 "$work/bootstrap/support.tsv" | cut -f2 | sort) \
     <(tail -n +4 "$work/support.tsv" | cut -f2 | sort)
grep -Eq '"input_sha256": "[0-9a-f]{64}"' "$work/bootstrap/metadata.json"
for method in nj dynamic-nj bionj upgma; do
  "$bin" bootstrap "$work/aligned.fasta" --model phylip-k80 --method "$method" \
    --replicates 2 --seed 42 --output-dir "$work/bootstrap-$method" >/dev/null
  if ! grep -q "\"method\": \"$method\"" "$work/bootstrap-$method/metadata.json"; then
    echo "bootstrap metadata does not record method $method" >&2
    exit 1
  fi
done
cmp "$work/bootstrap/trees.nwk" "$work/bootstrap-repeat/trees.nwk"
cmp "$work/bootstrap/consensus.nwk" "$work/bootstrap-repeat/consensus.nwk"
cmp "$work/bootstrap/metadata.json" "$work/bootstrap-repeat/metadata.json"
[[ -s "$work/tree.nwk" && -s "$work/dynamic-nj.nwk" && -s "$work/bionj.nwk" && -s "$work/upgma.nwk" ]]
[[ -s "$work/fitted.nwk" ]]
grep -q 'converged=yes' "$work/fit.log"
[[ -s "$work/majority.nwk" && -s "$work/strict.nwk" ]]
[[ -s "$work/support.tsv" ]]
grep -q '^# phylocore_split_support v1$' "$work/support.tsv"
grep -q '^10$' "$work/rf.txt"
grep -q '^10$' "$work/weighted-rf-normalized.txt"

grep -q '^4$' "$work/distances.txt"
grep -q '^a .*0.05' "$work/distances.txt"

# C occurs once, so some replicates lose it and F84 is undefined for them only.
cat > "$work/rare-base.fasta" <<'EOF'
>a
AAGGCTAAGGT
>b
AAGGTTAAGAT
>c
AGGGTTAAGGT
>d
AAGGTAAAGGT
EOF
"$bin" bootstrap "$work/rare-base.fasta" --model f84 --replicates 40 --seed 1 \
  --output-dir "$work/rare-base" >/dev/null
grep -Eq '"failed_replicates": [1-9]' "$work/rare-base/metadata.json"
grep -Eq '"valid_replicates": [1-9]' "$work/rare-base/metadata.json"

cat > "$work/missing-distances.txt" <<'EOF'
4
a 0 1 nan 2
b 1 0 2 2
c nan 2 0 1
d 2 2 1 0
EOF
echo '((a:1,b:1):1,c:1,d:1);' > "$work/missing-tree.nwk"
"$bin" fit "$work/missing-tree.nwk" --distances "$work/missing-distances.txt" \
  --output "$work/missing-fitted.nwk" >"$work/missing.log"
grep -q 'observations=5 converged=yes' "$work/missing.log"
"$bin" build <(cat "$work/distances.txt") --method nj --output "$work/piped.nwk" >/dev/null
cmp "$work/piped.nwk" "$work/tree.nwk"

cat > "$work/no-overlap.fasta" <<'EOF'
>a
AAAA
>b
NNNN
EOF
if "$bin" distance "$work/no-overlap.fasta" --model p --output "$work/invalid.txt" \
    >"$work/invalid.log" 2>&1; then
  echo "expected no-overlap distance to fail" >&2
  exit 1
fi
grep -q 'undefined or saturated' "$work/invalid.log"

if "$bin" distance "$work/aligned.fasta" --model p --unknown-option value \
    --output "$work/unknown-option.txt" >"$work/unknown-option.log" 2>&1; then
  echo "expected unknown CLI option to fail" >&2
  exit 1
fi
grep -q 'unknown option for distance: --unknown-option' "$work/unknown-option.log"

cat > "$work/duplicate-distances.txt" <<'EOF'
3
a 0 1 2
a 1 0 3
b 2 3 0
EOF
if "$bin" build "$work/duplicate-distances.txt" --method nj \
    --output "$work/duplicate.nwk" >"$work/duplicate.log" 2>&1; then
  echo "expected duplicate distance labels to fail" >&2
  exit 1
fi
grep -q 'duplicate distance matrix label: a' "$work/duplicate.log"

echo "PHYLOCORE CLI smoke test passed"
