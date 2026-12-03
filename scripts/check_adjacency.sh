#!/usr/bin/env bash
# Replay the retained adjacency study or also reconstruct it from its original sources.
set -euo pipefail

full=false
case "$#" in
  0) ;;
  1)
    case "$1" in
      --full) full=true ;;
      -h|--help)
        echo 'Usage: bash scripts/check_adjacency.sh [--full]'
        echo 'Default: verify the retained report, Rust statistics and documented CLI queries.'
        echo '--full: also fetch/check hg38, install the pinned research Python, and replay raw annotations.'
        exit 0 ;;
      *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac ;;
  *) echo 'Usage: bash scripts/check_adjacency.sh [--full]' >&2; exit 2 ;;
esac

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$script_dir/.."
study=research/atlas-adjacency
temp="$(mktemp -d)"
trap 'rm -rf -- "$temp"' EXIT

cargo build --release --locked -p genome-cli --bin helix
cargo build --release --locked -p genome-atlas --example adjacency_study
target_dir="$(cargo metadata --locked --format-version 1 --no-deps | python3 -c 'import json, sys; print(json.load(sys.stdin)["target_directory"])')"
cli="$target_dir/release/helix"
"$target_dir/release/examples/adjacency_study" "$study/counts.json" > "$temp/study.json"
cmp "$study/study.json" "$temp/study.json"
python3 "$study/verify_study.py" "$study/counts.json" "$temp/study.json"
python3 "$study/check_quickstart.py" --binary "$cli"
if [[ "$full" == false ]]; then
  exit 0
fi

source scripts/env.sh
bash scripts/setup_reference.sh
bash scripts/setup_research.sh
reference="$HELIX_TOOLS_DIR/reference/hg38.2bit"
python_replay="$HELIX_TOOLS_DIR/research-venv/bin/python"
"$cli" reference --file "$reference" --assembly GRCh38 \
  --expect-sha256 1f67aaa17a77b327738fe750ab37430a85dddf73c7d9189385ad1839259acec0 \
  atlas-adjacency > "$temp/counts.json"
cmp "$study/counts.json" "$temp/counts.json"
"$python_replay" "$study/test_verify.py"
"$python_replay" "$study/verify.py" "$reference" "$temp/counts.json" > "$temp/source-check.json"
cmp "$study/source-check.json" "$temp/source-check.json"
echo 'All retained counts and source-check results reproduced.'
