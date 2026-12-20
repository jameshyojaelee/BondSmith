#!/usr/bin/env bash
# Downloads the primary mass/atomic-weight sources and regenerates src/mass_data.rs.
# Usage: tools/fetch_mass_sources.sh [download dir]
set -euo pipefail
crate="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
dl="${1:-$(mktemp -d)}"
mkdir -p "$dl"
ua="Mozilla/5.0 (compatible; bondsmith-data-fetch)"
curl -fsSL -A "$ua" -o "$dl/mass_1.mas20.txt"          https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt
curl -fsSL -A "$ua" -o "$dl/atomic-weights.htm"         https://www.ciaaw.org/atomic-weights.htm
curl -fsSL -A "$ua" -o "$dl/abridged-atomic-weights.htm" https://www.ciaaw.org/abridged-atomic-weights.htm
curl -fsSL -A "$ua" -o "$dl/isotopic-abundances.htm"    https://www.ciaaw.org/isotopic-abundances.htm
python3 -I "$crate/tools/gen_mass_tables.py" \
  "$dl/mass_1.mas20.txt" "$dl/atomic-weights.htm" "$dl/abridged-atomic-weights.htm" \
  "$dl/isotopic-abundances.htm" "$crate/src/mass_data.rs"
