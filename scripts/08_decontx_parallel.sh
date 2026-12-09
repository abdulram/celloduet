#!/usr/bin/env bash
# Run DecontX on all libraries, 4 at a time; then write sessionInfo. Requires the celloduet-r env.
set -euo pipefail
cd "$(dirname "$0")/.."
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-/opt/mm/root}
MM=${MM:-/opt/mm/micromamba}
ls data/processed/decontx_in/*.mtx | xargs -n1 basename | sed 's/\.mtx$//' | \
  xargs -P 4 -I{} "$MM" run -n celloduet-r Rscript scripts/08_decontx.R {}
"$MM" run -n celloduet-r Rscript scripts/08_decontx.R
