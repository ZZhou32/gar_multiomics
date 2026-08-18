#!/usr/bin/env bash
set -euo pipefail

# Non-interactive wrapper for the current interactive cluster workflow.
# Usage:
#   CLUSTER_ID_TO_USE=3 bash scripts/gar_atac_rna/cluster_eigengene_go_chromvar.R

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project_root="$(cd "${script_dir}/../.." && pwd)"
workflow_script="$project_root/scripts/gar_atac_rna/cluster_eigengene_go_chromvar_interactive.R"

if [[ -f "$HOME/.bashrc" ]]; then
  # shellcheck disable=SC1090
  source "$HOME/.bashrc"
fi

if ! declare -F use_r_amr186 >/dev/null 2>&1; then
  if ! type module >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source /etc/profile
  fi

  use_r_amr186() {
    if ! type module >/dev/null 2>&1; then
      echo "module command is unavailable in this shell" >&2
      return 1
    fi

    module purge
    module load R/4.3.2-gfbf-2023a
    module load GSL/2.7-GCC-12.3.0
    export R_LIBS_USER="$HOME/R/4.3-amr186-clean"
    mkdir -p "$R_LIBS_USER"
  }
fi

use_r_amr186

export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp/${USER}-r-cache}"
mkdir -p "$XDG_CACHE_HOME"

export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE
unset RENV_PROJECT

# chromVAR's DirichletMultinomial dependency needs libgsl at runtime.
export LD_LIBRARY_PATH="/opt/software-current/2023.06/x86_64/generic/software/GSL/2.7-GCC-12.3.0/lib:${LD_LIBRARY_PATH:-}"

if [[ ! -f "$workflow_script" ]]; then
  echo "Workflow script not found: $workflow_script" >&2
  exit 1
fi

cd "$project_root"
export PROJECT_ROOT="$project_root"
export GAR_ATAC_RNA_CORRELATION_ROOT="/mnt/research/FishEvoDevoGeno/gar_multiomics/Gar_ATAC_RNA_correlation"
Rscript --vanilla -e "source(\"$workflow_script\")"
