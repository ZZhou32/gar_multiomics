#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project_root="$(cd "${script_dir}/../.." && pwd)"
cd "$project_root"

runner="scripts/gar_atac_rna/cluster_eigengene_go_chromvar.R"
cluster_start="${CLUSTER_START:-1}"
cluster_end="${CLUSTER_END:-24}"
max_jobs="${MAX_JOBS:-4}"
log_dir="Gar_ATAC_RNA_correlation/analysis/cluster_mean_profile_workflow/logs_parallel"

mkdir -p "$log_dir"

run_one_cluster() {
  local cluster_id="$1"
  local log_file
  log_file="$log_dir/cluster_$(printf "%02d" "$cluster_id").log"
  echo "[$(date +%F\ %T)] starting cluster ${cluster_id}"
  if CLUSTER_ID_TO_USE="$cluster_id" bash "$runner" >"$log_file" 2>&1; then
    echo "[$(date +%F\ %T)] finished cluster ${cluster_id}"
  else
    echo "[$(date +%F\ %T)] FAILED cluster ${cluster_id} (see $log_file)"
    return 1
  fi
}

echo "Running clusters ${cluster_start}-${cluster_end} with MAX_JOBS=${max_jobs}"

active_jobs=0
for cluster_id in $(seq "$cluster_start" "$cluster_end"); do
  run_one_cluster "$cluster_id" &
  active_jobs=$((active_jobs + 1))

  if (( active_jobs >= max_jobs )); then
    if ! wait -n; then
      :
    fi
    active_jobs=$((active_jobs - 1))
  fi
done

while (( active_jobs > 0 )); do
  if ! wait -n; then
    :
  fi
  active_jobs=$((active_jobs - 1))
done

failures=()
for cluster_id in $(seq "$cluster_start" "$cluster_end"); do
  log_file="$log_dir/cluster_$(printf "%02d" "$cluster_id").log"
  if [[ ! -s "$log_file" ]]; then
    failures+=("$cluster_id")
  elif rg -q "^Error:|Execution halted|FAILED cluster" "$log_file"; then
    failures+=("$cluster_id")
  fi
done

if (( ${#failures[@]} > 0 )); then
  echo "FAILED_CLUSTERS:${failures[*]}"
  exit 1
fi

echo "ALL_CLUSTERS_COMPLETED:${cluster_start}-${cluster_end}"
