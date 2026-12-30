#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BIN="${REPO_ROOT}/build-2d/run_insat_nav_3d"
THREADS="${THREADS:-8}"
GAMMA="${GAMMA:-100}"

SCENES=(
  custom_maze
  scene_slalom
  scene_double_wall
  scene_forest
  scene_windows_cylinders
  scene_gauntlet
  scene_canyon
  scene_urban
)

for s in "${SCENES[@]}"; do
  cfg="${REPO_ROOT}/configs/scenes/${s}.cfg"
  echo "=== ${s} ==="
  "${BIN}" --config "${cfg}" --pinsat --threads "${THREADS}" --gamma "${GAMMA}" || true
  "${BIN}" --config "${cfg}" --pinsat --threads "${THREADS}" --gamma "${GAMMA}" --hop-time || true
done
