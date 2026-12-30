#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PORT="${PORT:-8100}"

cd "${REPO_ROOT}"
exec python3 "${REPO_ROOT}/scripts/visualization/serve_quadrotor_3d.py" \
  --binary "${REPO_ROOT}/build-2d/run_insat_nav_3d" \
  --port "${PORT}" \
  "$@"
