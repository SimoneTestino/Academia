#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
temperature=${1:?Use one of 294, 300, 306 K}
case "$temperature" in 294|300|306) ;; *) exit 2 ;; esac
mkdir -p "$root/runs"
exec "$root/../run.sh" "$root/runs/A$temperature" 0.30 active 12 --wind 0.7 --source-k 312 --ambient-k "$temperature" --tracer --end-time 120 --write-interval 10
