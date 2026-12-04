#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$root/cases"
"$root/run.sh" "$root/cases/coarse-active" 0.30 active
"$root/run.sh" "$root/cases/fine-active" 0.15 active
"$root/run.sh" "$root/cases/fine-passive" 0.15 passive
"$root/run.sh" "$root/cases/coarse-tall" 0.30 active 12
