#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$root/gas-cases"
for spec in 'W04-T312 0.4 312' 'W07-T312 0.7 312' 'W12-T312 1.2 312' 'W07-T300 0.7 300'; do
    read -r name wind temperature <<< "$spec"
    "$root/run.sh" "$root/gas-cases/$name" 0.15 active 6 --wind "$wind" --source-k "$temperature" --tracer
done
