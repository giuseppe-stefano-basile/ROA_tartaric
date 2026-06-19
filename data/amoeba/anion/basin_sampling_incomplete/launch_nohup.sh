#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
setsid bash ./launch_campaign.sh > basin_sampling.nohup.log 2>&1 < /dev/null &
echo $! > basin_sampling.pid
echo "Launched basin-sampling campaign PID $(cat basin_sampling.pid)"
