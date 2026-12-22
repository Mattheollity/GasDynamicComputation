#!/usr/bin/env bash
# Record actual compute-node information. Some containers do not expose
# /sys/devices/system/cpu, so lscpu can fail even though calculations work.
set -euo pipefail

hostname
uname -a
if ! lscpu; then
    echo "lscpu unavailable; CPU details from /proc/cpuinfo:"
    grep -m 1 -E '^(model name|Hardware)' /proc/cpuinfo || true
    echo "Available logical CPUs: $(getconf _NPROCESSORS_ONLN 2>/dev/null || echo unknown)"
fi
c++ --version
