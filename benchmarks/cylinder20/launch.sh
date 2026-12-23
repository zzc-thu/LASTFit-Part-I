#!/bin/bash
# Executed by srun separately on every rank. Never inherit a login-node hostname.
set -euo pipefail
host=$(hostname -s)
cpu=$(awk '/^Cpus_allowed_list/ {print $2}' /proc/self/status)
[[ $cpu =~ ^[0-9]+$ ]] || { echo "Expected exactly one CPU, got $cpu on $host" >&2; exit 3; }
socket=$(cat "/sys/devices/system/cpu/cpu$cpu/topology/physical_package_id")
echo "$SLURM_PROCID $host $cpu $socket" > "rank.$SLURM_PROCID"
if [[ $SLURM_LOCALID == 0 ]]; then
  grep -Eq '^model name.*8358' /proc/cpuinfo || { echo "Expected Intel 8358 on $host" >&2; exit 3; }
  { hostname -s; grep -m1 'model name' /proc/cpuinfo; grep -E '^Mem(Total|Available):' /proc/meminfo; } > "node.$host"
fi
exec "$1"
