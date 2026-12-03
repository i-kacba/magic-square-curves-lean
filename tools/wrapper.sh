#!/bin/sh
# Run one tool from the conda environment that setup.sh built.
# Installed as PREFIX/bin/_run; every tool name in PREFIX/bin is a symlink to it,
# and the name it was called by selects the program (sage-python -> python).
set -eu
prefix=$(cd "$(dirname "$0")/.." && pwd -P)
name=$(basename "$0")
env=env
case $name in
  sage-python) name=python ;;
  gp) env=env-pari ;;   # stand-alone PARI, newer than the one Sage pins
esac
# Keep every cache, history and config file inside the prefix, never in the real
# home directory (GAP writes ~/.gap_hist, micromamba ~/.conda/environments.txt).
state=$prefix/state
mkdir -p "$state/home"
export HOME="$state/home"
export MAMBA_ROOT_PREFIX="$prefix/mamba/root"
export DOT_SAGE="$state/sage" IPYTHONDIR="$state/ipython" MPLCONFIGDIR="$state/matplotlib"
export XDG_CACHE_HOME="$state/cache" XDG_CONFIG_HOME="$state/config" XDG_DATA_HOME="$state/data"
# Single-threaded unless the caller asks otherwise.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
exec "$prefix/mamba/micromamba" run -p "$prefix/$env" "$name" "$@"
