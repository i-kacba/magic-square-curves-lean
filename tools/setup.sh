#!/bin/sh
# Build the computer-algebra environment of this project in TOOLS_PREFIX (Linux x86-64).
#
#   TOOLS_PREFIX=/some/dir nice -n 19 tools/setup.sh
#
# Writes only inside TOOLS_PREFIX: a pinned micromamba binary, two conda-forge
# environments created from the explicit lockfiles next to this script, and
# wrapper scripts in TOOLS_PREFIX/bin. Rerunning it skips the parts already present.
set -eu

MICROMAMBA_VERSION=2.10.0-0
MICROMAMBA_SHA256=701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd

: "${TOOLS_PREFIX:?set TOOLS_PREFIX to the install directory}"
here=$(cd "$(dirname "$0")" && pwd -P)
mkdir -p "$TOOLS_PREFIX"
prefix=$(cd "$TOOLS_PREFIX" && pwd -P)
mkdir -p "$prefix/mamba" "$prefix/bin" "$prefix/state"

# Keep micromamba's caches inside the prefix and ignore any user .condarc/.mambarc.
# micromamba registers environments in ~/.conda unconditionally, so give it a private HOME.
mkdir -p "$prefix/state/home"
export HOME="$prefix/state/home"
export MAMBA_ROOT_PREFIX="$prefix/mamba/root"
export CONDA_PKGS_DIRS="$prefix/mamba/pkgs"
export XDG_CACHE_HOME="$prefix/state/cache"
mm=$prefix/mamba/micromamba

if [ ! -x "$mm" ]; then
  url=https://github.com/mamba-org/micromamba-releases/releases/download/$MICROMAMBA_VERSION/micromamba-linux-64
  curl -fsSL -o "$mm.tmp" "$url"
  echo "$MICROMAMBA_SHA256  $mm.tmp" | sha256sum -c -
  chmod 755 "$mm.tmp"
  mv "$mm.tmp" "$mm"
fi

# env: Sage with Singular, GAP, PARI (the version Sage pins), maxima, mwrank.
# env-pari: stand-alone PARI/GP for the command-line gp.
for spec in env:sage-linux-64.lock env-pari:pari-linux-64.lock; do
  name=${spec%%:*}
  lock=${spec#*:}
  if [ ! -d "$prefix/$name/conda-meta" ]; then
    "$mm" create --no-rc -y -q -p "$prefix/$name" --file "$here/$lock"
  fi
done

install -m 755 "$here/wrapper.sh" "$prefix/bin/_run"
for tool in sage sage-python Singular gp gap mwrank maxima; do
  ln -sfn _run "$prefix/bin/$tool"
done

"$prefix/bin/sage" --version
echo 'print(version())' | "$prefix/bin/gp" -q
echo "Tools installed in $prefix/bin"
