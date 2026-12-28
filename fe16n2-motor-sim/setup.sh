#!/usr/bin/env bash
# Rebuilds the whole toolchain on a clean Ubuntu 24.04 machine. Safe to run again.
set -euo pipefail
cd "$(dirname "$0")"
source versions.env
TOOLS="${FE16N2_TOOLS:-/opt/fe16n2}"
JOBS="$(nproc)"

apt-get update -qq
apt-get install -y -qq --no-install-recommends \
  g++ cmake ninja-build git python3-venv \
  libsuitesparse-dev libopenblas-dev libmetis-dev \
  libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1 libgomp1 >/dev/null

mkdir -p "$TOOLS"
if [ ! -d "$TOOLS/mfem-src/.git" ]; then
  git clone -q "$MFEM_REPO" "$TOOLS/mfem-src"
fi
git -C "$TOOLS/mfem-src" checkout -q --detach "$MFEM_COMMIT"

cmake -G Ninja -S "$TOOLS/mfem-src" -B "$TOOLS/mfem-build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$TOOLS/mfem" \
  -DMFEM_USE_SUITESPARSE=ON -DMFEM_USE_LAPACK=ON \
  -DMFEM_ENABLE_EXAMPLES=OFF -DMFEM_ENABLE_MINIAPPS=OFF >"$TOOLS/mfem-configure.log"
ninja -C "$TOOLS/mfem-build" -j "$JOBS" install >"$TOOLS/mfem-build.log"

[ -x "$TOOLS/venv/bin/python" ] || python3 -m venv "$TOOLS/venv"
"$TOOLS/venv/bin/pip" install -q --disable-pip-version-check "gmsh==$GMSH_VERSION" "numpy==$NUMPY_VERSION" "scipy==$SCIPY_VERSION"
echo "Toolchain ready in $TOOLS"
