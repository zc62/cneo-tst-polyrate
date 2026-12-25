#!/usr/bin/env bash
# Stage a clean serial build from a configured Polyrate + Gaussrate tree.
set -euo pipefail
repo=$(cd "$(dirname "$0")" && pwd)
source_root=$(cd "${1:?configured Polyrate root}" && pwd)
target=${2:?new directory for the patched build}
mkdir "$target"
cd "$target"
mkdir src exe
cp "$source_root"/src/{*.F,*.f90,Makefile,sprng_f.h} src/
cp "$source_root"/gaussrate17-B/source/{alloc_gr.f90,module_gr.f90,head_gr.F,hooks_gr.F,hooks_mdep.F} src/
sha256sum -c "$repo/patches/base.sha256"
grep -q '^GREXE' src/Makefile || { echo "Run Gaussrate configure first" >&2; exit 1; }
for patch in production "${@:3}"; do
    case "$patch" in
      production|matrix-debug|rate-debug) ;;
      *) echo "Unknown patch $patch" >&2; exit 2 ;;
    esac
    git apply --check "$repo/patches/$patch.patch"
    git apply "$repo/patches/$patch.patch"
done
cd src
sed -i '/$(F77C) -o $(GREXE)/s/$/ $(LDLIBS)/' Makefile
make -j1 ../exe/gaussrate.exe F77C="${F77C:-gfortran -std=legacy}" CC="${CC:-gcc}" LDLIBS="${LDLIBS:--llapack -lblas}"
