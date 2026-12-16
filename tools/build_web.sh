#!/bin/sh
# Build the CLI for the browser: GMP and polysolver compiled to WebAssembly with Emscripten,
# written to docs/polysolver.js and docs/polysolver.wasm beside docs/index.html (GitHub Pages).
# Needs emcc (brew install emscripten); GMP is downloaded and built once into build-wasm/gmp.
set -e
cd "$(dirname "$0")/.."
GMP_VERSION=6.3.0
OUT=build-wasm
GMP_PREFIX=$PWD/$OUT/gmp
mkdir -p $OUT/obj docs

# GMP: portable C (no assembly), static, built once
if [ ! -f $GMP_PREFIX/lib/libgmp.a ]; then
    mkdir -p $OUT/src && cd $OUT/src
    [ -f gmp-$GMP_VERSION.tar.xz ] || curl -sLO https://gmplib.org/download/gmp/gmp-$GMP_VERSION.tar.xz
    rm -rf gmp-$GMP_VERSION && tar xf gmp-$GMP_VERSION.tar.xz && cd gmp-$GMP_VERSION
    # the build-machine compiler must be the native one (configure runs its helpers here)
    CC_FOR_BUILD=cc emconfigure ./configure --disable-assembly --host=none --prefix=$GMP_PREFIX CFLAGS=-O2 > ../gmp-configure.log
    emmake make -j8 > ../gmp-make.log
    emmake make install > /dev/null
    cd ../../..
fi

# polysolver: every library source and the CLI, with the same rename map as the native build
FLAGS="-O2 -Isrc -Iinclude -include src/namespace.h -I$GMP_PREFIX/include"
OBJS=""
for f in src/*.c cli/main.c; do
    case $f in src/token_list.c|src/token_stack.c) continue;; esac
    o=$OUT/obj/$(basename ${f%.c}).o
    # recompile only what changed (any header change: rm -rf build-wasm/obj)
    if [ ! -f $o ] || [ $f -nt $o ]; then emcc $FLAGS -c $f -o $o & fi
    OBJS="$OBJS $o"
done
wait

# one module per run (callMain with the CLI's argv, then exit): a fresh instance each time, no state carried over
emcc -O2 $OBJS $GMP_PREFIX/lib/libgmp.a -o docs/polysolver.js \
    -sMODULARIZE=1 -sEXPORT_NAME=createPolysolver -sENVIRONMENT=worker \
    -sINVOKE_RUN=0 -sEXIT_RUNTIME=1 -sEXPORTED_RUNTIME_METHODS=callMain \
    -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=16MB -sINITIAL_MEMORY=64MB
ls -l docs/polysolver.js docs/polysolver.wasm
