#!/bin/bash
# ESM4.5 build with the online PDAF ocean coupling (example for our cluster "cmlc": Intel 2020 compilers, Intel MPI)
#   ./compile.sh        : build. Only changed sources are recompiled; the executable is always relinked
#   ./compile.sh clean  : remove all build products (to rebuild from scratch)
# Products: exec/$MACHINE-$PLATFORM/$TARGET/, executable .../esm45/esm45, log exec/compile.log
# Settings are the four variables below. MACHINE and PLATFORM select misc/tested_platforms/$MACHINE/$PLATFORM.{env,mk};
# change them to your own platform files.
MACHINE=cmlc
PLATFORM=intel2020
TARGET=prod-openmp   # GFDL default target (scratch-build.bash passes OPENMP=1 to all libraries except MOM6). Our PDAF runs used prod; prod-openmp was tested once (2-member 2-hour run, 1 atmosphere thread)
FLAVOR=esm45
# PDAF ocean data assimilation coupling: when PDAF_ROOT is set, scratch-build.bash adds -DUSE_PDAF_ocn, src/pdaf_modules
#   and the PDAF include directory and library. PDAF_ROOT is the top directory of a PDAF V3.1.3 build (https://pdaf.awi.de)
#   that contains include/ and lib/libpdaf-d.a. Here PDAF_V3.1.3 is expected next to the ESM4 top directory
#   (ESM4/ and PDAF_V3.1.3/ in the same parent directory); change the path if yours is elsewhere.
export PDAF_ROOT=$(dirname "$(cd "$(dirname "$0")/.." && pwd)")/PDAF_V3.1.3

cd "$(dirname "$0")" || exit 1
BUILD=$MACHINE-$PLATFORM/$TARGET

if [ "$1" = "clean" ]; then
    rm -rf "$MACHINE-$PLATFORM" compile.log
    echo "cleaned: exec/$MACHINE-$PLATFORM"
    exit 0
fi

# Remove the executable first so that the link step always runs (linking takes a few seconds)
rm -f "$BUILD/$FLAVOR/$FLAVOR"

../misc/scratch-build.bash -m $MACHINE -p $PLATFORM -t $TARGET -f $FLAVOR -d "$PWD" 2>&1 | tee compile.log
exit ${PIPESTATUS[0]}
