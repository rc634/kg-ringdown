#!/usr/bin/env bash
set -euo pipefail

CXX=${CXX:-g++}
CXXFLAGS="-std=c++17 -O2 -Wall -Wextra"
OMP_FLAGS="-fopenmp"
TARGET="kg_ringdown"
SRCS="main.cpp grid.cpp level.cpp"

# try with OpenMP, fall back silently if not supported
if $CXX $CXXFLAGS $OMP_FLAGS -x c++ /dev/null -o /dev/null 2>/dev/null; then
    CXXFLAGS="$CXXFLAGS $OMP_FLAGS"
    echo "OpenMP enabled"
else
    echo "OpenMP not available, building without"
fi

echo "Building $TARGET..."
$CXX $CXXFLAGS -o $TARGET $SRCS
echo "Done: ./$TARGET"
