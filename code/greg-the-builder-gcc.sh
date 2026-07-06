#!/usr/bin/env bash
set -euo pipefail

CXX=/usr/local/opt/gcc/bin/g++-15
CXXFLAGS="-std=c++17 -O2 -Wall -Wextra -fopenmp"
TARGET="kg_ringdown"
SRCS="main.cpp grid.cpp level.cpp"

echo "Building $TARGET with GCC + OpenMP..."
$CXX $CXXFLAGS -o $TARGET $SRCS
echo "Done: ./$TARGET"
