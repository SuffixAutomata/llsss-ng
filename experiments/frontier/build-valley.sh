#!/bin/bash
set -eu
cd "$(dirname "$0")/../.."
cmake -S . -B build/valley -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  "-DCMAKE_CXX_FLAGS=-DRLIFE_VALLEY -I$PWD/experiments/frontier"
cmake --build build/valley -j4
g++ -Isrc -O3 -std=c++20 -march=native experiments/frontier/replay.cpp -o build/valley/replay
