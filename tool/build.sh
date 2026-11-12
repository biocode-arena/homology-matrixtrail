#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
c++ -std=c++17 -O3 -DNDEBUG -march=native -fopenmp -static-libstdc++ -static-libgcc search.cpp -o homology_search
