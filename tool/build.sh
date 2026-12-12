#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 matrix_builder.py
${CXX:-g++} -std=c++17 -O3 -march=native -fno-math-errno -fno-trapping-math -fopenmp -DNDEBUG main.cpp -o strandweave
