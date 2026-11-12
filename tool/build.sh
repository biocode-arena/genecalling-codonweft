#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -s caller.cpp -o caller
