#!/bin/sh
# needs GMP: conda create -p ~/.local/opt/gmp -c conda-forge gmp
G=$HOME/.local/opt/gmp
g++ -O2 -march=native -fopenmp -std=c++17 -I$G/include -o src/search src/search.cpp -L$G/lib -Wl,-rpath,$G/lib -lgmpxx -lgmp
