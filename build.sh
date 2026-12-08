#!/bin/sh
# Builds the search engines. The exact engine needs GMP, e.g.: conda create -p ~/.local/opt/gmp -c conda-forge gmp
set -e
G=${GMP:-$HOME/.local/opt/gmp}
g++ -O2 -march=native -fopenmp -std=c++17 -I$G/include -o src/search src/search.cpp -L$G/lib -Wl,-rpath,$G/lib -lgmpxx -lgmp
g++ -O2 -march=native -fopenmp -std=c++17 -o src/alg src/alg.cpp
g++ -O2 -march=native -fopenmp -std=c++17 -o src/pinch src/pinch.cpp
g++ -O2 -march=native -fopenmp -std=c++17 -o bench/nearest bench/nearest.cpp
# ReferenceFinder benchmark (optional): git clone https://github.com/bugfolder/ReferenceFinder.git ext/rf-orig
S=ext/rf-orig/source
if [ -d $S/model ]; then
  g++ -O2 -std=gnu++98 -fpermissive -w -I$S/model -o bench/rfbench bench/rfbench.cpp $S/model/ReferenceFinder.cpp $S/model/parser.cpp $S/model/lexer.cpp
fi
