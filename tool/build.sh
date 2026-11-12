#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
flags=(-O3 -DNDEBUG -std=c++17 -pthread -static-libstdc++ -static-libgcc)
g++ "${flags[@]}" assembler.cpp -o assembler31
g++ "${flags[@]}" -DKMER51 assembler.cpp -o assembler51
g++ "${flags[@]}" merge.cpp -o merge
