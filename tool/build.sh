#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/build"

# Build HelixCall with native SIMD and full optimization
CXX="${CXX:-g++}"
CXXFLAGS="-O3 -std=c++20 -pthread -fno-exceptions -fno-rtti -Wall -Wextra -Wno-unused-parameter"

# Add -march=native if supported by compiler
if "$CXX" -march=native -x c++ -c -o /dev/null - <<< "int main(){return 0;}" 2>/dev/null; then
    CXXFLAGS="$CXXFLAGS -march=native"
fi

"$CXX" $CXXFLAGS -I"$DIR/src" "$DIR/src/main.cpp" -o "$DIR/build/helixcall"
