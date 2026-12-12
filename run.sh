#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
mode=${2:-normal}
case "$mode" in normal|boundary) ;; *) exit 2;; esac
case "${1:-}" in
 reference)
   "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra fixture/reference.cpp -o build/reference
   build/reference "samples/reference-$mode.csv"
   ;;
 inputs)
   "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra fixture/input.cpp -o build/input
   build/input "samples/inputs-$mode.csv"
   ;;
 bench)
   "${CXX:-clang++-14}" -std=c++17 -O2 -Wall -Wextra fixture/bench.cpp -o build/bench
   build/bench samples
   ;;
 asan)
   "${CXX:-clang++-14}" -std=c++17 -g -O1 -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie fixture/reference.cpp -o build/reference-asan
   "${CXX:-clang++-14}" -std=c++17 -g -O1 -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie fixture/input.cpp -o build/input-asan
   "${CXX:-clang++-14}" -std=c++17 -g -O1 -fsanitize=address -fno-omit-frame-pointer -fno-pie -no-pie fixture/bench.cpp -o build/bench-asan
   for kind in normal boundary; do
     ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/reference-asan "samples/reference-$kind.csv"
     ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/input-asan "samples/inputs-$kind.csv"
   done
   ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 build/bench-asan samples >/dev/null
   echo 'asan: bench+fixtures clean'
   ;;
 *) echo 'sh run.sh reference normal|boundary | sh run.sh inputs normal|boundary | sh run.sh bench | sh run.sh asan' >&2; exit 2;;
esac
