# build.sh PROGRAM...: compile explore/PROGRAM.cpp into $RX_BUILD
set -e
cd "$(dirname "$0")"; mkdir -p "$RX_BUILD"
W=$(ls -d ~/rx/vinecopulib/wt-tll-stability/build/hd/wdm032 | head -1); [ -d "$RX_BUILD/wdm032" ] || cp -r "$W" "$RX_BUILD/wdm032"
F="-std=c++17 -fno-access-control -O3 -march=x86-64-v3 -DNDEBUG -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB -I../include -I$RX_BUILD/wdm032/include -isystem /usr/include/eigen3 -isystem /usr/local/include -pthread"
for p in "$@"; do [ "$RX_BUILD/$p" -nt $p.cpp ] && [ "$RX_BUILD/$p" -nt curve.hpp ] && [ "$RX_BUILD/$p" -nt held.hpp ] && [ "$RX_BUILD/$p" -nt held3.hpp ] || g++ $F $p.cpp -o "$RX_BUILD/$p"; done; echo "built in $SECONDS s"
