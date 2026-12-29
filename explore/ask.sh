# builds the three libraries and ask, then runs it; explore/inc has to hold the headers of origin/main (main), 194499b7 (pr) and wdm 0.3.2 (wdm), from git archive
set -e; cd "$(dirname "$0")"; B=$RX_BUILD; mkdir -p "$B" out; export OMP_NUM_THREADS=1
F="-std=c++17 -fno-access-control -O3 -march=x86-64-v3 -DNDEBUG -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB -Iinc/wdm/include -isystem /usr/include/eigen3 -isystem /usr/local/include -pthread"
g++ $F -Iinc/main/include -DAPI=L_main -Dvinecopulib=lib_main -DVARIANT=0 -c lib.cpp -o $B/l0.o & p0=$!
g++ $F -Iinc/pr/include -DAPI=L_pr -Dvinecopulib=lib_pr -DVARIANT=1 -c lib.cpp -o $B/l1.o & p1=$!
g++ $F -I../include -DAPI=L_new -Dvinecopulib=lib_new -DVARIANT=2 -c lib.cpp -o $B/l2.o & p2=$!
g++ $F -c ask.cpp -o $B/ask.o; wait $p0; wait $p1; wait $p2
g++ $B/l0.o $B/l1.o $B/l2.o $B/ask.o -o $B/ask -pthread; echo "built in $SECONDS s"
timeout 540 $B/ask 14 out; echo "done $SECONDS s"
