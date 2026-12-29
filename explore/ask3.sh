set -e; cd "$(dirname "$0")"; B=$RX_BUILD; mkdir -p out; export OMP_NUM_THREADS=1; ls $B/l1.o $B/l2.o
F="-std=c++17 -fno-access-control -O3 -march=x86-64-v3 -DNDEBUG -DTHIRD -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB -Iinc/wdm/include -isystem /usr/include/eigen3 -isystem /usr/local/include -pthread"
g++ $F -Iinc/third/include -DAPI=L_third -Dvinecopulib=lib_third -DVARIANT=2 -c lib.cpp -o $B/l3.o & p=$!; g++ $F -c ask3.cpp -o $B/ask3.o; wait $p
g++ $B/l1.o $B/l2.o $B/l3.o $B/ask3.o -o $B/ask3 -pthread; echo "built in $SECONDS s"; timeout 540 $B/ask3 14 out; echo "done $SECONDS s"
