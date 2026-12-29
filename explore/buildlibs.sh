# the three libraries and cmp; inc/main and inc/pr are the headers of origin/main and of 194499b7
set -e; cd "$(dirname "$0")"; B=$RX_BUILD
F="-std=c++17 -fno-access-control -O3 -march=x86-64-v3 -DNDEBUG -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB -I$B/wdm032/include -isystem /usr/include/eigen3 -isystem /usr/local/include -pthread"
[ -f $B/l0.o ] || g++ $F -I$B/inc/main/include -DAPI=L_main -Dvinecopulib=lib_main -DVARIANT=0 -c lib.cpp -o $B/l0.o & [ -f $B/l1.o ] || g++ $F -I$B/inc/pr/include -DAPI=L_pr -Dvinecopulib=lib_pr -DVARIANT=1 -c lib.cpp -o $B/l1.o &
g++ $F -I../include -DAPI=L_new -Dvinecopulib=lib_new -DVARIANT=2 -c lib.cpp -o $B/l2.o & g++ $F -I../include -c cmp.cpp -o $B/cmp.o & wait
g++ $B/l0.o $B/l1.o $B/l2.o $B/cmp.o -o $B/cmp -pthread; echo "built in $SECONDS s"
