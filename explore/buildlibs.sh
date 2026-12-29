# buildlibs.sh PROGRAM: the libraries and PROGRAM. $RX_BUILD/inc/{main,pr,old} hold the headers of origin/main, 194499b7 and 052a6249
set -e; cd "$(dirname "$0")"; B=$RX_BUILD; P=${1:-cmp}
[ -d $B/wdm032 ] || cp -r ~/rx/vinecopulib/wt-tll-stability/build/hd/wdm032 $B/wdm032
F="-std=c++17 -fno-access-control -O3 -march=x86-64-v3 -DNDEBUG -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB -I$B/wdm032/include -isystem /usr/include/eigen3 -isystem /usr/local/include -pthread"
lib() { g++ $F -I$2/include -DAPI=L_$1 -Dvinecopulib=lib_$1 -DVARIANT=$3 -c lib.cpp -o $B/L_$1.o; }
p=(); for a in "main $B/inc/main 0" "pr $B/inc/pr 1" "old $B/inc/old 2"; do set -- $a; [ $B/L_$1.o -nt lib.cpp ] && [ $B/L_$1.o -nt lib.hpp ] || { lib $a & p+=($!); }; done
lib new .. 3 & p+=($!); g++ $F -I../include -c $P.cpp -o $B/$P.o & p+=($!); for q in "${p[@]}"; do wait $q; done
g++ $B/L_{main,pr,old,new}.o $B/$P.o -o $B/$P -pthread; echo "built in $SECONDS s"
