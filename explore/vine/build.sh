# build.sh PROGRAM...: the versions M (origin/main), P (#823), T (the first version of the new rule, 052a6249) and N (the working tree), with the counts of ../count.hpp built in, and the programs. Headers in $RX_BUILD/inc/{main,pr,old}. Each set of headers gets a directory named by its content.
set -e; cd "$(dirname "$0")"; B=$RX_BUILD/vine; I=$RX_BUILD/inc; mkdir -p "$B"
X="-std=c++17 -O3 -march=x86-64-v3 -DNDEBUG -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB -I$RX_BUILD/wdm032/include -isystem /usr/include/eigen3 -isystem /usr/local/include -pthread"
p=(); objs=()
for k in M P N T; do
  case $k in M) src=$I/main/include;; P) src=$I/pr/include;; T) src=$I/old/include;; *) src=../../include;; esac
  h=$( (cat ../count.hpp api.cpp api.hpp build.sh; echo $k; find "$src" -type f | sort | xargs cat) | md5sum | cut -c1-12); new=$B/inc_${k}_$h; objs+=("$B/${k}_$h.o")
  [ -f "$B/${k}_$h.o" ] && continue
  mkdir -p "$new"; cp -r "$src"/* "$new"/; t=$new/vinecopulib/bicop/implementation/tll.ipp
  cp ../count.hpp "$new"/count.hpp; sed -i 's|^  set_loglik(pdf(data).array().log().sum());|  if (explore::count_mode() > 0) npars_ = explore::count(explore::count_mode(), tools_stats::qnorm(grid_points), grid_points, z_data, discrete ? Eigen::MatrixXd(0.5 * (data.leftCols(2) + data.rightCols(2))) : Eigen::MatrixXd(data.leftCols(2)), B, method, weights);\n&|; 0,/^#include/s|^#include|#include <count.hpp>\n#include|' "$t"; grep -q 'explore::count(' "$t"
  g++ $X -I"$new" -Dvinecopulib=vc_$k -DAPI=api_$k -c api.cpp -o "$B/${k}_$h.o" & p+=($!)
done
for q in "$@"; do g++ $X -I../../include -c $q.cpp -o "$B/$q.o" & p+=($!); done
for q in "${p[@]}"; do wait $q; done
for q in "$@"; do g++ "$B/$q.o" "${objs[@]}" -o "$B/$q" -pthread; done; echo "built in $SECONDS s"
