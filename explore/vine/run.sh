# run.sh NAME LIMIT COUNTS VERS MODE N REPS CONFIGS SETS (CONFIGS: ALL, TLL, IND or a list): one output file per count, $RX_BUILD/out/NAME_c<count>.csv, LIMIT seconds each
set -e; cd "$(dirname "$0")"; bash build.sh vsim; O=$RX_BUILD/out; mkdir -p $O; export DATA=$RX_BUILD/data OMP_NUM_THREADS=1
A=all:constant:aic,all:constant:bic,all:constant:mbicv; T=tll:constant:aic,tll:linear:aic,tll:quadratic:aic; I=; for m in constant linear quadratic; do I=$I,ti:$m:aic,ti:$m:bic,ti:$m:mbicv,tll:$m:mbicv+trunc,tll:$m:mbicv+thr; done; I=${I#,}; c=${8/ALL/$A}; c=${c/TLL/$T}; c=${c/IND/$I}
for k in ${3//,/ }; do TLLCOUNT=$k VERS=$4 $RX_BUILD/vine/vsim 16 $5 5 $6 $7 $c $9 $2 > $O/$1_c$k.csv; done; echo "done $SECONDS s"
