set -e; cd "$(dirname "$0")"; O=$RX_BUILD/out; mkdir -p $O; export OMP_NUM_THREADS=1; bash build.sh edf
timeout 500 $RX_BUILD/edf 16 known 4100 200:20 1000:8 10000:2 > $O/edf_known.csv; wc -l $O/edf_known.csv; echo "done $SECONDS s"
