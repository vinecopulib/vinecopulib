export OMP_NUM_THREADS=1; set -e; bash "$(dirname "$0")/build.sh" sim; "$@"; echo "done $SECONDS s"
