# go.sh NAME CMD: start CMD on the workstation unless another agent takes timings there; prints the end of its log
cd "$(dirname "$0")/.."; while ssh canis-majoris 'test -e ~/rx/TIMING.lock'; do echo "timing lock, waiting"; sleep 60; done
until rx run workstation --name "$1" -- "$2" > /tmp/rx_tllbw.log 2>&1; do tail -1 /tmp/rx_tllbw.log; sleep 30; done; sleep 20
until rx status workstation -n 1 | grep -q '^state: \(done\|fail\|dead\|killed\)'; do sleep 5; done; rx status workstation -n 30 | sed -n '/^state/,$p'
