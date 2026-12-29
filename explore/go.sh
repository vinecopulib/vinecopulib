# go.sh NAME CMD: start CMD on the workstation once a CPU block is free and nobody takes timings there; prints the end of its log
cd "$(dirname "$0")/.."; L=$(mktemp)
while :; do
  if ssh canis-majoris 'test -e ~/rx/TIMING.lock'; then echo "$(date +%T) timing lock"; sleep 5; continue; fi
  rx run workstation --name "$1" -- "$2" > "$L" 2>&1 && break; echo "$(date +%T) $(tail -1 "$L")"; sleep 4
done; echo "$(date +%T) started"; sleep 15
until rx status workstation -n 1 | grep -q '^state: \(done\|fail\|dead\|killed\)'; do sleep 5; done; rx status workstation -n 40 | sed -n '/^state/,$p'; echo FINISHED
