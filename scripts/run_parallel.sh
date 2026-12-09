#!/bin/bash
# Runs several jobs of the simulation at the same time, each with its own
# random seeds.
#
#   ./scripts/run_parallel.sh <jobs> <events per job> [output directory]
#
# The options of the simulation (FAST_MODE, BEAM_FIELD_T, ...) are taken from
# the environment. Job i writes neutron_events_i.csv, step_deposits_i.csv and
# so on. Without output directory the files go to runs/<date>_<time>.

if [ $# -lt 2 ]; then
    echo "Usage: $0 <jobs> <events per job> [output directory]"
    exit 1
fi
NJOBS=$1
NEVT=$2
OUT=${3:-runs/$(date +%Y%m%d_%H%M%S)}

SIM=$(cd "$(dirname "$0")/.." && pwd)/build/beamlineSim
if [ ! -x "$SIM" ]; then
    echo "$SIM not found, build the code first"
    exit 1
fi

mkdir -p "$OUT" && cd "$OUT" || exit 1
if ls neutron_events_*.csv > /dev/null 2>&1; then
    echo "$OUT already has output files"
    exit 1
fi

echo "$NJOBS jobs with $NEVT events each, output in $OUT"
for i in $(seq 0 $((NJOBS - 1))); do
    cat > job_$i.mac << END
/run/verbose 0
/random/setSeeds $((12345 + i * 1000)) $((67890 + i * 777))
/run/initialize
/run/beamOn $NEVT
END
    JOB_ID=$i "$SIM" job_$i.mac > log_$i.txt 2>&1 &
done
wait

for i in $(seq 0 $((NJOBS - 1))); do
    echo "job $i: $(($(wc -l < neutron_events_$i.csv) - 1)) events with a deposit"
done
