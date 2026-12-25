#!/usr/bin/env bash
# The time that every program takes, with nothing else running: ./run_speed.sh TOOLS BENCH RESULTS. Adds to RESULTS/speed.jsonl.
# PROGRAMS="pivrust pairs" runs only those.
set -u
tools=$(realpath "$1") bench=$(realpath "$2") results=$(realpath "$3")
cd "$(dirname "$0")/tools"
export PYTHONPATH= OPENPIV_GPU="$tools/openpiv-gpu-ali"
python() { "$tools/env-$1/Scripts/python.exe" "run_$2.py" speed "$bench" "$results" 2>&1 | grep -E "per pair|Error"; }
matlab=${MATLAB:-"/c/Program Files/MATLAB/R2024b/bin/matlab.exe"}
# Windows would slow the programs down; RESULTS/load.txt says how many threads other programs kept busy meanwhile
if [ -r /proc/$$/winpid ]; then
    mkdir -p "$results"
    "$tools/env-openpiv/Scripts/python.exe" full_speed.py "$(cat /proc/$$/winpid)" "$(cygpath -m "$results")/load.txt" &
fi
for program in ${PROGRAMS:-pivrust pairs openpiv openpiv_gpu torchpiv fluidimage ffpiv pivtools pivlab}; do
    case $program in
    pivrust) ../../target/release/pivrust-bench speed "$bench" "$results" ;;
    openpiv_gpu) python gpu $program ;;
    torchpiv) python torch $program ;;
    fluidimage) python fluid $program ;;
    pivlab) "$matlab" -batch "run_pivlab('$(cygpath -m "$tools")/PIVlab-3.14.1', 'speed', '$(cygpath -m "$bench")', '$(cygpath -m "$results")')" 2>&1 | grep -E "per pair|rror" ;;
    *) python $program $program ;;
    esac
done
