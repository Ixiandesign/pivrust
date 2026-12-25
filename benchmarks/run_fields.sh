#!/usr/bin/env bash
# The fields of all programs: ./run_fields.sh TOOLS BENCH RESULTS [CASE...], with TOOLS as README.md sets it up.
# PROGRAMS="pivrust pairs" runs only those, and ONLY="fast;standard" only those settings.
set -u
tools=$(realpath "$1") bench=$(realpath "$2") results=$(realpath "$3")
shift 3
cd "$(dirname "$0")/tools"
export PYTHONPATH= OPENPIV_GPU="$tools/openpiv-gpu-ali"
python() { "$tools/env-$1/Scripts/python.exe" "run_$2.py" fields "$bench" "$results" "${@:3}" 2>&1 | grep --line-buffered -E "pairs|FAILED|Error"; }
matlab=${MATLAB:-"/c/Program Files/MATLAB/R2024b/bin/matlab.exe"}
for program in ${PROGRAMS:-pivrust pairs openpiv openpiv_gpu torchpiv fluidimage ffpiv pivtools pivlab}; do
    case $program in
    pivrust) ../../target/release/pivrust-bench fields "$bench" "$results" "$@" ;;
    openpiv_gpu) python gpu $program "$@" ;;
    torchpiv) python torch $program "$@" ;;
    fluidimage) python fluid $program "$@" ;;
    pivlab)
        chosen=
        [ $# = 0 ] || chosen=$(printf "'%s'," "$@")
        "$matlab" -batch "run_pivlab('$(cygpath -m "$tools")/PIVlab-3.14.1', 'fields', '$(cygpath -m "$bench")', '$(cygpath -m "$results")', {${chosen%,}})" 2>&1 | grep -E "pairs|rror"
        ;;
    *) python $program $program "$@" ;;
    esac
done
