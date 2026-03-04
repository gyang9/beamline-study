#!/bin/bash
# =============================================================
# Run beamline simulation + plot results
# =============================================================
# Usage: ./run_scan.sh <energy_GeV> <material:Be|C> <target_length_cm> <det_distance_m> <bfield_T>
#                      [n_events] [particle] [decay_pipe_m] [scan_first] [scan_last] [scan_step]
# Example: ./run_scan.sh 2.5 Be 10 1.0 0.5 10000
# Example: ./run_scan.sh 2.5 Be 10 1.0 0.5 10000 proton 100
# Example: ./run_scan.sh 2.5 Be 10 1.0 0.5 10000 proton 100 -5 5 1
# Example: ./run_scan.sh 2.5 Be 10 1.0 0.5 10000 proton 100 0 0 1   # single offset=0

set -e

ENERGY=${1:?  "Arg 1: energy in GeV"}
MATERIAL=${2:?  "Arg 2: target material (Be or C)"}
TARGET_LENGTH=${3:?  "Arg 3: target length in cm"}
DET_DISTANCE=${4:?  "Arg 4: detector distance from magnet in m"}
BFIELD=${5:?  "Arg 5: magnetic field in Tesla"}
N_EVENTS=${6:-10000}
PARTICLE=${7:-proton}
DECAY_PIPE=${8:-100}
SCAN_FIRST=${9:--10}
SCAN_LAST=${10:-10}
SCAN_STEP=${11:-2}

BUILD_DIR="./build"
EXE="${BUILD_DIR}/beamline_sim"

if [ ! -x "$EXE" ]; then
    echo "Executable not found at $EXE"
    echo "Build first:  mkdir -p build && cd build && cmake .. && make -j\$(nproc)"
    exit 1
fi

${EXE} ${ENERGY} ${MATERIAL} ${TARGET_LENGTH} ${DET_DISTANCE} ${BFIELD} ${N_EVENTS} ${PARTICLE} ${DECAY_PIPE} ${SCAN_FIRST} ${SCAN_LAST} ${SCAN_STEP}

echo "Running Python analysis / plotting..."
python3 plot_results.py ${ENERGY} ${MATERIAL} ${TARGET_LENGTH} ${BFIELD} ${DET_DISTANCE}

echo ""
echo "Done. Check the output PNG files."
