#!/bin/bash
# Run from this directory: LAMMPS paths in lammps_input.in are relative to it.
# Override the executable or the number of MPI ranks with, e.g.:
#   LMP=/path/to/lmp NP=8 ./run.sh
cd "$(dirname "$0")"
LMP=${LMP:-../../../lammps_npgrowth/build/lmp}
NP=${NP:-4}
mpirun -np "$NP" "$LMP" -in lammps_input.in
