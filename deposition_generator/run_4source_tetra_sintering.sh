# --run-dir: molecule file paths in the output are written relative to the
# directory LAMMPS is launched from (here, the sintering_tetra run folder).
python generate_depo_input.py --config configs/4source_tetra_sintering.json --output generated_inputs/4source_tetra_zerovel.in --run-dir ../lammps_run/runs/sintering_tetra
