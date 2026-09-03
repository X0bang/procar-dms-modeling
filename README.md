# proCAR DMS Modeling

Computational modeling and benchmarking workflows for proCAR deep mutational
scanning. The repository combines sequence- and structure-based descriptors
with experimental measurements to develop an in-silico DMS model.

## Layout

- `MODELING-PLAN.md`: scientific rationale, validation design, and priorities.
- `insilico-dms/00_env/`: reproducible environment setup.
- `insilico-dms/01_hessa_dstbl/`: Hessa/dgpred scoring.
- `insilico-dms/02_esm/`: ESM scoring workflow.
- `insilico-dms/03_thermompnn/`: ThermoMPNN integration.
- `insilico-dms/04_rosettamp/`: RosettaMP scoring.
- `insilico-dms/05_topology/`: topology analysis.
- `insilico-dms/10_benchmark/`: descriptor benchmarking.

Raw experimental data, local environments, third-party installations, and
large generated artifacts are intentionally stored outside Git.
