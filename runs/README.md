# Run Manifests & Reproducibility Log

| Volume | Command Line | Commit | Compiler | Threads | Seed | Ladder |
|---|---|---|---|---:|---:|---|
| `L=8` | `./build/z2_scan --L 8 --therm 200 --sweeps 2000 --seed 1337 --out runs/z2_L8_ts.csv` | `59501a7` | `gcc -std=c17 -O3 -Wall -Wextra -Werror -fopenmp` | 12 | `1337` | `0.425..0.455` (dense around `0.4407`) |
| `L=12` | `./build/z2_scan --L 12 --therm 200 --sweeps 1500 --seed 2027 --out runs/z2_L12_ts.csv` | `59501a7` | `gcc -std=c17 -O3 -Wall -Wextra -Werror -fopenmp` | 12 | `2027` | `0.44040..0.44097` step `3e-5` |
| `L=16` | `./build/z2_scan --L 16 --therm 200 --sweeps 1000 --seed 3037 --out runs/z2_L16_ts.csv` | `59501a7` | `gcc -std=c17 -O3 -Wall -Wextra -Werror -fopenmp` | 12 | `3037` | `0.44040..0.44097` step `3e-5` |

## Validation (`validate_ensemble.py`)
```bash
./build/z2_scan --L 8 --single-beta 0.4407 --therm 100 --sweeps 400 --seed 1337 --out runs/z2_L8_single.csv
python3 analysis/validate_ensemble.py runs/z2_L8_single.csv --beta 0.4407 --out-dir runs/validation_L8
```
