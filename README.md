# CPS343 Project 2

This project uses OpenMP to parallelize the Power Method for estimating the dominant eigenvalue of a matrix.

## Versions

| Program | Description |
| --- | --- |
| `proj2-forloops` | Minimum OpenMP for-loop version. |
| `proj2-forloops-opt1` | Option 1 for-loop version with one parallel region. |
| `proj2-cblas-opt1` | Option 1 CBLAS version with one parallel region. |
| `proj2-forloops-opt2` | Option 2 for-loop version with uneven row blocks. |
| `proj2-cblas-opt2` | Option 2 CBLAS version with uneven row blocks. |

Option 1 requires the matrix size to be a multiple of the number of threads. Option 2 uses `decompose1d()` so it can handle uneven row splits.

## Build

Load the needed modules:

```bash
module load hdf5 atlas
```

Build everything:

```bash
make
```

Clean build outputs:

```bash
make clean
```

## Run

Matrix files are in:

```bash
/home/cps343/matrix
```

Example run:

```bash
OMP_NUM_THREADS=4 ./proj2-forloops A-500x500.dat
```

If needed, use the full matrix path:

```bash
OMP_NUM_THREADS=4 ./proj2-forloops /home/cps343/matrix/A-500x500.dat
```

## Timing Trials

Run one timing test:

```bash
./run_trials.sh 5 ./proj2-forloops A-500x500.dat 4
```

Run the report timing set and save it to `result.txt`:

```bash
./run_report_trials.sh
```

