# CS 323 Final Project: Discretizing the 1D Harmonic Oscillator

Computes the lowest 50 eigenvalues of the 1D quantum harmonic oscillator on [-10, 10]
(second-order central difference, N = 100, 200, ..., 1000 grid points) two ways:
our own Rayleigh Quotient Iteration (RQI) and Eigen's `SelfAdjointEigenSolver`,
and compares both with the exact levels E_n = n + 1/2.

## Files

| File | Purpose |
| --- | --- |
| `schrodinger1D.cpp` | Builds the Hamiltonian, runs the library solver and RQI, prints an RQI-vs-library comparison |
| `Makefile` | Builds `schrodinger1D` (finds Eigen automatically) |
| `plotter.ipynb` | Makes Figures 1 to 3 from the output files (saved to `figures/`) |
| `validation.py` | Prints the numbers for Tables 1 and 2 in the report |

## Requirements

- A C++17 compiler (`g++`) and Eigen 3.4.0. The Makefile uses `./eigen-3.4.0` if present, or a system
  install (`apt install libeigen3-dev`, `brew install eigen`). Otherwise: `make EIGEN=/path/to/eigen`.
- Python 3 with `numpy`, `matplotlib`, `scipy` (and `jupyter` for the notebook).

## Reproduce the main results

Run everything from this folder.

```bash
make                                  # build
./schrodinger1D all                   # N = 100..1000, runs in under a minute
python3 validation.py                 # Tables 1 and 2
jupyter nbconvert --to notebook --execute --inplace plotter.ipynb   # Figures 1-3 -> figures/
```

`./schrodinger1D 500` runs a single N (any N >= 50); with no argument it asks for N.

## Outputs

- `output.txt`: library eigenvalues, 17 significant digits, one block per N
- `output_rqi.txt`: RQI eigenvalues, same format
- Terminal: for each N, the max difference between sorted RQI and library values and the number of
  "misplaced" states (RQI eigenvalue more than 1e-8 from the library's n-th eigenvalue)

Expected: 0 of 50 states misplaced for every N, and max difference between 7e-14 (N = 100)
and 9e-13 (N = 1000). Fitted convergence slopes for n = 0, 1, 2, 5, 10 are 2.001 to 2.010.

`make clean` removes the binary and both output files.
