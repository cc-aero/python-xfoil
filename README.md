# PythonXfoil

PythonXfoil is a Python module that provides an interface to natively and intuitively run concurrent aerodynamic analyses using XFOIL. It allows users to define airfoil geometries, set analysis parameters, and execute XFOIL simulations programmatically.
Its focus is to provide an intuitive and easy-to-use alternative to similar modules.

**This project is still a WIP (Work-In-Progress)**

## Features

- Automatic multithreading for multiple concurrent analyses, with results returned in input order.
- Define airfoil geometries using custom coordinates.
- Set analysis parameters such as Reynolds number, Mach number, angle of attack and iteration limit.
- Runs XFOIL headless (no graphics window), so it works on servers and CI machines.
- Each run happens in its own temporary directory, so nothing is written to your working directory.
- Timeouts, so a run that hangs is stopped instead of blocking your script forever.
- Parse and retrieve aerodynamic coefficients from XFOIL output.

## Prerequisites

- Python 3.8+
- An XFOIL executable. PythonXfoil looks for it in this order:
  1. the `executable=` argument to `Airfoil(...)`,
  2. the `XFOIL_EXECUTABLE` environment variable,
  3. `xfoil` (or `xfoil.exe` on Windows) on your `PATH`,
  4. `xfoil` / `xfoil.exe` in the current working directory.

## Installation

Clone the repository and navigate to the project directory:

```sh
git clone https://github.com/cc-aero/python-xfoil.git
cd python-xfoil
```

## Usage

### Single angle or sweep

```python
from pythonxfoil import Airfoil, Utils

# Load airfoil coordinates from a .dat file (the name line is skipped)
with open("example-airfoils/naca2412.dat") as f:
    coords = Utils.parse_coords(f.read())

airfoil = Airfoil(name="NACA 2412", coords=coords)

# Sweep alpha from -1 to 3 degrees in 0.1 degree steps.
# Omit alpha_end and alpha_step for a single angle of attack.
airfoil.set_analysis_params(Re=50000, alpha_start=-1, alpha_end=3, alpha_step=0.1, M=0.0)

results = airfoil.run_analysis(iters=100)
print(results)
# {'alpha': [-1.0, -0.9, ...], 'Cl': [...], 'Cd': [...], 'Cm': [...]}
```

`iters` is XFOIL's viscous iteration limit per operating point (`ITER`). Angles that do not converge are left out of the results by XFOIL, so always use the returned `alpha` list rather than assuming every requested angle is present.

### Concurrent analyses

Pass equal-length lists for `Re`, `alpha_start` and `M`. Each set is run in its own XFOIL process, in parallel. `alpha_end` and `alpha_step`, if given, apply to every run. A scalar `alpha_start` or `M` is applied to every run.

```python
airfoil.set_analysis_params(
    Re=[30000, 100000, 120000],
    alpha_start=[1, 1, 1],
    M=[0.5, 0.3, 0.1],
)

results = airfoil.run_multithreaded_analysis(max_workers=4)

for result in results:
    # Results are in the same order as the input lists,
    # and each one records the Re and M it was run at.
    print(result["Re"], result["M"], result["Cl"])
```

### Options

| Option | Where | Default | Meaning |
| --- | --- | --- | --- |
| `executable` | `Airfoil(...)` | auto-detected | Path to the XFOIL executable |
| `timeout` | `Airfoil(...)` | 60 s | Maximum time for each XFOIL process |
| `iters` | `run_analysis`, `run_multithreaded_analysis` | 100 | Viscous iteration limit per point |
| `max_workers` | `run_multithreaded_analysis` | CPU count | Maximum parallel XFOIL processes |

### Errors

All errors raised by XFOIL runs derive from `pythonxfoil.XfoilError` (a `RuntimeError`), and include the last lines of XFOIL's output to help with diagnosis.

- `XfoilNotFoundError` (also a `FileNotFoundError`): the executable could not be found.
- `XfoilTimeoutError` (also a `TimeoutError`): XFOIL did not finish within `timeout`.
- `XfoilError`: XFOIL crashed or produced no polar.

```python
from pythonxfoil import XfoilError

try:
    results = airfoil.run_analysis()
except XfoilError as e:
    print("XFOIL run failed:", e)
```

## Module Overview

#### `Airfoil` class

- **Initialization**: `Airfoil(name, coords, executable=None, timeout=60)`.
- **`set_analysis_params`**: Reynolds number, Mach number and angle of attack (single value or sweep).
- **`run_analysis(iters=100)`**: run XFOIL and return the polar as a dict of lists.
- **`run_multithreaded_analysis(iters=100, max_workers=None)`**: run several analyses concurrently.

#### `Utils` class

- **`Utils.parse_coords(text)`**: converts the text of a coordinate file into a list of `(x, y)` tuples. Non-numeric lines (such as the name line) are skipped, and scientific notation is accepted.

#### `find_xfoil(executable=None)`

Returns the path of the XFOIL executable that will be used, or raises `XfoilNotFoundError`.

## Example Airfoil Data

An example airfoil data file (`naca2412.dat`) is provided in the `example-airfoils` directory.

```plaintext
NACA 2412
1.0000     0.0013
0.9500     0.0114
...
1.0000    -0.0013
```

## Troubleshooting

**"XFOIL crashed with a floating point exception"**: the XFOIL package shipped by Debian and Ubuntu (`apt install xfoil`, version 6.99.dfsg) is built to abort on floating point exceptions, and it does so during ordinary analyses. Build XFOIL from the [official source](https://web.mit.edu/drela/Public/web/xfoil/) instead, and point `XFOIL_EXECUTABLE` at it.

**XFOIL not found on Windows**: put `xfoil.exe` on your `PATH`, in the directory you run your script from, or set `XFOIL_EXECUTABLE`.

## Running the tests

```sh
pip install pytest
python -m pytest
```

Tests that need a real XFOIL are skipped automatically when it is not installed.

## License

This project is licensed under the MIT License. See the `LICENSE` file for details.

## Author

@cc-aero

For any questions or issues, please open an issue on the GitHub repository.
