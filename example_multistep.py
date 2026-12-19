"""
Author: @cc-aero
This script demonstrates the usage of the pythonxfoil module to:
      1. Load airfoil coordinates from a .dat file (NACA 2412 in this example).
      2. Parse the coordinates using Utils.parse_coords.
      3. Create an Airfoil object with the parsed data.
      4. Set analysis parameters (Re, Mach, alpha range).
      5. Run an XFOIL analysis and print the resulting aerodynamic coefficients.

Usage:
    python example_multistep.py

Prerequisites:
    - pythonxfoil must be installed or accessible in your Python environment.
    - An example-airfoils/naca2412.dat file containing valid airfoil coordinates.
"""


from pythonxfoil import Airfoil
from pythonxfoil import Utils



with open("example-airfoils/naca2412.dat") as airfoil_file:
    coords = Utils.parse_coords(airfoil_file.read())

airfoil = Airfoil(name="airfoil",coords=coords)

airfoil.set_analysis_params(
    Re=80000,
    alpha_start=0,
    M = 0.4, # Compressible (Karman-Tsien corrected) flow
    alpha_end=2,
    alpha_step=0.05
)

results = airfoil.run_analysis()

print(results)