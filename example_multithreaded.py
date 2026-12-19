"""
Run several analyses in parallel, one XFOIL process each.

Usage:
    python example_multithreaded.py
"""

from pythonxfoil import Airfoil, analyze_many

airfoil = Airfoil.from_file("example-airfoils/naca2412.dat")

cases = [
    {"Re": 30000, "M": 0.5},
    {"Re": 100000, "M": 0.3},
    {"Re": 120000, "M": 0.1},
]

# alpha applies to every case; results come back in the same order as cases.
polars = analyze_many(airfoil, cases, alpha=[0, 2, 4])

for polar in polars:
    print(f"Re={polar.Re:g} M={polar.M}: CL={polar.CL} CD={polar.CD}")
