"""
Run an angle-of-attack sweep on an airfoil loaded from a coordinate file.

Usage:
    python example.py

Prerequisites:
    - XFOIL installed (on PATH, or set XFOIL_EXECUTABLE).
"""

from pythonxfoil import Airfoil, alpha_range, analyze

airfoil = Airfoil.from_file("example-airfoils/naca2412.dat")

polar = analyze(airfoil, Re=50000, alpha=alpha_range(-1, 3, 0.1), M=0.0)

for a, cl, cd, cm in zip(polar.alpha, polar.CL, polar.CD, polar.CM):
    print(f"alpha={a:6.2f}  CL={cl:7.4f}  CD={cd:8.5f}  CM={cm:7.4f}")

if polar.unconverged:
    print("Did not converge at:", polar.unconverged)
