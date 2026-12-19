"""
Analyse a NACA airfoil at target lift coefficients, with custom transition
settings and compressibility.

Usage:
    python example_multistep.py

Prerequisites:
    - XFOIL installed (on PATH, or set XFOIL_EXECUTABLE).
"""

from pythonxfoil import Airfoil, analyze

polar = analyze(
    Airfoil.naca("2412"),
    Re=80000,
    cl=[0.2, 0.4, 0.6, 0.8],
    M=0.4,              # Karman-Tsien compressibility correction
    ncrit=7,            # a slightly turbulent free stream
    xtr=(1.0, 1.0),     # free transition on both surfaces
)

print(polar)
print("Lift-to-drag:", [round(cl / cd, 1) for cl, cd in zip(polar.CL, polar.CD)])
