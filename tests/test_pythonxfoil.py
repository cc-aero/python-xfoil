import os
import stat
import sys
import threading
import time
from pathlib import Path

import pytest

import pythonxfoil
from pythonxfoil import (
    Airfoil,
    Utils,
    XfoilError,
    XfoilNotFoundError,
    XfoilTimeoutError,
    find_xfoil,
)

DATA = Path(__file__).parent / "data"
ROOT = Path(__file__).parent.parent
NACA2412 = Utils.parse_coords((ROOT / "example-airfoils" / "naca2412.dat").read_text())


# --------------------------------------------------------------------------
# Script generation
# --------------------------------------------------------------------------

def test_script_disables_graphics_first():
    lines = pythonxfoil._build_script(1e6, 0.0, [2.0], 100).splitlines()
    assert lines[:3] == ["PLOP", "G F", ""]


def test_script_sets_iterations_re_and_mach():
    script = pythonxfoil._build_script(5e5, 0.3, [2.0], 250)
    assert "ITER 250" in script
    assert "VISC 500000" in script
    assert "MACH 0.3000" in script


def test_script_writes_polar_to_relative_temp_file():
    lines = pythonxfoil._build_script(1e6, 0.0, [2.0], 100).splitlines()
    i = lines.index("PACC")
    assert lines[i + 1] == pythonxfoil._POLAR_FILE
    assert "PWRT" not in lines


def test_script_single_alpha_uses_alfa():
    script = pythonxfoil._build_script(1e6, 0.0, [2.5], 100)
    assert "ALFA 2.5" in script
    assert "ASEQ" not in script


def test_script_sweep_uses_aseq():
    script = pythonxfoil._build_script(1e6, 0.0, [-1, -0.5, 0, 0.5], 100)
    assert "ASEQ -1 0.5 0.5" in script


def test_script_ends_with_quit():
    assert pythonxfoil._build_script(1e6, 0.0, [0.0], 100).rstrip().endswith("QUIT")


# --------------------------------------------------------------------------
# Alpha sequences
# --------------------------------------------------------------------------

def test_alpha_sequence_includes_end_despite_float_error():
    seq = pythonxfoil._alpha_sequence(-1, 3, 0.1)
    assert len(seq) == 41
    assert seq[0] == -1 and seq[-1] == 3


def test_alpha_sequence_descending():
    assert pythonxfoil._alpha_sequence(4, 0, 2) == [4, 2, 0]
    assert pythonxfoil._alpha_sequence(4, 0, -2) == [4, 2, 0]


def test_alpha_sequence_zero_step_rejected():
    with pytest.raises(ValueError):
        pythonxfoil._alpha_sequence(0, 4, 0)


def test_set_params_requires_both_end_and_step():
    af = Airfoil(coords=NACA2412)
    with pytest.raises(ValueError):
        af.set_analysis_params(Re=1e6, alpha_start=0, alpha_end=4)


def test_run_without_params_raises():
    with pytest.raises(AttributeError):
        Airfoil(coords=NACA2412).run_analysis()


def test_list_params_length_mismatch_rejected():
    af = Airfoil(coords=NACA2412)
    with pytest.raises(ValueError):
        af.set_analysis_params(Re=[1e5, 2e5], alpha_start=[0], M=[0, 0])


# --------------------------------------------------------------------------
# Polar parsing
# --------------------------------------------------------------------------

def test_parse_standard_polar():
    res = pythonxfoil._parse_polar((DATA / "polar_699.txt").read_text())
    assert res["alpha"] == [0.0, 2.0, 4.0]
    assert res["Cl"] == [0.2442, 0.4628, 0.6814]
    assert res["Cd"] == [0.00563, 0.00614, 0.00698]
    assert res["Cm"] == [-0.0545, -0.0532, -0.0516]


def test_parse_polar_with_extra_columns():
    res = pythonxfoil._parse_polar((DATA / "polar_699_debian.txt").read_text())
    assert len(res["alpha"]) == 9
    assert res["alpha"][0] == -1.0
    assert res["Cm"][0] == -0.0148  # CM is column 5, after CDp


def test_parse_empty_polar():
    text = (DATA / "polar_699.txt").read_text().split("------")[0]
    assert pythonxfoil._parse_polar(text) == {"alpha": [], "Cl": [], "Cd": [], "Cm": []}


# --------------------------------------------------------------------------
# Coordinate parsing
# --------------------------------------------------------------------------

def test_parse_coords_skips_name_line():
    coords = Utils.parse_coords("NACA 2412\n1.0 0.0013\n0.5 0.05\n")
    assert coords == [(1.0, 0.0013), (0.5, 0.05)]


def test_parse_coords_accepts_scientific_notation():
    assert Utils.parse_coords("1.0 1.3E-03\n0.0 -2e-4") == [(1.0, 0.0013), (0.0, -0.0002)]


def test_parse_coords_callable_on_instance():
    assert Utils().parse_coords("1 0") == [(1.0, 0.0)]


# --------------------------------------------------------------------------
# Executable discovery and process handling (using fake executables)
# --------------------------------------------------------------------------

def _fake_xfoil(tmp_path, body):
    """Create a fake 'xfoil' executable implemented in Python."""
    script = tmp_path / "fake_xfoil.py"
    script.write_text(body)
    if os.name == "nt":
        exe = tmp_path / "xfoil.bat"
        exe.write_text(f'@"{sys.executable}" "{script}" %*\n')
    else:
        exe = tmp_path / "xfoil"
        exe.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{script}" "$@"\n')
        exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return str(exe)


FAKE_OK = r'''
import sys, shutil
script = sys.stdin.read()
open("received_script.txt", "w").write(script)
shutil.copy(sys.argv[0].replace("fake_xfoil.py", "polar.txt"), "polar.txt")
'''


def test_find_xfoil_explicit_missing():
    with pytest.raises(XfoilNotFoundError):
        find_xfoil("/definitely/not/here/xfoil")


def test_find_xfoil_env_var(tmp_path, monkeypatch):
    exe = _fake_xfoil(tmp_path, "")
    monkeypatch.setenv("XFOIL_EXECUTABLE", exe)
    assert find_xfoil() == os.path.abspath(exe)


def test_not_found_is_filenotfounderror():
    af = Airfoil(coords=NACA2412, executable="/nope/xfoil")
    af.set_analysis_params(Re=1e6, alpha_start=0)
    with pytest.raises(FileNotFoundError):
        af.run_analysis()


def test_runs_in_temp_dir_and_leaves_cwd_clean(tmp_path, monkeypatch):
    exe = _fake_xfoil(tmp_path, FAKE_OK)
    (tmp_path / "polar.txt").write_text((DATA / "polar_699.txt").read_text())
    workdir = tmp_path / "work"
    workdir.mkdir()
    monkeypatch.chdir(workdir)

    af = Airfoil(name="NACA 2412 with spaces", coords=NACA2412, executable=exe)
    af.set_analysis_params(Re=1e6, alpha_start=0, alpha_end=4, alpha_step=2)
    res = af.run_analysis()

    assert res["alpha"] == [0.0, 2.0, 4.0]
    assert list(workdir.iterdir()) == []


def test_timeout_raises(tmp_path):
    exe = _fake_xfoil(tmp_path, "import time; time.sleep(30)")
    af = Airfoil(coords=NACA2412, executable=exe, timeout=1)
    af.set_analysis_params(Re=1e6, alpha_start=0)
    start = time.monotonic()
    with pytest.raises(XfoilTimeoutError):
        af.run_analysis()
    assert time.monotonic() - start < 15


def test_missing_polar_raises_with_output(tmp_path):
    exe = _fake_xfoil(tmp_path, "print('VISCAL:  Convergence failed')")
    af = Airfoil(coords=NACA2412, executable=exe)
    af.set_analysis_params(Re=1e6, alpha_start=0)
    with pytest.raises(XfoilError, match="Convergence failed"):
        af.run_analysis()


def test_multithreaded_is_ordered_and_isolated(monkeypatch):
    """Each job must get its own parameters, and results keep input order."""
    calls = []
    lock = threading.Lock()

    def fake_run(name, coords, Re, M, alpha, iters, executable=None, timeout=None):
        # Finish in reverse order to catch as_completed-style reordering.
        time.sleep(0.05 * (3 - [1e5, 2e5, 3e5].index(Re)))
        with lock:
            calls.append((Re, M, tuple(alpha)))
        return {"alpha": list(alpha), "Cl": [Re], "Cd": [M], "Cm": [0.0]}

    monkeypatch.setattr(pythonxfoil, "_run_xfoil", fake_run)
    af = Airfoil(coords=NACA2412)
    af.set_analysis_params(Re=[1e5, 2e5, 3e5], alpha_start=[0, 1, 2], M=[0.1, 0.2, 0.3])
    results = af.run_multithreaded_analysis()

    assert [r["Re"] for r in results] == [1e5, 2e5, 3e5]
    assert [r["Cl"][0] for r in results] == [1e5, 2e5, 3e5]
    assert [r["Cd"][0] for r in results] == [0.1, 0.2, 0.3]
    assert [r["alpha"] for r in results] == [[0], [1], [2]]
    assert sorted(calls) == [(1e5, 0.1, (0,)), (2e5, 0.2, (1,)), (3e5, 0.3, (2,))]


# --------------------------------------------------------------------------
# Integration tests against a real XFOIL (skipped when not installed)
# --------------------------------------------------------------------------

def _have_xfoil():
    try:
        find_xfoil()
        return True
    except XfoilNotFoundError:
        return False


xfoil_required = pytest.mark.skipif(not _have_xfoil(), reason="XFOIL not installed")


@xfoil_required
def test_real_single_point():
    af = Airfoil(name="NACA 2412", coords=NACA2412)
    af.set_analysis_params(Re=1e6, alpha_start=2)
    res = af.run_analysis()
    assert res["alpha"] == [2.0]
    assert 0.3 < res["Cl"][0] < 0.7


@xfoil_required
def test_real_sweep():
    af = Airfoil(name="NACA 2412", coords=NACA2412)
    af.set_analysis_params(Re=1e6, alpha_start=0, alpha_end=4, alpha_step=1)
    res = af.run_analysis()
    assert res["alpha"] == [0.0, 1.0, 2.0, 3.0, 4.0]
    assert res["Cl"] == sorted(res["Cl"])


@xfoil_required
def test_real_multithreaded():
    af = Airfoil(name="NACA 2412", coords=NACA2412)
    af.set_analysis_params(Re=[2e5, 5e5, 1e6], alpha_start=[2, 2, 2], M=[0.0, 0.0, 0.0])
    results = af.run_multithreaded_analysis()
    assert [r["Re"] for r in results] == [2e5, 5e5, 1e6]
    # Drag falls as Reynolds number rises.
    cds = [r["Cd"][0] for r in results]
    assert cds == sorted(cds, reverse=True)
