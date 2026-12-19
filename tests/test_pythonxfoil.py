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
    Polar,
    Utils,
    XfoilError,
    XfoilNotFoundError,
    XfoilTimeoutError,
    alpha_range,
    analyze,
    analyze_many,
    find_xfoil,
)

DATA = Path(__file__).parent / "data"
ROOT = Path(__file__).parent.parent
NACA2412_FILE = ROOT / "example-airfoils" / "naca2412.dat"
NACA2412 = Airfoil.from_file(NACA2412_FILE)


def script(airfoil=NACA2412, Re=1e6, M=0.0, points=(2.0,), mode="alpha", max_iter=100,
           ncrit=9.0, xtr=(1.0, 1.0), n_panels=200, init_each=False):
    return pythonxfoil._build_script(airfoil, Re, M, list(points), mode, max_iter, ncrit, xtr,
                                     n_panels, init_each)


# --------------------------------------------------------------------------
# Script generation
# --------------------------------------------------------------------------

def test_script_disables_graphics_first():
    assert script().splitlines()[:3] == ["PLOP", "G F", ""]


def test_script_loads_coordinate_file():
    assert f"LOAD {pythonxfoil._AIRFOIL_FILE}" in script()


def test_script_uses_naca_command():
    s = script(airfoil=Airfoil.naca("23012"))
    assert "NACA 23012" in s
    assert "LOAD" not in s


def test_script_sets_viscous_parameters():
    s = script(Re=5e5, M=0.3, max_iter=250, ncrit=7, xtr=(0.4, 0.6), n_panels=160)
    lines = s.splitlines()
    assert "VISC 500000" in lines
    assert "MACH 0.3" in lines
    assert "ITER 250" in lines
    assert "N 160" in lines
    i = lines.index("VPAR")
    assert lines[i + 1:i + 4] == ["N 7", "XTR 0.4 0.6", ""]


def test_script_inviscid_has_no_visc_or_vpar():
    s = script(Re=None)
    assert "VISC" not in s
    assert "VPAR" not in s


def test_script_writes_polar_to_relative_temp_file():
    lines = script().splitlines()
    i = lines.index("PACC")
    assert lines[i + 1] == pythonxfoil._POLAR_FILE
    assert "PWRT" not in lines


def test_script_runs_each_alpha_in_order():
    lines = script(points=[-2, 0.5, 4]).splitlines()
    assert [l for l in lines if l.startswith("ALFA")] == ["ALFA -2", "ALFA 0.5", "ALFA 4"]


def test_script_cl_mode():
    lines = script(points=[0.2, 0.5], mode="cl").splitlines()
    assert [l for l in lines if l.startswith("CL ")] == ["CL 0.2", "CL 0.5"]
    assert not any(l.startswith("ALFA") for l in lines)


def test_script_init_each():
    lines = script(points=[1, 2], init_each=True).splitlines()
    i = lines.index("ALFA 1")
    assert lines[i - 1] == "INIT" and lines[i + 1] == "INIT"


def test_script_ends_with_quit():
    assert script().rstrip().endswith("QUIT")


# --------------------------------------------------------------------------
# Argument validation
# --------------------------------------------------------------------------

def test_analyze_needs_exactly_one_of_alpha_or_cl():
    with pytest.raises(ValueError):
        analyze(NACA2412, Re=1e6)
    with pytest.raises(ValueError):
        analyze(NACA2412, Re=1e6, alpha=1, cl=0.5)


def test_analyze_rejects_bad_inputs():
    with pytest.raises(TypeError):
        analyze("NACA 2412", Re=1e6, alpha=1)
    with pytest.raises(ValueError):
        analyze(NACA2412, Re=-1, alpha=1)
    with pytest.raises(ValueError):
        analyze(NACA2412, Re=1e6, alpha=1, M=1.2)
    with pytest.raises(ValueError):
        analyze(NACA2412, Re=1e6, alpha=[])


# --------------------------------------------------------------------------
# Alpha ranges
# --------------------------------------------------------------------------

def test_alpha_range_includes_end_despite_float_error():
    seq = alpha_range(-1, 3, 0.1)
    assert len(seq) == 41
    assert seq[0] == -1 and seq[-1] == 3


def test_alpha_range_descending():
    assert alpha_range(4, 0, 2) == [4, 2, 0]
    assert alpha_range(4, 0, -2) == [4, 2, 0]


def test_alpha_range_zero_step_rejected():
    with pytest.raises(ValueError):
        alpha_range(0, 4, 0)


# --------------------------------------------------------------------------
# Polar parsing and the Polar object
# --------------------------------------------------------------------------

def test_parse_standard_polar():
    res = pythonxfoil._parse_polar((DATA / "polar_699.txt").read_text())
    assert res["alpha"] == [0.0, 2.0, 4.0]
    assert res["CL"] == [0.2442, 0.4628, 0.6814]
    assert res["CD"] == [0.00563, 0.00614, 0.00698]
    assert res["CDp"] == [0.00118, 0.00136, 0.00176]
    assert res["CM"] == [-0.0545, -0.0532, -0.0516]
    assert res["top_xtr"] == [0.6237, 0.5279, 0.3858]
    assert res["bot_xtr"] == [0.9971, 1.0, 1.0]


def test_parse_polar_with_extra_columns():
    res = pythonxfoil._parse_polar((DATA / "polar_699_debian.txt").read_text())
    assert len(res["alpha"]) == 9
    assert res["alpha"][0] == -1.0
    assert res["CM"][0] == -0.0148
    assert res["bot_xtr"][0] == 1.0


def test_parse_empty_polar():
    text = (DATA / "polar_699.txt").read_text().split("------")[0]
    assert all(v == [] for v in pythonxfoil._parse_polar(text).values())


def test_polar_helpers():
    p = Polar(alpha=[0, 2], CL=[0.2, 0.4], CD=[0.01, 0.012], CDp=[0.004, 0.005], Re=1e6)
    assert len(p) == 2
    assert p.viscous
    assert p.CDf == [0.006, 0.007]
    assert p.to_dict()["CL"] == [0.2, 0.4]
    assert not Polar().viscous


def test_unconverged_matching():
    assert pythonxfoil._unconverged([0, 25, 3], [0.0, 3.0], 1e-3) == [25]
    assert pythonxfoil._unconverged([1, 1], [1.0], 1e-3) == [1]


# --------------------------------------------------------------------------
# Geometry
# --------------------------------------------------------------------------

def test_from_file_selig():
    af = Airfoil.from_file(NACA2412_FILE)
    assert af.name == "NACA 2412"
    assert af.coords[0] == (1.0, 0.0013)
    assert af.coords[-1] == (1.0, -0.0013)


def test_from_file_uses_file_name_when_no_name_line(tmp_path):
    f = tmp_path / "myfoil.dat"
    f.write_text("1.0 0.0\n0.0 0.0\n1.0 0.0\n")
    assert Airfoil.from_file(f).name == "myfoil"


def test_from_text_lednicer_converted_to_selig_order():
    text = """NACA 0012 LEDNICER
    3.  3.

    0.0  0.0
    0.5  0.05
    1.0  0.0

    0.0  0.0
    0.5 -0.05
    1.0  0.0
    """
    af = Airfoil.from_text(text)
    assert af.name == "NACA 0012 LEDNICER"
    assert af.coords == [(1.0, 0.0), (0.5, 0.05), (0.0, 0.0), (0.5, -0.05), (1.0, 0.0)]


def test_lednicer_point_count_mismatch():
    with pytest.raises(ValueError):
        Airfoil.from_text("x\n3. 3.\n0 0\n1 0\n")


def test_naca_designations():
    assert Airfoil.naca("2412").naca_designation == "2412"
    assert Airfoil.naca("NACA 23012").name == "NACA 23012"
    with pytest.raises(ValueError):
        Airfoil.naca("24")
    with pytest.raises(ValueError):
        Airfoil.naca("abcd")


def test_too_few_points_rejected():
    with pytest.raises(ValueError):
        Airfoil(coords=[(1, 0), (0, 0)])


def test_parse_coords_skips_name_line():
    assert Utils.parse_coords("NACA 2412\n1.0 0.0013\n0.5 0.05\n") == [(1.0, 0.0013), (0.5, 0.05)]


def test_parse_coords_accepts_scientific_notation():
    assert Utils.parse_coords("1.0 1.3E-03\n0.0 -2e-4") == [(1.0, 0.0013), (0.0, -0.0002)]


def test_parse_coords_callable_on_instance():
    assert Utils().parse_coords("1 0") == [(1.0, 0.0)]


# --------------------------------------------------------------------------
# Executable discovery and process handling (using fake executables)
# --------------------------------------------------------------------------

def _fake_xfoil(tmp_path, body):
    """Create a fake 'xfoil' executable implemented in Python."""
    script_file = tmp_path / "fake_xfoil.py"
    script_file.write_text(body)
    if os.name == "nt":
        exe = tmp_path / "xfoil.bat"
        exe.write_text(f'@"{sys.executable}" "{script_file}" %*\n')
    else:
        exe = tmp_path / "xfoil"
        exe.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{script_file}" "$@"\n')
        exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return str(exe)


FAKE_OK = r'''
import sys, shutil
sys.stdin.read()
shutil.copy(sys.argv[0].replace("fake_xfoil.py", "polar.txt"), "polar.txt")
'''


@pytest.fixture
def fake_ok(tmp_path):
    (tmp_path / "polar.txt").write_text((DATA / "polar_699.txt").read_text())
    return _fake_xfoil(tmp_path, FAKE_OK)


def test_find_xfoil_explicit_missing():
    with pytest.raises(XfoilNotFoundError):
        find_xfoil("/definitely/not/here/xfoil")


def test_find_xfoil_env_var(tmp_path, monkeypatch):
    exe = _fake_xfoil(tmp_path, "")
    monkeypatch.setenv("XFOIL_EXECUTABLE", exe)
    assert find_xfoil() == os.path.abspath(exe)


def test_not_found_is_filenotfounderror():
    with pytest.raises(FileNotFoundError):
        analyze(NACA2412, Re=1e6, alpha=0, executable="/nope/xfoil")


def test_analyze_returns_polar_and_leaves_cwd_clean(fake_ok, tmp_path, monkeypatch):
    workdir = tmp_path / "work"
    workdir.mkdir()
    monkeypatch.chdir(workdir)

    af = Airfoil(name="NACA 2412 with spaces", coords=NACA2412.coords)
    polar = analyze(af, Re=1e6, alpha=[0, 2, 4, 6], ncrit=7, executable=fake_ok)

    assert isinstance(polar, Polar)
    assert polar.alpha == [0.0, 2.0, 4.0]
    assert polar.unconverged == [6.0]
    assert (polar.airfoil, polar.Re, polar.M, polar.ncrit) == ("NACA 2412 with spaces", 1e6, 0.0, 7)
    assert list(workdir.iterdir()) == []


def test_timeout_raises(tmp_path):
    exe = _fake_xfoil(tmp_path, "import time; time.sleep(30)")
    start = time.monotonic()
    with pytest.raises(XfoilTimeoutError):
        analyze(NACA2412, Re=1e6, alpha=0, executable=exe, timeout=1)
    assert time.monotonic() - start < 15


def test_missing_polar_raises_with_output(tmp_path):
    exe = _fake_xfoil(tmp_path, "print('VISCAL:  Convergence failed')")
    with pytest.raises(XfoilError, match="Convergence failed"):
        analyze(NACA2412, Re=1e6, alpha=0, executable=exe)


def test_analyze_many_is_ordered_and_merges_common(monkeypatch):
    calls = []
    lock = threading.Lock()
    other = Airfoil.naca("0012")

    def fake_analyze(airfoil, **kw):
        # Finish in reverse order to catch completion-order bugs.
        time.sleep(0.05 * (3 - [1e5, 2e5, 3e5].index(kw["Re"])))
        with lock:
            calls.append((airfoil.name, kw))
        return Polar(airfoil=airfoil.name, Re=kw["Re"], M=kw.get("M", 0.0))

    monkeypatch.setattr(pythonxfoil, "analyze", fake_analyze)
    polars = analyze_many(NACA2412, [{"Re": 1e5}, {"Re": 2e5, "M": 0.2}, {"Re": 3e5, "airfoil": other}],
                          alpha=[0, 2], M=0.1)

    assert [p.Re for p in polars] == [1e5, 2e5, 3e5]
    assert [p.M for p in polars] == [0.1, 0.2, 0.1]
    assert [p.airfoil for p in polars] == ["NACA 2412", "NACA 2412", "NACA 0012"]
    assert all(kw["alpha"] == [0, 2] for _, kw in calls)


# --------------------------------------------------------------------------
# Legacy API
# --------------------------------------------------------------------------

def test_legacy_run_analysis_warns_and_returns_dict(fake_ok):
    af = Airfoil(name="NACA 2412", coords=NACA2412.coords, executable=fake_ok)
    af.set_analysis_params(Re=1e6, alpha_start=0, alpha_end=4, alpha_step=2)
    with pytest.warns(DeprecationWarning):
        res = af.run_analysis()
    assert res == {"alpha": [0.0, 2.0, 4.0], "Cl": [0.2442, 0.4628, 0.6814],
                   "Cd": [0.00563, 0.00614, 0.00698], "Cm": [-0.0545, -0.0532, -0.0516]}


def test_legacy_multithreaded_ordered(fake_ok):
    af = Airfoil(name="NACA 2412", coords=NACA2412.coords, executable=fake_ok)
    af.set_analysis_params(Re=[1e5, 2e5], alpha_start=[0, 0], M=[0.1, 0.2])
    with pytest.warns(DeprecationWarning):
        res = af.run_multithreaded_analysis()
    assert [(r["Re"], r["M"]) for r in res] == [(1e5, 0.1), (2e5, 0.2)]


def test_legacy_param_validation():
    af = Airfoil(coords=NACA2412.coords)
    with pytest.raises(ValueError):
        af.set_analysis_params(Re=1e6, alpha_start=0, alpha_end=4)
    with pytest.raises(ValueError):
        af.set_analysis_params(Re=[1e5, 2e5], alpha_start=[0], M=[0, 0])
    with pytest.raises(AttributeError), pytest.warns(DeprecationWarning):
        Airfoil(coords=NACA2412.coords).run_analysis()


# --------------------------------------------------------------------------
# Integration tests against a real XFOIL (skipped when not installed)
# --------------------------------------------------------------------------

def _have_xfoil():
    try:
        find_xfoil()
        return True
    except XfoilNotFoundError:
        if os.environ.get("REQUIRE_XFOIL"):
            raise  # CI sets this so integration tests can't be skipped silently
        return False


xfoil_required = pytest.mark.skipif(not _have_xfoil(), reason="XFOIL not installed")


@xfoil_required
def test_real_sweep_from_file():
    polar = analyze(NACA2412, Re=1e6, alpha=range(0, 5))
    assert polar.alpha == [0.0, 1.0, 2.0, 3.0, 4.0]
    assert polar.CL == sorted(polar.CL)
    assert polar.unconverged == []
    assert all(0 < x <= 1 for x in polar.top_xtr)


@xfoil_required
def test_real_naca_cl_mode_with_transition_settings():
    polar = analyze(Airfoil.naca("0012"), Re=1e6, cl=[0.2, 0.5], ncrit=7, xtr=(0.5, 0.6))
    assert polar.CL == [0.2, 0.5]
    assert all(x <= 0.6 for x in polar.bot_xtr)


@xfoil_required
def test_real_inviscid():
    polar = analyze(Airfoil.naca("2412"), alpha=[0, 4])
    assert not polar.viscous
    assert polar.CL[1] > polar.CL[0] > 0
    assert polar.CD == [0.0, 0.0]


@xfoil_required
def test_real_unconverged_point_reported():
    polar = analyze(Airfoil.naca("0012"), Re=1e6, alpha=[0, 25, 3], max_iter=50)
    assert polar.unconverged == [25.0]
    assert polar.alpha == [0.0, 3.0]  # 3 recovered by the retry pass


@xfoil_required
def test_real_unconverged_without_retry():
    polar = analyze(Airfoil.naca("0012"), Re=1e6, alpha=[0, 25], max_iter=50,
                    retry_unconverged=False)
    assert polar.unconverged == [25.0]


@xfoil_required
def test_real_analyze_many():
    polars = analyze_many(Airfoil.naca("2412"), [{"Re": 2e5}, {"Re": 5e5}, {"Re": 1e6}], alpha=2)
    assert [p.Re for p in polars] == [2e5, 5e5, 1e6]
    cds = [p.CD[0] for p in polars]
    assert cds == sorted(cds, reverse=True)  # drag falls as Re rises
