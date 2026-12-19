"""
PythonXfoil: a thin Python interface for running XFOIL analyses.

Typical use::

    from pythonxfoil import Airfoil, analyze

    polar = analyze(Airfoil.naca("2412"), Re=1e6, alpha=range(0, 11))
    print(polar.alpha, polar.CL, polar.CD)

Author: @cc-aero
"""

__version__ = "0.2.0"

import concurrent.futures
import math
import os
import shutil
import subprocess
import tempfile
import warnings
from dataclasses import asdict, dataclass, field
from numbers import Real
from typing import Iterable, List, Optional, Sequence, Tuple, Union

__all__ = [
    "__version__",
    "Airfoil",
    "Polar",
    "alpha_range",
    "analyze",
    "analyze_many",
    "find_xfoil",
    "Utils",
    "XfoilError",
    "XfoilNotFoundError",
    "XfoilTimeoutError",
]

# Environment variable that may hold the path to the XFOIL executable.
XFOIL_ENV_VAR = "XFOIL_EXECUTABLE"

# Defaults for analysis settings.
DEFAULT_TIMEOUT = 60.0
DEFAULT_PANELS = 200
DEFAULT_MAX_ITER = 100
DEFAULT_NCRIT = 9.0

# File names used inside the per-run temporary directory. XFOIL truncates
# long paths, so XFOIL is run with the temp directory as its working
# directory and only ever sees these short relative names.
_AIRFOIL_FILE = "airfoil.dat"
_POLAR_FILE = "polar.txt"

# Polar file column headers -> Polar attribute names.
_POLAR_COLUMNS = {
    "alpha": "alpha",
    "CL": "CL",
    "CD": "CD",
    "CDp": "CDp",
    "CM": "CM",
    "Top_Xtr": "top_xtr",
    "Bot_Xtr": "bot_xtr",
}


class XfoilError(RuntimeError):
    """Raised when XFOIL fails to run or produces no usable output."""

    def __init__(self, message, output=None):
        if output:
            tail = "\n".join(output.strip().splitlines()[-20:])
            message = f"{message}\n--- last lines of XFOIL output ---\n{tail}"
        super().__init__(message)
        self.output = output


class XfoilNotFoundError(XfoilError, FileNotFoundError):
    """Raised when the XFOIL executable cannot be located."""


class XfoilTimeoutError(XfoilError, TimeoutError):
    """Raised when XFOIL does not finish within the allowed time."""


def find_xfoil(executable=None):
    """
    Locate the XFOIL executable.

    Search order:
      1. ``executable`` if given (a path, or a command name on PATH).
      2. The ``XFOIL_EXECUTABLE`` environment variable.
      3. ``xfoil`` / ``xfoil.exe`` on PATH.
      4. ``xfoil`` / ``xfoil.exe`` in the current working directory.

    :return: Absolute path to the executable.
    :raises XfoilNotFoundError: if no executable can be found.
    """
    candidates = []
    if executable:
        candidates.append(str(executable))
    elif os.environ.get(XFOIL_ENV_VAR):
        candidates.append(os.environ[XFOIL_ENV_VAR])
    else:
        names = ["xfoil.exe", "xfoil"] if os.name == "nt" else ["xfoil"]
        candidates.extend(names)
        candidates.extend(os.path.join(os.getcwd(), n) for n in names)

    for candidate in candidates:
        found = shutil.which(candidate)
        if found:
            return os.path.abspath(found)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return os.path.abspath(candidate)

    raise XfoilNotFoundError(
        "Could not find the XFOIL executable (tried: "
        + ", ".join(candidates)
        + "). Install XFOIL and put it on your PATH, set the "
        f"{XFOIL_ENV_VAR} environment variable, or pass executable=..."
    )




def _fpe_hint(returncode):
    """Explain the floating point crash seen with some packaged XFOIL builds."""
    if returncode in (-8, 136):  # SIGFPE
        return (" XFOIL crashed with a floating point exception. Some packaged builds "
                "(e.g. Debian/Ubuntu 'apt install xfoil') are compiled to abort on these; "
                "see the README's Troubleshooting section.")
    return ""


# --------------------------------------------------------------------------
# Geometry
# --------------------------------------------------------------------------

def _numeric_pair(line):
    parts = line.split()
    if len(parts) < 2:
        return None
    try:
        return float(parts[0]), float(parts[1])
    except ValueError:
        return None


def _parse_dat(text):
    """
    Parse airfoil coordinate text in Selig or Lednicer format.

    :return: (name or None, list of (x, y)) ordered from the trailing edge,
             over the upper surface, to the trailing edge again (Selig order).
    """
    lines = text.strip().splitlines()
    name = None
    if lines and _numeric_pair(lines[0]) is None:
        name = lines[0].strip() or None
        lines = lines[1:]

    rows = [line for line in lines if line.strip()]
    first = _numeric_pair(rows[0]) if rows else None

    # Lednicer: a line giving the number of upper and lower points (both > 1),
    # then the upper surface LE->TE, then the lower surface LE->TE.
    if first is not None and first[0] > 1.5 and first[1] > 1.5:
        n_upper, n_lower = int(round(first[0])), int(round(first[1]))
        points = [p for p in (_numeric_pair(r) for r in rows[1:]) if p is not None]
        if len(points) != n_upper + n_lower:
            raise ValueError(
                f"Lednicer file declares {n_upper}+{n_lower} points but contains {len(points)}."
            )
        upper, lower = points[:n_upper], points[n_upper:]
        if upper[0] == lower[0]:
            lower = lower[1:]  # shared leading-edge point
        return name, list(reversed(upper)) + lower

    coords = [p for p in (_numeric_pair(r) for r in rows) if p is not None]
    return name, coords


class Airfoil:
    """
    A 2D airfoil geometry.

    Create one from coordinates, a coordinate file, or a NACA designation::

        Airfoil(coords=[(1.0, 0.0013), ..., (1.0, -0.0013)], name="My foil")
        Airfoil.from_file("naca2412.dat")     # Selig or Lednicer format
        Airfoil.naca("2412")                  # generated by XFOIL itself

    Coordinates should run from the trailing edge over the upper surface to
    the leading edge and back along the lower surface (Selig order), as
    XFOIL expects.
    """

    def __init__(self, name: str = None, coords: Sequence[Tuple[float, float]] = None,
                 executable: str = None, timeout: float = DEFAULT_TIMEOUT):
        """
        :param name: Name written into the airfoil file given to XFOIL.
        :param coords: Sequence of (x, y) pairs.
        :param executable: Deprecated; pass ``executable`` to :func:`analyze` instead.
        :param timeout: Deprecated; pass ``timeout`` to :func:`analyze` instead.
        """
        if coords is None:
            raise ValueError("Must provide 'coords' (or use Airfoil.naca / Airfoil.from_file).")
        self.coords = [(float(x), float(y)) for x, y in coords]
        if len(self.coords) < 3:
            raise ValueError("An airfoil needs at least 3 coordinate points.")
        self.name = name if name is not None else "PythonXfoil Airfoil"
        self.naca_designation = None
        # Settings for the legacy set_analysis_params / run_analysis API.
        self.executable = executable
        self.timeout = timeout
        self.Re = None
        self.M = 0.0
        self.alpha = None
        self.alpha_start = None
        self.alpha_end = None
        self.alpha_step = None

    @classmethod
    def naca(cls, designation: str) -> "Airfoil":
        """
        A NACA 4- or 5-digit airfoil, generated by XFOIL's own ``NACA`` command.

        :param designation: e.g. ``"2412"``, ``"0012"`` or ``"23012"``.
        """
        digits = str(designation).upper().replace("NACA", "").strip()
        if not (digits.isdigit() and len(digits) in (4, 5)):
            raise ValueError(f"Expected a 4- or 5-digit NACA designation, got {designation!r}.")
        foil = cls(name=f"NACA {digits}", coords=[(1, 0), (0, 0), (1, 0)])
        foil.coords = None  # geometry is generated inside XFOIL
        foil.naca_designation = digits
        return foil

    @classmethod
    def from_file(cls, path, name: str = None) -> "Airfoil":
        """
        Load an airfoil from a coordinate file in Selig or Lednicer format.

        :param path: Path to the .dat file.
        :param name: Optional name; defaults to the file's name line, or the file name.
        """
        with open(path) as f:
            return cls.from_text(f.read(), name=name or None,
                                 default_name=os.path.splitext(os.path.basename(str(path)))[0])

    @classmethod
    def from_text(cls, text: str, name: str = None, default_name: str = None) -> "Airfoil":
        """Create an airfoil from the text of a Selig or Lednicer coordinate file."""
        file_name, coords = _parse_dat(text)
        return cls(name=name or file_name or default_name, coords=coords)

    def _write(self, path):
        with open(path, "w") as f:
            f.write(f"{self.name}\n")
            for x, y in self.coords:
                f.write(f"{x:.6f} {y:.6f}\n")

    def __repr__(self):
        if self.naca_designation:
            return f"<Airfoil NACA {self.naca_designation}>"
        return f"<Airfoil name='{self.name}' with {len(self.coords)} points>"

    # ---- Legacy API (deprecated) ----------------------------------------

    def set_analysis_params(self, Re, alpha_start, M=None, alpha_end=None, alpha_step=None):
        """
        Deprecated: use :func:`analyze` or :func:`analyze_many`.

        Pass scalars for a single analysis, or equal-length lists for ``Re``,
        ``alpha_start`` and ``M`` for ``run_multithreaded_analysis``.
        """
        if (alpha_end is None) != (alpha_step is None):
            raise ValueError("For multiple AoAs, both alpha_end and alpha_step must be provided. "
                             "For a single AoA, omit both alpha_end and alpha_step.")

        if isinstance(Re, (list, tuple)):
            n = len(Re)
            if not isinstance(alpha_start, (list, tuple)):
                alpha_start = [alpha_start] * n
            if M is None:
                M = [0.0] * n
            elif not isinstance(M, (list, tuple)):
                M = [M] * n
            if not (len(alpha_start) == len(M) == n):
                raise ValueError("Re, alpha_start and M lists must all be the same length.")
            self.Re_list = list(Re)
            self.alpha_start_list = list(alpha_start)
            self.M_list = list(M)
            self.alpha_end = alpha_end
            self.alpha_step = alpha_step
            return

        self.Re = Re
        self.alpha_start = alpha_start
        self.M = M if M is not None else 0.0
        self.alpha_end = alpha_end
        self.alpha_step = alpha_step
        self.alpha = self._alphas(alpha_start)

    def _alphas(self, alpha_start):
        if self.alpha_end is None:
            return [alpha_start]
        return alpha_range(alpha_start, self.alpha_end, self.alpha_step)

    def run_analysis(self, iters: int = DEFAULT_MAX_ITER):
        """
        Deprecated: use :func:`analyze`, which returns a :class:`Polar`.

        :return: dict of lists: {"alpha", "Cl", "Cd", "Cm"}.
        """
        warnings.warn("Airfoil.run_analysis is deprecated; use pythonxfoil.analyze().",
                      DeprecationWarning, stacklevel=2)
        if self.Re is None or self.alpha is None:
            raise AttributeError("Analysis parameters (Re, alpha) must be set before calling run_analysis.")
        polar = analyze(self, Re=self.Re, M=self.M, alpha=self.alpha, max_iter=iters,
                        executable=self.executable, timeout=self.timeout)
        return _legacy_dict(polar)

    def run_multithreaded_analysis(self, iters: int = DEFAULT_MAX_ITER, max_workers: int = None):
        """
        Deprecated: use :func:`analyze_many`, which returns a list of :class:`Polar`.

        :return: list of dicts {"alpha", "Cl", "Cd", "Cm", "Re", "M"}, in input order.
        """
        warnings.warn("Airfoil.run_multithreaded_analysis is deprecated; "
                      "use pythonxfoil.analyze_many().", DeprecationWarning, stacklevel=2)
        if not hasattr(self, "Re_list"):
            raise AttributeError("Analysis parameters (Re, alpha_start, M) must be set as lists "
                                 "before calling run_multithreaded_analysis.")
        cases = [dict(Re=Re, M=M, alpha=self._alphas(a0))
                 for Re, a0, M in zip(self.Re_list, self.alpha_start_list, self.M_list)]
        polars = analyze_many(self, cases, max_workers=max_workers, max_iter=iters,
                              executable=self.executable, timeout=self.timeout)
        results = []
        for polar in polars:
            d = _legacy_dict(polar)
            d["Re"], d["M"] = polar.Re, polar.M
            results.append(d)
        return results


def _legacy_dict(polar):
    return {"alpha": list(polar.alpha), "Cl": list(polar.CL),
            "Cd": list(polar.CD), "Cm": list(polar.CM)}


def alpha_range(start: float, end: float, step: float) -> List[float]:
    """
    Angles from ``start`` to ``end`` inclusive, spaced by ``step``.

    Unlike ``range``/``numpy.arange``, the end point is included and float
    rounding never drops the last value. The sign of ``step`` is ignored.
    """
    if step == 0:
        raise ValueError("step must be non-zero.")
    step = abs(step)
    span = abs(end - start)
    num_steps = int(math.floor(span / step + 1e-9)) + 1
    sign = 1 if end >= start else -1
    return [round(start + sign * i * step, 10) for i in range(num_steps)]


# Kept for backwards compatibility with earlier internal use.
_alpha_sequence = alpha_range


# --------------------------------------------------------------------------
# Results
# --------------------------------------------------------------------------

@dataclass
class Polar:
    """
    The result of one XFOIL analysis.

    The coefficient lists only hold converged points, in the order they
    were run. Requested angles (or CL values) that XFOIL could not
    converge are listed in ``unconverged``.
    """

    alpha: List[float] = field(default_factory=list)
    CL: List[float] = field(default_factory=list)
    CD: List[float] = field(default_factory=list)
    CDp: List[float] = field(default_factory=list)
    CM: List[float] = field(default_factory=list)
    top_xtr: List[float] = field(default_factory=list)
    bot_xtr: List[float] = field(default_factory=list)

    airfoil: str = ""
    Re: Optional[float] = None          # None for an inviscid analysis
    M: float = 0.0
    ncrit: Optional[float] = None
    xtr: Optional[Tuple[float, float]] = None
    unconverged: List[float] = field(default_factory=list)

    @property
    def viscous(self) -> bool:
        return self.Re is not None

    @property
    def CDf(self) -> List[float]:
        """Skin friction drag, CD - CDp."""
        return [round(cd - cdp, 6) for cd, cdp in zip(self.CD, self.CDp)]

    def __len__(self):
        return len(self.alpha)

    def to_dict(self) -> dict:
        """Plain dict of all fields (e.g. for ``pandas.DataFrame(polar.to_dict())``)."""
        return asdict(self)


def _parse_polar(text):
    """
    Parse an XFOIL polar file into a dict of column lists keyed by Polar
    attribute name. Columns are located by their header names, so builds
    with extra columns (e.g. Top_Itr / Bot_Itr) are handled.
    """
    results = {attr: [] for attr in _POLAR_COLUMNS.values()}
    columns = None

    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if columns is None:
            if tokens[0] == "alpha" and "CL" in tokens:
                columns = {_POLAR_COLUMNS[t]: i for i, t in enumerate(tokens) if t in _POLAR_COLUMNS}
            continue
        if set(tokens[0]) <= set("-"):
            continue  # the ------ separator row
        try:
            values = [float(t) for t in tokens]
        except ValueError:
            continue
        if max(columns.values()) >= len(values):
            continue
        for attr, idx in columns.items():
            results[attr].append(values[idx])

    return results


# --------------------------------------------------------------------------
# Running XFOIL
# --------------------------------------------------------------------------

def _as_list(value, what):
    if value is None:
        return None
    if isinstance(value, Real):
        return [float(value)]
    try:
        values = [float(v) for v in value]
    except TypeError:
        raise TypeError(f"{what} must be a number or an iterable of numbers.") from None
    if not values:
        raise ValueError(f"{what} must not be empty.")
    return values


def _build_script(airfoil, Re, M, points, mode, max_iter, ncrit, xtr, n_panels, init_each=False):
    """
    Build the XFOIL command script for one analysis.

    Every prompt XFOIL raises is answered explicitly so the script never
    runs out of sync with XFOIL's menus. With ``init_each``, the boundary
    layer is reinitialised before every point so a failed point cannot
    spoil the next one.
    """
    cmds = ["PLOP", "G F", ""]  # graphics off, so XFOIL runs headless

    if airfoil.naca_designation:
        cmds.append(f"NACA {airfoil.naca_designation}")
    else:
        # The file's first line carries the name, so XFOIL won't prompt for one.
        cmds.append(f"LOAD {_AIRFOIL_FILE}")

    cmds += ["PPAR", f"N {int(n_panels)}", "", ""]  # repanel
    cmds.append("OPER")

    if Re is not None:
        cmds += ["VPAR", f"N {ncrit:g}", f"XTR {xtr[0]:g} {xtr[1]:g}", ""]
        cmds.append(f"VISC {Re:g}")
    cmds.append(f"MACH {M:g}")
    cmds.append(f"ITER {int(max_iter)}")

    # Accumulate converged points straight into the polar file, so points
    # already solved are kept even if XFOIL dies later on.
    cmds += ["PACC", _POLAR_FILE, ""]

    command = "ALFA" if mode == "alpha" else "CL"
    for p in points:
        if init_each and Re is not None:
            cmds.append("INIT")
        cmds.append(f"{command} {p:g}")

    cmds += [
        "PACC",   # stop accumulating
        "",       # leave OPER
        "QUIT",
    ]
    return "\n".join(cmds) + "\n"


def _match(requested, achieved, tol):
    """
    Pair each achieved value with the index of the requested point it
    answers. Returns (list of requested index or None per achieved value,
    list of requested values that were never achieved).
    """
    used = set()
    owners = []
    for a in achieved:
        idx = next((i for i, r in enumerate(requested) if i not in used and abs(a - r) <= tol), None)
        if idx is not None:
            used.add(idx)
        owners.append(idx)
    missing = [r for i, r in enumerate(requested) if i not in used]
    return owners, missing


def _unconverged(requested, achieved, tol):
    return _match(requested, achieved, tol)[1]


def _run_xfoil(exe, airfoil, script, timeout, label):
    """Run one XFOIL process in a fresh temp dir; return the polar columns."""
    tmpdir = tempfile.mkdtemp(prefix="pythonxfoil_")
    try:
        if not airfoil.naca_designation:
            airfoil._write(os.path.join(tmpdir, _AIRFOIL_FILE))
        try:
            proc = subprocess.Popen(
                [exe],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                cwd=tmpdir,
                text=True,
                errors="replace",
            )
        except OSError as e:
            raise XfoilError(f"Could not start XFOIL ({exe}): {e}") from e

        try:
            output, _ = proc.communicate(script, timeout=timeout)
        except subprocess.TimeoutExpired:
            proc.kill()
            try:
                # Collect what XFOIL printed, but don't wait on a stuck pipe.
                output, _ = proc.communicate(timeout=5)
            except subprocess.TimeoutExpired:
                output = None
            raise XfoilTimeoutError(f"XFOIL did not finish within {timeout} s ({label}).",
                                    output) from None

        polar_path = os.path.join(tmpdir, _POLAR_FILE)
        if not os.path.exists(polar_path):
            raise XfoilError(
                f"XFOIL exited with code {proc.returncode} without writing a polar ({label})."
                f"{_fpe_hint(proc.returncode)}",
                output,
            )
        with open(polar_path) as f:
            columns = _parse_polar(f.read())
    finally:
        # ignore_errors: on Windows a killed process can briefly keep files open.
        shutil.rmtree(tmpdir, ignore_errors=True)

    if proc.returncode != 0 and not columns["alpha"]:
        raise XfoilError(f"XFOIL exited with code {proc.returncode} ({label})."
                         f"{_fpe_hint(proc.returncode)}", output)
    return columns


def analyze(airfoil: Airfoil,
            Re: Optional[float] = None,
            alpha: Union[float, Iterable[float], None] = None,
            *,
            cl: Union[float, Iterable[float], None] = None,
            M: float = 0.0,
            ncrit: float = DEFAULT_NCRIT,
            xtr: Tuple[float, float] = (1.0, 1.0),
            n_panels: int = DEFAULT_PANELS,
            max_iter: int = DEFAULT_MAX_ITER,
            retry_unconverged: bool = True,
            timeout: float = DEFAULT_TIMEOUT,
            executable: Optional[str] = None) -> Polar:
    """
    Run one XFOIL analysis and return its polar.

    :param airfoil: The :class:`Airfoil` to analyse.
    :param Re: Reynolds number. ``None`` runs an inviscid analysis.
    :param alpha: Angle(s) of attack in degrees: a number or an iterable,
                  e.g. ``range(0, 11)`` or ``alpha_range(-2, 10, 0.5)``.
    :param cl: Target lift coefficient(s) instead of ``alpha``.
    :param M: Mach number.
    :param ncrit: e^N transition criterion (9 is XFOIL's default, a clean wind tunnel).
    :param xtr: Forced transition location (x/c) on the (top, bottom) surfaces.
                1.0 means free transition.
    :param n_panels: Number of panels used to repanel the airfoil.
    :param max_iter: Maximum viscous iterations per point (XFOIL ``ITER``).
    :param retry_unconverged: After a failed point XFOIL often fails the
                  following ones too. If True, points that did not converge
                  are retried once in a second XFOIL run, with the boundary
                  layer reinitialised before each.
    :param timeout: Maximum wall-clock time in seconds for each XFOIL process.
    :param executable: Path to XFOIL; defaults to ``XFOIL_EXECUTABLE`` then PATH.
    :raises XfoilNotFoundError, XfoilTimeoutError, XfoilError:
    """
    if not isinstance(airfoil, Airfoil):
        raise TypeError("airfoil must be an Airfoil (see Airfoil.naca / Airfoil.from_file).")
    if (alpha is None) == (cl is None):
        raise ValueError("Give exactly one of alpha or cl.")
    mode = "alpha" if alpha is not None else "cl"
    points = _as_list(alpha if mode == "alpha" else cl, mode)
    if Re is not None and Re <= 0:
        raise ValueError("Re must be positive (or None for inviscid).")
    if not 0 <= M < 1:
        raise ValueError("M must be in [0, 1).")
    xtr = (float(xtr[0]), float(xtr[1]))

    exe = find_xfoil(executable)
    label = f"{airfoil.name}, Re={'inviscid' if Re is None else format(Re, 'g')}, M={M:g}"
    key = "alpha" if mode == "alpha" else "CL"
    tol = 1e-3 if mode == "alpha" else 5e-4

    def run(pts, init_each):
        script = _build_script(airfoil, Re, M, pts, mode, max_iter, ncrit, xtr, n_panels, init_each)
        return _run_xfoil(exe, airfoil, script, timeout, label)

    columns = run(points, init_each=False)
    owners, missing = _match(points, columns[key], tol)

    if missing and retry_unconverged and Re is not None:
        retry = run(missing, init_each=True)
        # Merge both runs and put the rows back in the requested order.
        rows = [(o, {k: v[i] for k, v in columns.items()}) for i, o in enumerate(owners)]
        free = [i for i in range(len(points)) if i not in owners]
        retry_owners, missing = _match([points[i] for i in free], retry[key], tol)
        rows += [(free[o], {k: v[i] for k, v in retry.items()})
                 for i, o in enumerate(retry_owners) if o is not None]
        rows.sort(key=lambda r: len(points) if r[0] is None else r[0])
        columns = {k: [row[k] for _, row in rows] for k in columns}

    return Polar(
        **columns,
        airfoil=airfoil.name,
        Re=Re,
        M=M,
        ncrit=ncrit if Re is not None else None,
        xtr=xtr if Re is not None else None,
        unconverged=missing,
    )


def analyze_many(airfoil: Optional[Airfoil], cases: Sequence[dict], *,
                 max_workers: Optional[int] = None, **common) -> List[Polar]:
    """
    Run several analyses in parallel, one XFOIL process each.

    :param airfoil: Airfoil used by every case that doesn't set its own ``airfoil``.
    :param cases: One dict per analysis, with any :func:`analyze` keyword
                  arguments, e.g. ``[{"Re": 1e5}, {"Re": 1e6, "M": 0.3}]``.
    :param max_workers: Maximum parallel XFOIL processes (default: CPU count).
    :param common: Keyword arguments applied to every case (a case's own value wins).
    :return: One :class:`Polar` per case, in the same order as ``cases``.
    """
    jobs = []
    for case in cases:
        kwargs = {**common, **case}
        foil = kwargs.pop("airfoil", airfoil)
        jobs.append((foil, kwargs))

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers or os.cpu_count() or 1) as pool:
        futures = [pool.submit(analyze, foil, **kwargs) for foil, kwargs in jobs]
        return [f.result() for f in futures]


class Utils:
    @staticmethod
    def parse_coords(raw_text: str):
        """
        Convert coordinate file text (Selig or Lednicer) into a list of (x, y) tuples.

        Prefer :meth:`Airfoil.from_file` or :meth:`Airfoil.from_text`.
        """
        return _parse_dat(raw_text)[1]
