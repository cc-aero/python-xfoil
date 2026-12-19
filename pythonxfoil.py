"""
PythonXfoil: a thin Python interface for running XFOIL analyses.

Author: @cc-aero
"""

import concurrent.futures
import math
import os
import shutil
import subprocess
import tempfile

__all__ = [
    "Airfoil",
    "Utils",
    "XfoilError",
    "XfoilNotFoundError",
    "XfoilTimeoutError",
    "find_xfoil",
]

# Environment variable that may hold the path to the XFOIL executable.
XFOIL_ENV_VAR = "XFOIL_EXECUTABLE"

# Default wall-clock limit (seconds) for a single XFOIL process.
DEFAULT_TIMEOUT = 60.0

# Panel count used for repanelling (PPAR N).
DEFAULT_PANELS = 200

# File names used inside the per-run temporary directory. XFOIL truncates
# long paths, so XFOIL is run with the temp directory as its working
# directory and only ever sees these short relative names.
_AIRFOIL_FILE = "airfoil.dat"
_POLAR_FILE = "polar.txt"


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


def _alpha_sequence(alpha_start, alpha_end, alpha_step):
    """Build the list of angles of attack for a sweep, inclusive of both ends."""
    if alpha_step == 0:
        raise ValueError("alpha_step must be non-zero.")
    step = abs(alpha_step)
    span = abs(alpha_end - alpha_start)
    # Round to absorb floating point error (e.g. 4 / 0.1 = 39.9999...).
    num_steps = int(math.floor(span / step + 1e-9)) + 1
    sign = 1 if alpha_end >= alpha_start else -1
    return [round(alpha_start + sign * i * step, 10) for i in range(num_steps)]


def _build_script(Re, M, alpha, iters, panels=DEFAULT_PANELS):
    """
    Build the XFOIL command script for one analysis.

    Every prompt XFOIL raises is answered explicitly so the script never
    runs out of sync with XFOIL's menus.
    """
    cmds = [
        # Disable graphics so XFOIL runs without a display.
        "PLOP", "G F", "",
        # Load geometry; the file's first line carries the name, so XFOIL
        # does not prompt for one.
        f"LOAD {_AIRFOIL_FILE}",
        # Repanel.
        "PPAR", f"N {int(panels)}", "", "",
        # Operating point.
        "OPER",
        f"VISC {Re:g}",
        f"MACH {M:.4f}",
        f"ITER {int(iters)}",
        # Accumulate converged points straight into the polar file, so
        # points already solved are kept even if XFOIL dies later on.
        "PACC", _POLAR_FILE, "",
    ]

    if len(alpha) == 1:
        cmds.append(f"ALFA {alpha[0]:g}")
    else:
        step = alpha[1] - alpha[0]
        cmds.append(f"ASEQ {alpha[0]:g} {alpha[-1]:g} {step:g}")

    cmds += [
        "PACC",   # stop accumulating (closes the polar file)
        "",       # leave OPER
        "QUIT",
    ]
    return "\n".join(cmds) + "\n"


def _parse_polar(text):
    """
    Parse an XFOIL polar file.

    Columns are located by their header names, so files with extra columns
    (e.g. Top_Itr / Bot_Itr in some XFOIL builds) are handled.

    :return: dict with lists for "alpha", "Cl", "Cd", "Cm".
    """
    results = {"alpha": [], "Cl": [], "Cd": [], "Cm": []}
    wanted = {"alpha": "alpha", "CL": "Cl", "CD": "Cd", "CM": "Cm"}
    columns = None

    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if columns is None:
            if tokens[0] == "alpha" and "CL" in tokens:
                columns = {wanted[t]: i for i, t in enumerate(tokens) if t in wanted}
            continue
        if set(tokens[0]) <= set("-"):
            continue  # the ------ separator row
        try:
            values = [float(t) for t in tokens]
        except ValueError:
            continue
        if max(columns.values()) >= len(values):
            continue
        for key, idx in columns.items():
            results[key].append(values[idx])

    return results


def _run_xfoil(name, coords, Re, M, alpha, iters, executable=None, timeout=DEFAULT_TIMEOUT):
    """
    Run one XFOIL process in an isolated temporary directory and return
    the parsed polar. Safe to call concurrently from multiple threads.
    """
    exe = find_xfoil(executable)
    script = _build_script(Re, M, alpha, iters)

    with tempfile.TemporaryDirectory(prefix="pythonxfoil_") as tmpdir:
        with open(os.path.join(tmpdir, _AIRFOIL_FILE), "w") as f:
            f.write(f"{name}\n")
            for x, y in coords:
                f.write(f"{x:.6f} {y:.6f}\n")

        try:
            proc = subprocess.run(
                [exe],
                input=script,
                cwd=tmpdir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                errors="replace",
                timeout=timeout,
            )
        except subprocess.TimeoutExpired as e:
            out = e.output
            if isinstance(out, bytes):
                out = out.decode("utf-8", errors="replace")
            raise XfoilTimeoutError(
                f"XFOIL did not finish within {timeout} s (Re={Re:g}, M={M:g}).", out
            ) from None
        except OSError as e:
            raise XfoilError(f"Could not start XFOIL ({exe}): {e}") from e

        polar_path = os.path.join(tmpdir, _POLAR_FILE)
        if not os.path.exists(polar_path):
            raise XfoilError(
                f"XFOIL exited with code {proc.returncode} without writing a polar."
                f"{_fpe_hint(proc.returncode)}",
                proc.stdout,
            )
        with open(polar_path) as f:
            results = _parse_polar(f.read())

    if proc.returncode != 0 and not results["alpha"]:
        raise XfoilError(f"XFOIL exited with code {proc.returncode}.{_fpe_hint(proc.returncode)}",
                         proc.stdout)
    return results


def _fpe_hint(returncode):
    """Explain the floating point crash seen with some packaged XFOIL builds."""
    if returncode in (-8, 136):  # SIGFPE
        return (" XFOIL crashed with a floating point exception. Some packaged builds "
                "(e.g. Debian/Ubuntu 'apt install xfoil') are compiled to abort on these; "
                "see the README's Troubleshooting section.")
    return ""


class Airfoil:
    """
    Represents a 2D airfoil for analysis.

    Example usage:
        coords = [(1.0, 0.0013), (0.95, 0.0114), ..., (1.0, -0.0013)]
        af = Airfoil(name="NACA2412", coords=coords)
        af.set_analysis_params(Re=1e6, alpha_start=0, alpha_end=10, alpha_step=2)
        print(af.run_analysis())
    """

    def __init__(self, name: str = None, coords: list = None, executable: str = None,
                 timeout: float = DEFAULT_TIMEOUT):
        """
        :param name: Name written into the airfoil file given to XFOIL.
        :param coords: A list of (x, y) tuples defining the airfoil geometry.
        :param executable: Optional path to the XFOIL executable. If omitted,
                           ``XFOIL_EXECUTABLE`` and then PATH are searched.
        :param timeout: Maximum time in seconds for each XFOIL run.
        """
        if coords is None:
            raise ValueError("Must provide 'coords'")
        self.coords = [(float(x), float(y)) for x, y in coords]
        self.name = name if name is not None else "PythonXfoil Airfoil"
        self.executable = executable
        self.timeout = timeout

        self.Re = None
        self.M = 0.0
        self.alpha = None
        self.alpha_start = None
        self.alpha_end = None
        self.alpha_step = None

    def set_analysis_params(self, Re, alpha_start, M=None, alpha_end=None, alpha_step=None):
        """
        Set parameters for the simulation.

        Pass scalars for a single analysis. Pass equal-length lists for
        ``Re``, ``alpha_start`` and ``M`` to set up several analyses for
        ``run_multithreaded_analysis``.

        :param Re: Reynolds number.
        :param alpha_start: Starting angle of attack (deg). For single-AoA runs this is the only AoA.
        :param M: Mach number (optional, default 0).
        :param alpha_end: Ending angle of attack (optional, needs alpha_step).
        :param alpha_step: Angle of attack increment (optional, needs alpha_end).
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
        return _alpha_sequence(alpha_start, self.alpha_end, self.alpha_step)

    def run_analysis(self, iters: int = 100):
        """
        Run XFOIL with the current parameters.

        :param iters: Maximum viscous iterations per operating point (XFOIL ITER).
        :return: dict of lists: {"alpha": [...], "Cl": [...], "Cd": [...], "Cm": [...]}.
                 Points that fail to converge are omitted by XFOIL.
        """
        if self.Re is None or self.alpha is None:
            raise AttributeError("Analysis parameters (Re, alpha) must be set before calling run_analysis.")
        return _run_xfoil(self.name, self.coords, self.Re, self.M, self.alpha, iters,
                          executable=self.executable, timeout=self.timeout)

    def run_multithreaded_analysis(self, iters: int = 100, max_workers: int = None):
        """
        Run one XFOIL process per (Re, alpha_start, M) set concurrently.

        :param iters: Maximum viscous iterations per operating point.
        :param max_workers: Maximum number of parallel XFOIL processes
                            (default: number of CPUs).
        :return: list of result dicts, in the same order as the input lists.
                 Each dict also carries the "Re" and "M" it was run at.
        """
        if not hasattr(self, "Re_list"):
            raise AttributeError("Analysis parameters (Re, alpha_start, M) must be set as lists "
                                 "before calling run_multithreaded_analysis.")
        if max_workers is None:
            max_workers = os.cpu_count() or 1

        jobs = list(zip(self.Re_list, self.alpha_start_list, self.M_list))
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = [
                executor.submit(_run_xfoil, self.name, self.coords, Re, M, self._alphas(a0), iters,
                                self.executable, self.timeout)
                for Re, a0, M in jobs
            ]
            results = [f.result() for f in futures]

        for (Re, _, M), res in zip(jobs, results):
            res["Re"] = Re
            res["M"] = M
        return results

    def __repr__(self):
        return f"<Airfoil name='{self.name}' with {len(self.coords)} points>"


class Utils:
    @staticmethod
    def parse_coords(raw_text: str):
        """
        Convert multiline coordinate text into a list of (x, y) tuples.

        Lines that do not start with two numbers (e.g. the name line of a
        .dat file) are skipped. Scientific notation is accepted.

        Example:
            coords = Utils.parse_coords(open("naca2412.dat").read())
            # coords -> [(1.0, 0.0013), (0.95, 0.0114), ..., (1.0, -0.0013)]
        """
        coords = []
        for line in raw_text.strip().splitlines():
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                coords.append((float(parts[0]), float(parts[1])))
            except ValueError:
                continue
        return coords
