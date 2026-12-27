"""Python wrapper API for invoking ngpb-lite and parsing its outputs."""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

from ._cli import get_binary_path
from .options import PBOptions

_FLOAT = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"

_PATTERNS: dict[str, tuple[re.Pattern[str], type]] = {
    "num_atoms": (re.compile(r"Number of atoms\s*:\s*(\d+)"), int),
    "num_nodes": (re.compile(r"\[Global\]\s*Total nodes\s*:.*?(\d+)\s*$", re.MULTILINE), int),
    "num_quadrants": (re.compile(r"\[Global\]\s*Total quadrants\s*:\s*(\d+)"), int),
    "net_charge": (re.compile(rf"Net charge \[e\]:\s*({_FLOAT})"), float),
    "flux_charge": (re.compile(rf"Flux charge \[e\]:\s*({_FLOAT})"), float),
    "polarization_energy": (
        re.compile(rf"Polarization energy \[kT\]:\s*({_FLOAT})"),
        float,
    ),
    "direct_ionic_energy": (
        re.compile(rf"Direct ionic energy \[kT\]:\s*({_FLOAT})"),
        float,
    ),
    "coulombic_energy": (
        re.compile(rf"Coulombic energy \[kT\]:\s*({_FLOAT})"),
        float,
    ),
    "total_electrostatic_energy": (
        re.compile(rf"Sum of electrostatic energy contributions \[kT\]:\s*({_FLOAT})"),
        float,
    ),
}

_TIMING_RE = re.compile(
    rf"^Event:\s*(.+?),\s*total hits:\s*\d+,\s*total time:\s*({_FLOAT})\s*s\.",
    re.MULTILINE,
)

_KNOWN_OUTPUT_FILES: dict[str, str] = {
    "potential_map": "potential_map_0000.vtu",
    "potential_map_pvtu": "total_potential_map.pvtu",
    "eps_map": "eps_map_0000.vtu",
    "eps_map_pvtu": "total_eps_map.pvtu",
    "phi_on_atoms": "phi_on_atoms.txt",
    "phi_nodes": "phi_nodes.txt",
    "phi_surf": "phi_surf.txt",
}


@dataclass
class PBResult:
    """Structured result returned by :func:`nextgenpb_lite.run`."""

    returncode: int
    stdout: str
    stderr: str
    workdir: Path
    num_atoms: int | None = None
    num_nodes: int | None = None
    num_quadrants: int | None = None
    net_charge: float | None = None
    flux_charge: float | None = None
    polarization_energy: float | None = None
    direct_ionic_energy: float | None = None
    coulombic_energy: float | None = None
    total_electrostatic_energy: float | None = None
    timings: dict[str, float] = field(default_factory=dict)
    output_files: dict[str, Path] = field(default_factory=dict)


def parse_output(stdout: str) -> dict[str, Any]:
    """Parse metrics, energies, and timings from ``ngpb-lite`` stdout."""
    parsed: dict[str, Any] = {}
    for key, (pattern, caster) in _PATTERNS.items():
        match = pattern.search(stdout)
        if match is not None:
            parsed[key] = caster(match.group(1))

    timings: dict[str, float] = {}
    for match in _TIMING_RE.finditer(stdout):
        timings[match.group(1).strip()] = float(match.group(2))
    parsed["timings"] = timings
    return parsed


def _setup(
    pqr_file: str | Path | None,
    prm_file: str | Path | None,
    options: PBOptions | None,
    workdir: str | Path | None,
    omp_num_threads: int | None,
    extra_args: Sequence[str] | None,
) -> tuple[list[str], Path, dict[str, str]]:
    """Return the command, working directory and environment of a calculation."""
    if prm_file is not None and options is not None:
        raise ValueError("Specify either 'prm_file' or 'options', not both.")
    if prm_file is None and pqr_file is None and (options is None or not options.filename):
        raise ValueError("Provide 'pqr_file', 'prm_file', or 'options' with 'filename'.")

    if workdir is None:
        run_dir = Path(tempfile.mkdtemp(prefix="ngpb_lite_"))
    else:
        run_dir = Path(workdir).resolve()
        run_dir.mkdir(parents=True, exist_ok=True)

    resolved_pqr = Path(pqr_file).resolve() if pqr_file is not None else None

    if prm_file is not None:
        resolved_prm = Path(prm_file).resolve()
    else:
        opts = options if options is not None else PBOptions()
        if resolved_pqr is not None and not opts.filename:
            opts = PBOptions(**{**opts.__dict__, "filename": str(resolved_pqr)})
        resolved_prm = opts.write(run_dir / "options.prm")

    cmd: list[str] = [str(get_binary_path()), "--prmfile", str(resolved_prm)]
    if resolved_pqr is not None:
        cmd.extend(["--pqrfile", str(resolved_pqr)])
    if extra_args:
        cmd.extend(extra_args)

    env = os.environ.copy()
    # Keep the thread manager loaded by TBB from reading the topology of all the CPUs
    # at startup, which takes 80 ms with 256 CPUs. It is not needed.
    env.setdefault("TCM_ENABLE", "0")
    env.setdefault("HWLOC_SYNTHETIC", "pu:1")
    if omp_num_threads is not None:
        env["OMP_NUM_THREADS"] = str(omp_num_threads)
    return cmd, run_dir, env


def run(
    pqr_file: str | Path | None = None,
    *,
    prm_file: str | Path | None = None,
    options: PBOptions | None = None,
    workdir: str | Path | None = None,
    omp_num_threads: int | None = None,
    check: bool = True,
    timeout: float | None = None,
    extra_args: Sequence[str] | None = None,
) -> PBResult:
    """Run ``ngpb-lite`` and return a parsed :class:`PBResult`.

    Provide either ``prm_file`` (path to an existing ``.prm`` file) or ``options``
    (:class:`PBOptions`). If neither is given, default :class:`PBOptions` are used
    and ``pqr_file`` must be provided.
    """
    cmd, run_dir, env = _setup(
        pqr_file, prm_file, options, workdir, omp_num_threads, extra_args
    )
    proc = subprocess.run(
        cmd,
        cwd=str(run_dir),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )

    if check and proc.returncode != 0:
        raise subprocess.CalledProcessError(
            proc.returncode, cmd, output=proc.stdout, stderr=proc.stderr
        )

    return _result(proc.returncode, proc.stdout, proc.stderr, run_dir)


def _result(returncode: int, stdout: str, stderr: str, run_dir: Path) -> PBResult:
    parsed = parse_output(stdout)
    output_files = {
        key: run_dir / fname
        for key, fname in _KNOWN_OUTPUT_FILES.items()
        if (run_dir / fname).is_file()
    }

    return PBResult(
        returncode=returncode,
        stdout=stdout,
        stderr=stderr,
        workdir=run_dir,
        num_atoms=parsed.get("num_atoms"),
        num_nodes=parsed.get("num_nodes"),
        num_quadrants=parsed.get("num_quadrants"),
        net_charge=parsed.get("net_charge"),
        flux_charge=parsed.get("flux_charge"),
        polarization_energy=parsed.get("polarization_energy"),
        direct_ionic_energy=parsed.get("direct_ionic_energy"),
        coulombic_energy=parsed.get("coulombic_energy"),
        total_electrostatic_energy=parsed.get("total_electrostatic_energy"),
        timings=parsed.get("timings", {}),
        output_files=output_files,
    )


class PreparedSystem:
    """Molecule with its surface, grid and matrix ready, returned by :func:`prepare`.

    The data stay in an open ``ngpb-lite`` process until :meth:`close`.
    """

    def __init__(self, cmd: list[str], run_dir: Path, env: dict[str, str]) -> None:
        self.workdir = run_dir
        self._stderr = run_dir / "stderr.txt"
        with self._stderr.open("w") as stderr:
            self._proc = subprocess.Popen(
                [*cmd, "--serve"],
                cwd=str(run_dir),
                env=env,
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=stderr,
                text=True,
            )
        self._preparation = self._read()

    def _read(self) -> str:
        lines: list[str] = []
        for line in self._proc.stdout:
            if line == "[ngpb-lite ready]\n":
                return "".join(lines)
            lines.append(line)
        self.close()
        raise subprocess.CalledProcessError(
            self._proc.returncode,
            self._proc.args,
            output="".join(lines),
            stderr=self._stderr.read_text(),
        )

    def solve(self, charges: Iterable[float]) -> PBResult:
        """Solve for new charges, given in the order of the input file.

        Output files are overwritten by the next call. Surface and map files, and
        the timings, are only written when the system is closed.
        """
        return self.solve_many([charges])[0]

    def solve_many(self, charge_sets: Iterable[Iterable[float]]) -> list[PBResult]:
        """Solve for several sets of charges, as :meth:`solve` does for one.

        The mixed solver takes less time to solve them together than one by one. The
        potentials on the atoms are written to a file for each set.
        """
        sets = [" ".join(repr(float(q)) for q in charges) for charges in charge_sets]
        if not sets:
            return []
        self._send(";".join(sets))
        results = []
        for i in range(len(sets)):
            output = self._preparation + self._read()
            result = _result(0, output, self._stderr.read_text(), self.workdir)
            if i and "phi_on_atoms" in result.output_files:
                result.output_files["phi_on_atoms"] = self.workdir / f"phi_on_atoms_{i}.txt"
            results.append(result)
        return results

    def reload(self, options: PBOptions | None = None) -> None:
        """Prepare the system again, after changing its molecule file or options.

        The surface is kept if the atoms and its parameters are the same, as when only
        the atoms with charge, around which the mesh is refined, change.
        """
        if options is not None:
            options.write(self.workdir / "options.prm")
        self._send("")
        self._preparation = self._read()

    def _send(self, line: str) -> None:
        try:
            self._proc.stdin.write(line + "\n")
            self._proc.stdin.flush()
        except BrokenPipeError:
            pass  # _read reports why the process ended

    def close(self) -> None:
        """End the process and free its memory."""
        if self._proc.returncode is None:
            self._proc.communicate()

    def __enter__(self) -> PreparedSystem:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()


def prepare(
    pqr_file: str | Path | None = None,
    *,
    prm_file: str | Path | None = None,
    options: PBOptions | None = None,
    workdir: str | Path | None = None,
    omp_num_threads: int | None = None,
    extra_args: Sequence[str] | None = None,
) -> PreparedSystem:
    """Prepare a molecule to be solved for several sets of charges.

    Takes the same input as :func:`run`; the charges in the file are not used.
    """
    return PreparedSystem(
        *_setup(pqr_file, prm_file, options, workdir, omp_num_threads, extra_args)
    )
