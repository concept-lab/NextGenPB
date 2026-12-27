"""End-to-end tests for the pip-installed nextgenpb-lite package."""

from __future__ import annotations

import shutil
import subprocess
from dataclasses import replace
from pathlib import Path

import pytest

import nextgenpb_lite
from nextgenpb_lite import PBOptions, PBResult, get_binary_path, parse_output, prepare, run

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


def test_binary_exists_and_has_no_mpi_mumps_octave() -> None:
    binary = get_binary_path()
    assert binary.is_file()

    if shutil.which("ldd"):
        ldd_out = subprocess.check_output(["ldd", str(binary)], text=True).lower()
        for forbidden in ("libmpi", "libmumps", "libdmumps", "liboctave", "liboctinterp"):
            assert forbidden not in ldd_out, f"Unexpected linkage to {forbidden}:\n{ldd_out}"


def test_cli_entrypoint_runs_unitsphere(tmp_path: Path) -> None:
    exe = shutil.which("ngpb-lite")
    assert exe is not None, "ngpb-lite console script not found on PATH"

    proc = subprocess.run(
        [
            exe,
            "--prmfile",
            str(DATA_DIR / "options.prm"),
            "--pqrfile",
            str(DATA_DIR / "UNITSPHERE.pqr"),
        ],
        cwd=str(tmp_path),
        env={"OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"},
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    parsed = parse_output(proc.stdout)
    assert parsed["num_atoms"] == 7
    assert parsed["net_charge"] == pytest.approx(1.0)
    assert parsed["flux_charge"] == pytest.approx(1.0, rel=1e-4)
    assert parsed["polarization_energy"] == pytest.approx(-136.61, abs=0.5)


def test_python_api_unitsphere_with_outputs(tmp_path: Path) -> None:
    opts = PBOptions(
        scale=2.0,
        calc_energy=2,
        calc_coulombic=1,
        atoms_write=1,
        potential_map=1,
        eps_map=1,
    )
    res = run(
        DATA_DIR / "UNITSPHERE.pqr",
        options=opts,
        workdir=tmp_path,
        omp_num_threads=1,
    )
    assert res.returncode == 0
    assert res.num_atoms == 7
    assert res.net_charge == pytest.approx(1.0)
    assert res.flux_charge == pytest.approx(1.0, rel=1e-4)
    assert res.polarization_energy == pytest.approx(-136.61, abs=0.5)
    assert res.direct_ionic_energy == pytest.approx(-0.635, abs=0.05)
    assert "potential_map" in res.output_files
    assert "eps_map" in res.output_files
    assert "phi_on_atoms" in res.output_files
    assert res.output_files["potential_map"].stat().st_size > 0
    assert res.output_files["eps_map"].stat().st_size > 0
    assert res.output_files["phi_on_atoms"].stat().st_size > 0


def test_mumps_solver_is_rejected(tmp_path: Path) -> None:
    prm = tmp_path / "mumps.prm"
    prm.write_text(
        PBOptions().to_prm().replace("linear_solver = lis", "linear_solver = mumps"),
        encoding="utf-8",
    )
    res = run(
        DATA_DIR / "UNITSPHERE.pqr",
        prm_file=prm,
        workdir=tmp_path,
        omp_num_threads=1,
        check=False,
    )
    assert res.returncode != 0
    assert "supports only 'lis'" in res.stderr


def test_python_api_1ccm(tmp_path: Path) -> None:
    opts = PBOptions(scale=1.0, calc_energy=2, calc_coulombic=0)
    res = run(
        DATA_DIR / "1CCM.pqr",
        options=opts,
        workdir=tmp_path,
        omp_num_threads=1,
    )
    assert res.returncode == 0
    assert res.num_atoms == 642
    assert res.polarization_energy is not None and res.polarization_energy < 0.0
    assert res.timings


def test_focusing_box_much_smaller_than_domain(tmp_path: Path) -> None:
    # The domain is over 32 times wider than the focusing box.
    opts = PBOptions(
        mesh_shape=3, scale=4.0, n_grid=16, perfil2=0.005, calc_energy=1, calc_coulombic=0
    )
    res = run(
        DATA_DIR / "UNITSPHERE.pqr",
        options=opts,
        workdir=tmp_path,
        omp_num_threads=1,
    )
    assert res.num_quadrants is not None and res.num_quadrants > 16**3
    assert res.polarization_energy == pytest.approx(-136.61, abs=0.5)


def test_mesh_is_refined_around_the_charged_atoms(tmp_path: Path) -> None:
    atom = "ATOM  {0:5d}  X    X     1    {1:9.3f}   0.000    0.000  {2:.3f} 1.500\n"
    pqr = tmp_path / "pair.pqr"

    def solve(charges: tuple[float, float], **mesh: object) -> PBResult:
        pqr.write_text("".join(atom.format(i + 1, 30.0 * i, q) for i, q in enumerate(charges)))
        opts = PBOptions(mesh_shape=3, scale=4.0, perfil2=0.2, calc_energy=1, **mesh)
        return run(pqr, options=opts, workdir=tmp_path / "run", omp_num_threads=1)

    uniform = solve((1.0, 0.0), n_grid=160)
    one = solve((1.0, 0.0), refine_radii=(4, 8, 12))
    both = solve((1.0, 1.0), refine_radii=(4, 8, 12))
    coarse = solve((1.0, 0.0), refine_radii=(4, 8, 12), max_cell=4.0)

    for graded in (one, coarse):
        assert graded.polarization_energy == pytest.approx(uniform.polarization_energy, rel=2e-3)
    assert 4096 < coarse.num_quadrants < one.num_quadrants < both.num_quadrants
    assert both.num_quadrants < uniform.num_quadrants / 3


def test_coulombic_boundary_conditions_are_applied(tmp_path: Path) -> None:
    def potentials(bc_type: int) -> list[float]:
        opts = PBOptions(bc_type=bc_type, ionic_strength=0.0, atoms_write=1)
        res = run(
            DATA_DIR / "UNITSPHERE.pqr",
            options=opts,
            workdir=tmp_path / str(bc_type),
            omp_num_threads=1,
        )
        lines = res.output_files["phi_on_atoms"].read_text().splitlines()
        return [float(line.split()[-1]) for line in lines if line.strip()]

    # Without salt, the Coulombic boundary equals the analytic one for a unit charge.
    null, coulombic, analytic = (potentials(bc) for bc in (1, 2, 3))
    assert coulombic == pytest.approx(analytic, abs=1e-3)
    assert min(c - n for c, n in zip(coulombic, null)) > 0.1


def test_prepared_system_matches_separate_runs(tmp_path: Path) -> None:
    # Two atoms, so that the padding atoms of small molecules are also covered.
    atom = "ATOM  {0:5d}  X    X     1    {1:9.3f}   0.000    0.000  {2:.3f} 1.500\n"
    charge_sets = [(1.0, 0.0), (-0.3, 0.8), (1.0, 0.0)]
    opts = PBOptions(bc_type=2, calc_energy=2, calc_coulombic=1, atoms_write=1)

    def write_pqr(charges: tuple[float, float]) -> Path:
        pqr = tmp_path / "pair.pqr"
        pqr.write_text("".join(atom.format(i + 1, 2.0 * i, q) for i, q in enumerate(charges)))
        return pqr

    args = dict(options=opts, omp_num_threads=1)
    with prepare(write_pqr((0.0, 0.0)), workdir=tmp_path / "open", **args) as system:
        for charges in charge_sets:
            res = system.solve(charges)
            ref = run(write_pqr(charges), workdir=tmp_path / "ref", **args)
            assert res.num_quadrants == ref.num_quadrants
            for key in ("net_charge", "polarization_energy", "total_electrostatic_energy"):
                assert getattr(res, key) == pytest.approx(getattr(ref, key), rel=1e-6)
            assert (
                res.output_files["phi_on_atoms"].read_text()
                == ref.output_files["phi_on_atoms"].read_text()
            )

        with pytest.raises(subprocess.CalledProcessError) as error:
            system.solve([1.0])
        assert "Expected 2 numeric charges" in error.value.stderr


def _potential(result: PBResult) -> list[float]:
    lines = result.output_files["phi_on_atoms"].read_text().splitlines()
    return [float(line.split()[-1]) for line in lines]


@pytest.mark.parametrize("bc_type", [1, 2])
def test_mixed_solver_matches_lis(tmp_path: Path, bc_type: int) -> None:
    pqr = tmp_path / "pair.pqr"
    atom = "ATOM  {0:5d}  X    X     1    {1:9.3f}   0.000    0.000  1.000 1.500\n"
    pqr.write_text(atom.format(1, 0.0) + atom.format(2, 2.0))
    # One of the sets has no charge.
    charge_sets = [(1.0, 0.0), (-0.3, 0.8), (0.0, 0.0), (0.5, 0.5), (0.0, -1.0), (0.2, 0.1)]
    lis = PBOptions(
        filename=str(pqr),
        bc_type=bc_type,
        calc_energy=2,
        atoms_write=1,
        mesh_shape=3,
        scale=2.0,
        perfil2=0.2,
        refine_radii=(4, 8, 12),
        solver_options="-p ssor -ssor_omega 0.54 -i cg -tol 1e-6 -conv_cond 2 -tol_w 0",
    )
    mixed = replace(lis, linear_solver="mixed", tolerance=1e-7)

    results = []
    for options in (lis, mixed):
        workdir = tmp_path / options.linear_solver
        with prepare(options=options, workdir=workdir, omp_num_threads=1) as system:
            # Sets are solved in groups of different sizes.
            results.append([])
            for size in (3, 5, 6):
                results[-1] += [
                    (res, _potential(res)) for res in system.solve_many(charge_sets[:size])
                ]

    assert len(results[1]) == 14
    for (ref, phi_ref), (res, phi) in zip(*results):
        for key in ("net_charge", "polarization_energy", "direct_ionic_energy"):
            assert getattr(res, key) == pytest.approx(getattr(ref, key), rel=1e-5, abs=1e-6)
        assert phi == pytest.approx(phi_ref, abs=2e-3)


def test_mixed_solver_reports_an_unreachable_tolerance(tmp_path: Path) -> None:
    options = PBOptions(linear_solver="mixed", tolerance=0.0)
    with pytest.raises(subprocess.CalledProcessError) as error:
        run(DATA_DIR / "UNITSPHERE.pqr", options=options, workdir=tmp_path, omp_num_threads=1)
    assert "above the tolerance" in error.value.stderr


def test_reloaded_system_matches_separate_runs(tmp_path: Path) -> None:
    atom = "ATOM  {0:5d}  X    X     1    {1:9.3f}   0.000    0.000  {2:.3f} 1.500\n"
    pqr = tmp_path / "pair.pqr"
    mesh = dict(mesh_shape=3, scale=2.0, perfil2=0.2, refine_radii=(4, 8, 12))
    graded = PBOptions(filename=str(pqr), calc_energy=1, atoms_write=1, **mesh)
    uniform = PBOptions(filename=str(pqr), calc_energy=1, atoms_write=1)
    skin = replace(graded, surface_type=1, surface_parameter=0.45)

    system = None
    for charges, options in (
        ((1.0, 0.0), graded),
        ((0.0, 1.0), graded),
        ((0.0, 1.0), uniform),
        ((0.0, 1.0), skin),
    ):
        pqr.write_text("".join(atom.format(i + 1, 12.0 * i, q) for i, q in enumerate(charges)))
        if system is None:
            system = prepare(options=options, workdir=tmp_path / "open", omp_num_threads=1)
        else:
            system.reload(options)
        res = system.solve(charges)
        ref = run(options=options, workdir=tmp_path / "ref", omp_num_threads=1)
        assert res.num_quadrants == ref.num_quadrants
        assert res.polarization_energy == pytest.approx(ref.polarization_energy, rel=1e-4)
    system.close()
