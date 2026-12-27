"""Configuration dataclass and GetPot .prm writer for NextGenPB Lite."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


def _escape_getpot_value(value: str) -> str:
    """Escape spaces for GetPot single-token option values."""
    if r"\ " in value:
        return value
    return value.replace(" ", r"\ ")


@dataclass
class PBOptions:
    """Solver configuration matching NextGenPB's GetPot ``.prm`` schema."""

    # [input]
    filetype: str = "pqr"
    filename: str = ""
    radius_file: str = "radius.siz"
    charge_file: str = "charge.crg"
    write_pqr: int = 0
    name_pqr: str = "output.pqr"

    # [mesh]
    mesh_shape: int = 0
    perfil1: float = 0.8
    perfil2: float = 0.5
    scale: float = 2.0
    cx_foc: float = 0.0
    cy_foc: float = 0.0
    cz_foc: float = 0.0
    n_grid: int = 10
    refine_radii: tuple[float, ...] = ()
    max_cell: float = 2.0
    unilevel: int = 6
    outlevel: int = 1
    maxlevel: int = 9
    minlevel: int = 3
    loc_refinement: int = 0
    rand_center: int = 0
    x1: float = -16.0
    x2: float = 16.0
    y1: float = -16.0
    y2: float = 16.0
    z1: float = -16.0
    z2: float = 16.0
    refine_box: int = 0
    refine_x1: float = -4.0
    refine_x2: float = 4.0
    refine_y1: float = -4.0
    refine_y2: float = 4.0
    refine_z1: float = -4.0
    refine_z2: float = 4.0

    # [model]
    linearized: int = 1
    bc_type: int = 1
    molecular_dielectric_constant: float = 2.0
    solvent_dielectric_constant: float = 80.0
    ionic_strength: float = 0.145
    T: float = 298.15
    calc_energy: int = 2
    calc_coulombic: int = 1
    atoms_write: int = 0
    potential_map: int = 0
    eps_map: int = 0
    surf_write: int = 0

    # [surface]
    surface_type: int = 0
    surface_parameter: float = 1.4
    stern_layer_surf: int = 0
    stern_layer_thickness: float = 2.0
    number_of_threads: int = 1

    # [algorithm]
    # "lis", or the faster "mixed", which ignores solver_options
    linear_solver: str = "lis"
    # 1-norm of the residual at which the mixed solver stops
    tolerance: float = 1e-4
    solver_options: str = (
        "-p ssor -ssor_omega 0.54 -i cg -tol 1.e-2 -print 2 -conv_cond 2 -tol_w 0"
    )

    def to_prm(self) -> str:
        """Render options in NextGenPB's GetPot ``.prm`` format."""
        escaped_solver_opts = _escape_getpot_value(self.solver_options)
        radii = _escape_getpot_value(" ".join(map(str, self.refine_radii)))
        lines = [
            "[input]",
            f"filetype = {self.filetype}",
            f"filename = {self.filename}",
            f"radius_file = {self.radius_file}",
            f"charge_file = {self.charge_file}",
            f"write_pqr = {self.write_pqr}",
            f"name_pqr = {self.name_pqr}",
            "[../]",
            "",
            "[mesh]",
            f"mesh_shape = {self.mesh_shape}",
            f"perfil1 = {self.perfil1}",
            f"perfil2 = {self.perfil2}",
            f"scale = {self.scale}",
            f"cx_foc = {self.cx_foc}",
            f"cy_foc = {self.cy_foc}",
            f"cz_foc = {self.cz_foc}",
            f"n_grid = {self.n_grid}",
            *([f"refine_radii = {radii}"] if radii else []),
            f"max_cell = {self.max_cell}",
            f"unilevel = {self.unilevel}",
            f"outlevel = {self.outlevel}",
            f"maxlevel = {self.maxlevel}",
            f"minlevel = {self.minlevel}",
            f"loc_refinement = {self.loc_refinement}",
            f"rand_center = {self.rand_center}",
            f"x1 = {self.x1}",
            f"x2 = {self.x2}",
            f"y1 = {self.y1}",
            f"y2 = {self.y2}",
            f"z1 = {self.z1}",
            f"z2 = {self.z2}",
            f"refine_box = {self.refine_box}",
            f"refine_x1 = {self.refine_x1}",
            f"refine_x2 = {self.refine_x2}",
            f"refine_y1 = {self.refine_y1}",
            f"refine_y2 = {self.refine_y2}",
            f"refine_z1 = {self.refine_z1}",
            f"refine_z2 = {self.refine_z2}",
            "[../]",
            "",
            "[model]",
            f"linearized = {self.linearized}",
            f"bc_type = {self.bc_type}",
            f"molecular_dielectric_constant = {self.molecular_dielectric_constant}",
            f"solvent_dielectric_constant = {self.solvent_dielectric_constant}",
            f"ionic_strength = {self.ionic_strength}",
            f"T = {self.T}",
            f"calc_energy = {self.calc_energy}",
            f"calc_coulombic = {self.calc_coulombic}",
            f"atoms_write = {self.atoms_write}",
            "map_type = vtu",
            f"potential_map = {self.potential_map}",
            f"eps_map = {self.eps_map}",
            f"surf_write = {self.surf_write}",
            "[../]",
            "",
            "[surface]",
            f"surface_type = {self.surface_type}",
            f"surface_parameter = {self.surface_parameter}",
            f"stern_layer_surf = {self.stern_layer_surf}",
            f"stern_layer_thickness = {self.stern_layer_thickness}",
            f"number_of_threads = {self.number_of_threads}",
            "[../]",
            "",
            "[algorithm]",
            f"linear_solver = {self.linear_solver}",
            f"tolerance = {self.tolerance}",
            f"solver_options = {escaped_solver_opts}",
            "[../]",
            "",
        ]
        return "\n".join(lines)

    def write(self, path: str | Path) -> Path:
        """Write options to ``path`` and return the resolved path."""
        target = Path(path)
        target.write_text(self.to_prm(), encoding="utf-8")
        return target


def write_options_file(options: PBOptions, path: str | Path) -> Path:
    """Write a :class:`PBOptions` instance to ``path``."""
    return options.write(path)
