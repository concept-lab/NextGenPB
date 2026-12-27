/*
 *  Copyright (C) 2019-2025 Carlo de Falco
 *  Copyright (C) 2020-2021 Martina Politi
 *  Copyright (C) 2021-2025 Vincenzo Di Florio
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program. If not, see <https://www.gnu.org/licenses/>.
 */

#include <lis.h>

#include "pb_class.h"
#include "readpdb.h"
#include "vtk_class.h"

#include "wrapper_search.h"

int
cerca_atomo_wrapper (p8est_t *p4est,
                     p4est_topidx_t which_tree,
                     p8est_quadrant_t *quadrant,
                     p4est_locidx_t local_num,
                     void *point)
{

  poisson_boltzmann * pb_wrapper = static_cast<poisson_boltzmann*> (pb_global);
  return pb_wrapper->cerca_atomo (p4est, which_tree, quadrant, local_num,point);
}

// static char filename[255];

double crossings_t::start[3] = {0., 0., 0.};
double crossings_t::end[3] = {0., 0., 0.};

int_coord_t ray_cache_t::count_cache = 0;
int_coord_t ray_cache_t::count_new = 0;


void
print_map (const std::array<std::map<std::array<double, 2>, crossings_t, map_compare>, 3>& r);

void
print_point (const std::array<std::vector<std::array<double, 2>>,3>& r);
void
save_ray_cache (nlohmann::json& j, const std::map<std::array<double, 2>, crossings_t, map_compare>& r);


// Solves the system in the input files. Returns -1 if they must be read again.
static int
solve_system (int argc, char **argv, ray_cache_t & ray_cache)
{
  poisson_boltzmann pb;

  pb_global = (void *) (&pb);

  if (pb.parse_options (argc, argv))
    return 1;

  {
    std::ifstream inputfile (pb.pqrfilename);

    if (pb.filetype == "pdb") {
      std::cout << "Reading PDB file: " << pb.pqrfilename << std::endl;
      read_pdb (pb.pqrfilename, pb.atoms);
      load_radii (pb.radiusfilename, pb.atoms);
      load_charges (pb.chargefilename, pb.atoms);

      if (pb.write_pqr == 1) {
        write_pqr (pb.name_pqr, pb.atoms);
        std::cout << "Wrote PQR file: " << pb.name_pqr << std::endl;
      }
    } else
      pb.read_atoms_from_pqr (inputfile);

    inputfile.close ();
    pb.read_atoms_from_class ();
  }

  pb.create_mesh ();

  std::vector<double> ().swap (pb.r_atoms);

  TIC ();

  std::cout << "\n=== [ Building Surface with NanoShaper ] ===\n";
  // A mesh refined around the charges only crosses a few of the rays of the grid.
  ray_cache.init_analytical_surf_ns (pb.atoms, pb.surf_type, pb.surf_param, pb.stern_layer, pb.num_threads, pb.l_cr, pb.r_cr, pb.scale,
                                     pb.refine_radii.empty () || pb.loc_refinement == 1);
  std::cout << "\n============================================\n";

  TOC ("Building Surface with NanoShaper");

  TIC ();

  std::cout << "\n============ [ Building Grid ] =============\n";

  // Initialize the mesh depending on the settings
  if (pb.mesh_shape == 0 || pb.refine_box == 1 || pb.mesh_shape == 4) {
    pb.init_tmesh_with_refine_scale();
  } else if (pb.mesh_shape == 3) {
    pb.init_tmesh_with_refine_box_scale();
  } else {
    pb.init_tmesh();
  }

  std::cout << "  [Global] Total nodes     : " << pb.tmsh.num_global_nodes() << '\n';
  std::cout << "  [Global] Total quadrants : " << pb.tmsh.num_global_quadrants() << '\n';
  std::cout << "============================================\n";

  TOC ("Building Grid");

  if (pb.loc_refinement == 1 || pb.mesh_shape == 4) {
    TIC ();
    pb.refine_surface (ray_cache);
    TOC ("refine the box");
  }

  TIC ();

  std::cout << "\n========= [ Building Epsilon Map ] =========\n";

  pb.create_markers (ray_cache);

  std::cout << "============================================\n";

  TOC ("create element markers");

  if (!pb.serve)
    ray_cache.ns->clean();

  TIC ();

  const bool mixed = pb.linear_solver_name == "mixed";

  if (mixed || pb.linear_solver_name == "lis") {
    std::cout << "\n== [ Starting numerical solution using " << (mixed ? "the mixed solver" : "LIS") << " ] ==\n";
    std::cout << "Selected BCs          : ";

    if (pb.bc == 1)
      std::cout << "Null";
    else if (pb.bc == 2)
      std::cout << "Coulombic";
    else
      std::cout << "Neumann";

    pb.lis_assemble (ray_cache);
  } else {
    std::cerr << "Invalid linear solver selected: '" << pb.linear_solver_name
              << "'. NextGenPB Lite supports only 'lis' and 'mixed'." << std::endl;
    return 1;
  }

  TOC ("Assemble linear system");

  pb.charge_sets = {pb.charge_atoms};

  // With --serve, solve for each line read from the standard input, with one or more
  // sets of charges. The results of each set are followed by a ready message.
  // An empty line prepares the system again from the updated input files.
  if (pb.serve)
    std::cout << "[ngpb-lite ready]" << std::endl;

  while (!pb.serve || pb.read_charges (std::cin)) {
    std::vector<std::vector<double>> potentials;

    if (mixed) {
      TIC ();
      potentials = pb.mixed_solve_potentials ();
      std::cout << "============================================\n";
      TOC ("Compute numerical solution");
    }

    for (size_t i = 0; i < pb.charge_sets.size (); ++i) {
      pb.set_charges (pb.charge_sets[i]);

      if (mixed) {
        pb.phi = std::make_unique<distributed_vector> (potentials[i].size ());
        pb.phi->get_owned_data ().swap (potentials[i]);
      } else {
        TIC ();
        pb.lis_solve_potential ();
        std::cout << "============================================\n";
        TOC ("Compute numerical solution");
      }

      if (pb.atoms_write == 1) {
        TIC ();
        pb.write_potential_on_atoms_fast (i == 0 ? "phi_on_atoms.txt" : "phi_on_atoms_" + std::to_string (i) + ".txt");
        TOC ("Write potential on atoms")
      }

      if (pb.calc_energy > 0) {
        TIC ();

        if (pb.loc_refinement == 1 || pb.mesh_shape > 2 || (pb.mesh_shape==2 && pb.refine_box==1))
          pb.energy (ray_cache);
        else
          pb.energy_fast (ray_cache);

        TOC ("Compute energy")
      }

      if (pb.serve)
        std::cout << "[ngpb-lite ready]" << std::endl;
    }

    if (!pb.serve)
      break;
  }

  lis_matrix_unset (pb.A_lis);
  lis_matrix_destroy (pb.A_lis);

  if (pb.serve && std::cin)
    return -1;

  // The input ended before any charges.
  if (!pb.phi)
    return 0;

  if (pb.surf_write == 1) {
    TIC ();
    pb.write_potential_on_surface (ray_cache);
    TOC ("Write potential on the surface")
  }

  if (pb.map_type == "vtu") {
    std::vector<std::string> fieldNames;
    std::vector<std::string> baseNames;
    VTKWriter vtk ("");

    if (pb.potential_map == 1) {
      TIC ();
      std::string fieldname = "phi";
      std::string basename = "potential_map";
      fieldNames.push_back (fieldname);
      baseNames.push_back (basename);
      vtk.setBaseName (basename, 0);
      vtk.writeFieldVtuBinary (pb.tmsh, *pb.phi, fieldname);
      TOC ("export potential map new");
    }

    if (pb.eps_map == 1) {
      TIC ();
      std::string fieldname = "eps";
      std::string basename = "eps_map";
      fieldNames.push_back (fieldname);
      baseNames.push_back (basename);
      vtk.setBaseName (basename, 0);
      vtk.writeFieldVtuBinary (pb.tmsh, *pb.epsilon_nodes, fieldname);
      TOC ("export epsilon map new");
    }

    if (pb.potential_map == 1 || pb.eps_map == 1)
      vtk.createPvtuFile (fieldNames, baseNames, 1);
  } else if (pb.potential_map == 1 || pb.eps_map == 1) {
    std::cerr << "\nUnsupported map_type '" << pb.map_type
              << "'. NextGenPB Lite supports only 'vtu'." << std::endl;
  }

  std::cout << std::endl;
  print_timing_report ();

  return 0;
}


int
main (int argc, char **argv)
{
  lis_initialize (&argc, &argv);

  ray_cache_t ray_cache;
  int status;

  do
    status = solve_system (argc, argv, ray_cache);
  while (status < 0);

  lis_finalize ();
  return status;
}


void
print_point (const std::array<std::vector<std::array<double, 2>>,3>& r)
{
  std::ofstream ray_cached_file;

  // ray_cached_file.open ("ray_cache_ns.txt");
  for (int i = 0; i < 3; ++i) {
    std::string filename = "ray_point_ns_";
    std::string extension = ".txt";
    filename += std::to_string (i);
    filename += extension;
    ray_cached_file.open (filename.c_str ());

    if (ray_cached_file.is_open ()) {
      for (auto it = r[i].begin (); it !=r[i].end (); ++it) {
        ray_cached_file <<std::setprecision (9)<< "[[" << (*it)[0] << ", " << (*it)[1] << "]" << std::endl;
      }
    }

    ray_cached_file.close ();
  }

}


void
print_map (const std::array<std::map<std::array<double, 2>, crossings_t, map_compare>, 3>& r)
{
  std::ofstream ray_cached_file;

  // ray_cached_file.open ("ray_cache_ns.txt");
  for (int i = 0; i < 3; ++i) {
    std::string filename = "ray_cache_ns_";
    std::string extension = ".txt";
    filename += std::to_string (i);
    filename += extension;
    ray_cached_file.open (filename.c_str ());

    if (ray_cached_file.is_open ()) {
      ray_cached_file << "Count cached rays: " << ray_cache_t::count_cache << std::endl;
      ray_cached_file << "Count new rays: " << ray_cache_t::count_new << std::endl;
      int count = 0;

      for (auto it : r[i]) {
        ray_cached_file <<std::setprecision (9)<< "[[" << it.first.at (0) << ", " << it.first.at (1) << "]";

        if (it.second.inters.size ()>0) {
          count++;
        }

        for (int i = 0; i < it.second.inters.size (); i++)
          ray_cached_file << ", " << it.second.inters[i];

        ray_cached_file << "]" << std::endl;
      }

      ray_cached_file << std::endl;
      ray_cached_file << "num raggi inters: " << count << std::endl;
    }

    ray_cached_file.close ();
  }

}

/*
void
save_ray_cache (nlohmann::json& j, const std::map<std::array<double, 2>, crossings_t, map_compare>& r)
{
  std::vector<double> ints;

  for (auto it : r) {
    ints.clear();

    j += nlohmann::json{{"ray", it.first}, {"inters", (it.second.inters)}, {"normals", (it.second.normals)}};

    // if (it.second.inters.size()>0)
    // {
    // for (int i = 0; i < it.second.inters.size(); ++i)
    // {
    // std::cout<< std::hypot(it.first[0],it.first[1], it.second.inters[i]) << "  ";
    // }
    // std::cout<<std::endl;
    // }
  }
}

*/