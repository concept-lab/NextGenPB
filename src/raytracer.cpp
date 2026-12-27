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

#include "raytracer.h"

crossings_t &
ray_cache_t::operator () (double x0, double x1, unsigned direct)
{
  auto [it, is_new] = rays[direct].try_emplace ({x0, x1});
  crossings_t & ct = it->second;

  if (is_new) {
    ct.point[0] = x0;
    ct.point[1] = x1;
    ct.dir = direct;
  }

  if (is_new || ct.init == 0) {
    count_new++;
    count_new_dir[direct]++;
    compute_ns_inters (ct);
  }

  return ct;
}

void
ray_cache_t::fill_cache ()
{
  // z goes first as it is the direction used to test the nodes
  for (unsigned idir : {2u, 0u, 1u}) {
    num_req_rays[idir] = static_cast<int> (rays_list[idir].size ());
    for (const auto& ray : rays_list[idir]) {
      (*this) (ray[0], ray[1], idir);
    }
  }
}

/*
void
ray_cache_t::init_analytical_surf (const std::vector<NS::Atom> & atoms, const NS::surface_type & surf_type,
                                   const double & surf_param, const double & stern_layer, const unsigned & num_threads,
                                   const std::string* configFile)
{
  // NS::NanoShaper ns0 (atoms, surf_type, surf_param, stern_layer, num_threads);
  // ns = ns0;
  ns.initConstructor (atoms, surf_type, surf_param, stern_layer, num_threads,configFile);

  ns.setConfig<double> ("Grid_scale", 2.0);
  ns.setConfig<double> ("Self_Intersections_Grid_Coefficient", 1.5);
  ns.buildAnalyticalSurface();
  std::cout << "\n" << std::endl;

  std::vector<unsigned> idx;
  std::vector<double> coords;

  // right-upper corner
  ns.getGridSize (idx);
  ns.getGridPointCoordinates (idx[0]-1, idx[1]-1, idx[2]-1, coords);
  std::copy (coords.cbegin(), coords.cend(), crossings_t::end);

  // left-bottom corner
  ns.getGridPointCoordinates (0, 0, 0, coords);
  std::copy (coords.cbegin(), coords.cend(), crossings_t::start);
}


void
ray_cache_t::init_analytical_surf_ns (const std::vector<NS::Atom> & atoms, const NS::surface_type & surf_type,
                                      const double & surf_param, const double & stern_layer, const unsigned & num_threads,
                                      double* l_cr, double* r_cr, double scale, const std::string* configFile)
{

  ns.initConstructor (atoms, surf_type, surf_param, stern_layer, num_threads,configFile);
  // set here a consistent grid scale
  ns.setConfig<double> ("Grid_scale", scale );
  ns.setConfig<bool> ("Accurate_Triangulation",true);
  ns.setConfig<double> ("Self_Intersections_Grid_Coefficient", 1.5);

  ns.setConfig<bool> ("Build_epsilon_maps",true);

  // build the grid in the new mode
  ns.setConfig<bool> ("PB_grid_mode",true);

  // impose here the min and max of the cube
  ns.setConfig<double> ("xmin",l_cr[0]);
  ns.setConfig<double> ("ymin",l_cr[1]);
  ns.setConfig<double> ("zmin",l_cr[2]);

  ns.setConfig<double> ("xmax",r_cr[0]);
  ns.setConfig<double> ("ymax",r_cr[1]);
  ns.setConfig<double> ("zmax",r_cr[2]);
  ns.buildAnalyticalSurface();

  // remember to set this to true in order to collect rays intersections data
  ns.setCollectGridRays (true);
  ns.colourGrid();
  // retrieve intersections data from the map
  rays = ns.getRaysMap();

  // crossings_t::start[0] = l_cr[0];
  // crossings_t::start[1] = l_cr[1];
  // crossings_t::start[2] = l_cr[2];
  // crossings_t::end[0] = r_cr[0];
  // crossings_t::end[1] = r_cr[1];
  // crossings_t::end[2] = r_cr[2];

  l_c[0] = l_cr[0];
  l_c[1] = l_cr[1];
  l_c[2] = l_cr[2];
  r_c[0] = r_cr[0];
  r_c[1] = r_cr[1];
  r_c[2] = r_cr[2];
}


void
ray_cache_t::compute_ns_inters (crossings_t & ct)
{

  if (ct.dir == 0) {
    double start_ray[3] = {l_c[ct.dir], ct.point[0], ct.point[1]};
    bool compute_normals = true;


    if (ct.point[0] < l_c[1] || ct.point[1] < l_c[2] || ct.point[0] > r_c[1] || ct.point[1] > r_c[2]) { //out of the molecule
      ct.init = 1;
      return;
    }

    std::cout << "Sending new ray in x direction for NS!" << std::endl;
    ns.setDirection (ct.dir);
    std::vector<std::pair<double,double*>> ints_norms; //intersections and normals
    ns.castAxisOrientedRay (start_ray, r_c[ct.dir], ints_norms, ct.dir, compute_normals);

    if (ints_norms.size() != 0) {
      for (unsigned i = 0; i < ints_norms.size(); i++) {
        ct.inters.push_back (ints_norms[i].first);

        ct.normals.push_back (* (ints_norms[i].second));
        ct.normals.push_back (* (ints_norms[i].second+1));
        ct.normals.push_back (* (ints_norms[i].second+2));
      }
    }

    ct.init = 1; //ray is now initialized
  }

  if (ct.dir == 1) {
    double start_ray[3] = {ct.point[0], l_c[ct.dir], ct.point[1]};
    bool compute_normals = true;


    if (ct.point[0] < l_c[0] || ct.point[1] < l_c[2] || ct.point[0] > r_c[0] || ct.point[1] > r_c[2]) { //out of the molecule
      ct.init = 1;
      return;
    }
    std::cout << "Sending new ray in y direction for NS!" << std::endl;
    ns.setDirection (ct.dir);
    std::vector<std::pair<double,double*>> ints_norms; //intersections and normals
    ns.castAxisOrientedRay (start_ray, r_c[ct.dir], ints_norms, ct.dir, compute_normals);

    if (ints_norms.size() != 0) {
      for (unsigned i = 0; i < ints_norms.size(); i++) {
        ct.inters.push_back (ints_norms[i].first);

        ct.normals.push_back (* (ints_norms[i].second));
        ct.normals.push_back (* (ints_norms[i].second+1));
        ct.normals.push_back (* (ints_norms[i].second+2));
      }
    }

    ct.init = 1; //ray is now initialized
  }

  if (ct.dir == 2) {
    double start_ray[3] = {ct.point[0], ct.point[1], l_c[ct.dir]};
    bool compute_normals = true;


    if (ct.point[0] < l_c[0] || ct.point[1] < l_c[1] || ct.point[0] > r_c[0] || ct.point[1] > r_c[1]) { //out of the molecule
      ct.init = 1;
      return;
    }
    std::cout << "Sending new ray in z direction for NS!" << std::endl;
    ns.setDirection (ct.dir);
    std::vector<std::pair<double,double*>> ints_norms; //intersections and normals
    ns.castAxisOrientedRay (start_ray, r_c[ct.dir], ints_norms, ct.dir, compute_normals);

    if (ints_norms.size() != 0) {
      for (unsigned i = 0; i < ints_norms.size(); i++) {
        ct.inters.push_back (ints_norms[i].first);

        ct.normals.push_back (* (ints_norms[i].second));
        ct.normals.push_back (* (ints_norms[i].second+1));
        ct.normals.push_back (* (ints_norms[i].second+2));
      }
    }

    ct.init = 1; //ray is now initialized
  }

}
*/


void
ray_cache_t::init_analytical_surf_ns (const std::vector<NS::Atom> & atoms, const NS::surface_type & surf_type,
                                      const double & surf_param, const double & stern_layer, const unsigned & num_threads,
                                      double* l_cr, double* r_cr, double scale, bool trace_grid, const std::string* configFile)
{
  std::vector<double> key {(double) surf_type, surf_param, stern_layer, scale, (double) trace_grid};
  key.insert (key.end (), l_cr, l_cr + 3);
  key.insert (key.end (), r_cr, r_cr + 3);

  for (const NS::Atom & a : atoms)
    key.insert (key.end (), {a.pos[0], a.pos[1], a.pos[2], a.radius});

  // Keep the surface and the rays of the previous system if they are the same.
  if (key == surface_key)
    return;

  surface_key = std::move (key);
  rays = {};

  if (ns)
    ns->clean ();

  ns = std::make_unique<NS::NanoShaper> (atoms, surf_type, surf_param, stern_layer, num_threads,configFile);
  // set here a consistent grid scale
  ns->setConfig<double> ("Grid_scale", scale);
  ns->setConfig<bool> ("Accurate_Triangulation",true);
  ns->setConfig<double> ("Self_Intersections_Grid_Coefficient", 1.5);

  // The maps are only filled along with the rays of the whole grid.
  ns->setConfig<bool> ("Build_epsilon_maps",trace_grid);

  // build the grid in the new mode
  ns->setConfig<bool> ("PB_grid_mode",true);

  // impose here the min and max of the cube
  ns->setConfig<double> ("xmin",l_cr[0]);
  ns->setConfig<double> ("ymin",l_cr[1]);
  ns->setConfig<double> ("zmin",l_cr[2]);

  ns->setConfig<double> ("xmax",r_cr[0]);
  ns->setConfig<double> ("ymax",r_cr[1]);
  ns->setConfig<double> ("zmax",r_cr[2]);
  ns->buildAnalyticalSurface ();

  ns_dir = -1;

  // Without the rays of the whole grid, each one is traced when it is first needed.
  if (trace_grid) {
    // remember to set this to true in order to collect rays intersections data
    ns->setCollectGridRays (true);
    ns->colourGrid ();
    // retrieve intersections data from the map
    rays = ns->getRaysMap ();
  }

  l_c[0] = l_cr[0];
  l_c[1] = l_cr[1];
  l_c[2] = l_cr[2];
  r_c[0] = r_cr[0];
  r_c[1] = r_cr[1];
  r_c[2] = r_cr[2];
}


void
ray_cache_t::set_direction (unsigned dir)
{
  // NanoShaper prepares its data again at each call, even if the direction is the same.
  if (ns_dir != static_cast<int> (dir)) {
    ns->setDirection (dir);
    ns_dir = dir;
  }
}


void
ray_cache_t::compute_ns_inters (crossings_t & ct)
{

  if (ct.dir == 0) {
    double start_ray[3] = {l_c[ct.dir], ct.point[0], ct.point[1]};
    bool compute_normals = true;


    if (ct.point[0] < l_c[1] || ct.point[1] < l_c[2] || ct.point[0] > r_c[1] || ct.point[1] > r_c[2]) { //out of the molecule
      ct.init = 1;
      return;
    }

    set_direction (ct.dir);
    std::vector<std::pair<double,double*>> ints_norms; //intersections and normals
    ns->castAxisOrientedRay (start_ray, r_c[ct.dir], ints_norms, ct.dir, compute_normals);

    if (ints_norms.size () != 0) {
      for (unsigned i = 0; i < ints_norms.size (); i++) {
        ct.inters.push_back (ints_norms[i].first);

        ct.normals.push_back (* (ints_norms[i].second));
        ct.normals.push_back (* (ints_norms[i].second+1));
        ct.normals.push_back (* (ints_norms[i].second+2));
      }
    }

    ct.init = 1; //ray is now initialized
  }

  if (ct.dir == 1) {
    double start_ray[3] = {ct.point[0], l_c[ct.dir], ct.point[1]};
    bool compute_normals = true;


    if (ct.point[0] < l_c[0] || ct.point[1] < l_c[2] || ct.point[0] > r_c[0] || ct.point[1] > r_c[2]) { //out of the molecule
      ct.init = 1;
      return;
    }

    set_direction (ct.dir);
    std::vector<std::pair<double,double*>> ints_norms; //intersections and normals
    ns->castAxisOrientedRay (start_ray, r_c[ct.dir], ints_norms, ct.dir, compute_normals);

    if (ints_norms.size () != 0) {
      for (unsigned i = 0; i < ints_norms.size (); i++) {
        ct.inters.push_back (ints_norms[i].first);

        ct.normals.push_back (* (ints_norms[i].second));
        ct.normals.push_back (* (ints_norms[i].second+1));
        ct.normals.push_back (* (ints_norms[i].second+2));
      }
    }

    ct.init = 1; //ray is now initialized
  }

  if (ct.dir == 2) {
    double start_ray[3] = {ct.point[0], ct.point[1], l_c[ct.dir]};
    bool compute_normals = true;


    if (ct.point[0] < l_c[0] || ct.point[1] < l_c[1] || ct.point[0] > r_c[0] || ct.point[1] > r_c[1]) { //out of the molecule
      ct.init = 1;
      return;
    }

    set_direction (ct.dir);
    std::vector<std::pair<double,double*>> ints_norms; //intersections and normals
    ns->castAxisOrientedRay (start_ray, r_c[ct.dir], ints_norms, ct.dir, compute_normals);

    if (ints_norms.size () != 0) {
      for (unsigned i = 0; i < ints_norms.size (); i++) {
        ct.inters.push_back (ints_norms[i].first);

        ct.normals.push_back (* (ints_norms[i].second));
        ct.normals.push_back (* (ints_norms[i].second+1));
        ct.normals.push_back (* (ints_norms[i].second+2));
      }
    }

    ct.init = 1; //ray is now initialized
  }

}


//! Convert an crossings_t object
//!  to a vector of bytes that can
//!  be saved to a binary file or transmitted through
//!  a channel such as a socket or sent as an MPI message.
std::vector<unsigned char>
ray_cache_t::write_ct (const crossings_t& ct)
{

  size_t N = sizeof (unsigned) + sizeof (bool) + sizeof (double)*2;
  std::vector<unsigned char> res (N, 0);

  std::copy (&ct.dir, &ct.dir+1, reinterpret_cast<unsigned*> (& (res[0])));
  std::copy (&ct.init, &ct.init+1, reinterpret_cast<bool*> (& (res[sizeof (unsigned)])));
  std::copy (ct.point, ct.point+2, reinterpret_cast<double*> (& (res[sizeof (bool)+sizeof (unsigned)])));

  std::vector<unsigned char> tmp = serialize::write (ct.inters);
  res.insert (res.end (), tmp.begin (), tmp.end ());
  tmp = serialize::write (ct.normals);
  res.insert (res.end (), tmp.begin (), tmp.end ());
  return res;
}

void
ray_cache_t::read_ct (const std::vector<unsigned char>& data, crossings_t& ct)
{

  size_t size_fixed = sizeof (unsigned) + sizeof (bool) + sizeof (double)*2;
  size_t size_non_fixed = 4*sizeof (double); // + sizeof(bool);
  size_t numel_flags = ( (data.size () * sizeof (unsigned char)) - size_fixed) / size_non_fixed;

  std::copy (data.begin (), data.begin () + sizeof (unsigned),
             reinterpret_cast<unsigned char*> (& (ct.dir)));

  auto init = data.begin () + sizeof (unsigned);
  std::copy (init, init + sizeof (bool),
             reinterpret_cast<unsigned char*> (& (ct.init)));

  init = init + sizeof (bool);
  std::copy (init, init + sizeof (double)*2,
             reinterpret_cast<unsigned char*> (& (ct.point)));

  if (numel_flags != 0) {
    init = init + sizeof (double)*2;
    //ct.flags.resize (numel_flags);
    //std::copy (init, init + sizeof(bool)*numel_flags,
    //reinterpret_cast<unsigned char*> (&(ct.flags[0])));

    //init = init + sizeof(bool)*numel_flags;
    ct.inters.resize (numel_flags);
    std::copy (init, init + sizeof (double)*numel_flags,
               reinterpret_cast<unsigned char*> (& (ct.inters[0])));

    init = init + sizeof (double)*numel_flags;
    ct.normals.resize (3*numel_flags);
    std::copy (init, data.end (),
               reinterpret_cast<unsigned char*> (& (ct.normals[0])));
  }
}

std::vector<unsigned char>
ray_cache_t::write_map (const std::map<std::array<double, 2>, crossings_t, map_compare>& container)
{
  size_t numel = container.size (); //number of elements inside the container
  size_t size = numel * (sizeof (double)*2); //array of double

  std::vector<unsigned char> res (size, 0);

  auto destf = reinterpret_cast<std::array<double, 2>*> (& (res[0]));

  for (auto ii = container.begin (); ii != container.end (); ++ii, ++destf)
    *destf = ii->first;

  for (auto ii = container.begin (); ii != container.end (); ++ii) {
    std::vector<unsigned char> tmp = write_ct (ii->second);
    res.insert (res.end (), tmp.begin (), tmp.end ());
  }

  std::vector<size_t> num_flags (numel + 1);
  int pos = 1;
  num_flags[0] = numel;

  for (auto it = container.cbegin (); it != container.cend (); it++) {
    num_flags[pos] = it->second.inters.size ();
    pos++;
  }

  std::vector<unsigned char> tmp2 = serialize::write (num_flags);
  res.insert (res.begin (), tmp2.begin (), tmp2.end ()); //at the begin the info about map size

  return res;
}

void
ray_cache_t::read_map (const std::vector<unsigned char>& data,
                       std::map<std::array<double, 2>, crossings_t, map_compare>& container)
{
  const size_t *psize = (reinterpret_cast<const size_t*> (& (data[0])));
  size_t num_maps = *psize;

  std::vector<size_t> num_flags (num_maps);
  size_t size_num_flags = sizeof (size_t) * num_maps + sizeof (size_t); //da dove iniziano i dati

  psize++;

  for (size_t jj = 0; jj < num_maps; jj++, psize++)
    num_flags[jj] = (*psize);

  auto destf = reinterpret_cast<const std::array<double, 2>*> (psize);

  for (size_t ii = 0; ii < num_maps; ++ii, ++destf)
    container[*destf];

  size_t jj = 0;
  auto destdir = reinterpret_cast<const unsigned*> (destf);

  for (auto ii = container.begin (); ii != container.end (); ++ii) {
    ii->second.dir = *destdir;
    destdir++;
    auto destinit = reinterpret_cast<const bool*> (destdir);
    ii->second.init = *destinit;
    destinit++;
    auto destpoint = reinterpret_cast<const double*> (destinit);
    ii->second.point[0] = *destpoint;
    destpoint++;
    ii->second.point[1] = *destpoint;
    destpoint++;

    if (num_flags[jj] != 0) {
      auto end = destpoint + num_flags[jj];
      ii->second.inters.resize (num_flags[jj]);
      std::copy (destpoint, end, ii->second.inters.begin ());
      destpoint = end;
      end = destpoint + 3*num_flags[jj];
      ii->second.normals.resize (3*num_flags[jj]);
      std::copy (destpoint, end, ii->second.normals.begin ());
      destpoint = end;
    }

    destdir = reinterpret_cast<const unsigned*> (destpoint);
    jj++;
  }
}
