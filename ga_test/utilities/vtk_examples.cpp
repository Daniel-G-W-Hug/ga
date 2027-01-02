// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// Example files for ParaView, written with ga/ga_usr_grid_vtk.hpp: one field, seen as a
// vector field and as a bivector field.
//
//     ga_vtk_examples <folder>
//
// Two bar magnets lie side by side, magnetized along their length in opposite directions
// (the arrangement of fig. 1 of S. Jensen, "Teaching magnetism with bivectors",
// arXiv:2309.02548). The field is the closed form of a magnetized box, b_box. Written to
// the folder:
//
//     magnets.vti          the flux density, the vector b, on a fine grid around the
//                          magnets: for field lines
//     magnets_arrows.vti   the same vector at the nodes of a coarse grid in the plane of
//                          the magnets, for arrows, and a second field: 1 at a node
//                          outside the magnets, 0 inside
//     magnets_tiles.vtp    the bivector B = dual(b) at the same nodes: a tile for each
//
// vtk_examples.py draws them, for which it needs ParaView. The files can be opened in
// ParaView by hand just as well.
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"
#include "ga/ga_usr_grid_vtk.hpp"
#include "ga/ga_usr_magnetostatics.hpp"

int main(int argc, char** argv)
{
    using namespace hd::ga;
    using namespace hd::ga::ega;

    if (argc != 2) {
        std::fputs("usage: ga_vtk_examples <folder>\n", stderr);
        return 2;
    }
    try {
        std::filesystem::path const folder(argv[1]);
        std::filesystem::create_directories(folder);

        // the magnets, 3.2 x 0.56 x 0.56, 1.8 apart (vtk_examples.py draws the same)
        vec3d const half(1.6, 0.28, 0.28);
        vec3d const m(1.0e6, 0.0, 0.0); // A/m
        mvec3d_e const upright(scalar3d(1.0));
        std::array<magnetised_box, 2> const magnets{
            magnetised_box{vec3d(0.0, 0.9, 0.0), half, upright, -m},
            magnetised_box{vec3d(0.0, -0.9, 0.0), half, upright, m}};

        auto const b = [&](vec3d const& r) {
            return vec3d(b_box(r, magnets[0]) + b_box(r, magnets[1]));
        };
        // in the magnets and at their faces nothing is drawn
        auto const outside = [&](vec3d const& r) {
            for (auto const& magnet : magnets) {
                vec3d const d = r - magnet.c;
                if (std::abs(d.x) < half.x + 0.03 && std::abs(d.y) < half.y + 0.03 &&
                    std::abs(d.z) < half.z + 0.03) {
                    return false;
                }
            }
            return true;
        };

        std::array<axis_boundary, 3> const open{
            grid_boundary::bounded, grid_boundary::bounded, grid_boundary::bounded};

        // the nodes lie beside the faces of the magnets, where the field jumps
        grid_field<vec3d, 3> fine({71, 57, 15}, {0.101, 0.101, 0.101},
                                  {-3.535, -2.828, -0.707}, open);
        fine.sample(b);
        write_vti(folder / "magnets.vti", "b", fine);

        grid_field<vec3d, 3> plane({17, 13, 1}, {0.42, 0.42, 1.0}, {-3.36, -2.52, 0.0},
                                   open);
        plane.sample([&](vec3d const& r) { return outside(r) ? b(r) : vec3d{}; });
        auto const shown = grid_map(
            plane, [](vec3d const& v) { return value_t(nrm_sq(v)) > 0.0 ? 1.0 : 0.0; });
        write_vti(folder / "magnets_arrows.vti", "b", plane, "shown", shown);

        auto const B = grid_map(plane, [](vec3d const& v) { return bivec3d(dual(v)); });
        value_t const area = write_tiles(folder / "magnets_tiles.vtp", B);

        std::printf("magnets.vti, magnets_arrows.vti and magnets_tiles.vtp written; a "
                    "field of 1 T is a tile of area %.3f\n",
                    double(area));
        return 0;
    }
    catch (std::exception const& e) {
        std::fprintf(stderr, "ga_vtk_examples: %s\n", e.what());
        return 1;
    }
}
