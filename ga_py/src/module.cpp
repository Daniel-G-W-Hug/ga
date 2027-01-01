// Module entrypoint for ga_py — hand-written, small, stable.
// Everything else under src/generated/ is produced by ga_bindgen.

#include <nanobind/nanobind.h>

namespace nb = nanobind;

// Implemented in src/generated/register_all.cpp (generated).
// `top` receives free functions from `hd::ga`; `ega` / `pga` / `cga` / `sta` receive
// types and free functions from their respective sub-namespaces.
void register_all(nb::module_& top, nb::module_& ega, nb::module_& pga, nb::module_& cga,
                  nb::module_& sta);

// Hand-written bindings — see the corresponding bindings_*.cpp for rationale.
void bind_rk4_step(nb::module_& m);
void bind_solver(nb::module_& m);
void bind_mechanics(nb::module_& pga);
void bind_projections(nb::module_& ega, nb::module_& pga, nb::module_& sta);
void bind_geodesics_types(nb::module_& ega);
void bind_geodesics(nb::module_& pga);
void bind_linear_maps_types(nb::module_& ega, nb::module_& pga);
void bind_linear_maps(nb::module_& ega, nb::module_& pga);
void bind_motion_curves(nb::module_& top, nb::module_& pga);
void bind_grid_vtk(nb::module_& top);

NB_MODULE(_ga_py, m)
{
    m.doc() = "Python bindings for the hd::ga geometric algebra library.\n"
              "Generated from C++ headers by ga_bindgen.";

    auto ega = m.def_submodule("ega", "Euclidean geometric algebra (2D, 3D)");
    auto pga = m.def_submodule("pga", "Projective geometric algebra (2dp, 3dp)");
    auto cga = m.def_submodule(
        "cga", "Conformal geometric algebra (2dc, 3dc; rounds, flats, conformal maps)");
    auto sta = m.def_submodule("sta", "Space-time algebra (G(1,3,0), types *_4ds)");

    // before register_all: the generated constants wgs84 / grs80 are converted at
    // import and need the ellipsoid class registered (bindings_geodesics.cpp)
    bind_geodesics_types(ega);
    // the linear maps and the camera before register_all too: the generated functions
    // that take them (apply, inverse, project, ...) then name the Python classes
    bind_linear_maps_types(ega, pga);
    register_all(m, ega, pga, cga, sta);
    bind_rk4_step(m);
    bind_solver(m);
    bind_mechanics(pga);
    bind_projections(ega, pga, sta);
    bind_geodesics(pga);
    bind_linear_maps(ega, pga);
    bind_motion_curves(m, pga);
    bind_grid_vtk(m);
}
