// Hand-written bindings for the linear maps of ga_usr_linear_maps.hpp:
//
// - linear_map3dp, linear_map2dp (ga_py.pga), linear_map3d (ga_py.ega) and camera3dp
//   (ga_py.pga). They are classes with std::array storage and member functions, so the
//   bindgen does not list them; ga_bindgen/src/emit_nanobind.py registers their names as
//   hand-bound, so the generated layer binds the free functions that take them (apply,
//   compose, transpose, adjugate, inverse, project, center, back_project). The classes
//   are registered BEFORE register_all (see module.cpp), so those functions' signatures
//   name the Python classes.
//
// - grade_matrix(f, k): the C++ grade_matrix<K>(f) takes the grade as a template argument
//   and returns `auto` (a matrix whose size depends on the grade), which the bindgen
//   cannot map; bound here with the grade as an argument, returning a list of rows.

#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

#include "ga/ga_pga.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace hd::ga;
using namespace hd::ga::pga;

namespace {

void check_index(size_t i, size_t n, char const* what)
{
    if (i >= n) {
        throw std::out_of_range(std::string(what) + " index out of range (0 .. " +
                                std::to_string(n - 1) + ")");
    }
}

// __repr__, __str__ and __format__ through the library's fmt formatters, as for every
// other bound class (the spec is forwarded to each matrix entry)
template <typename C> void add_format(nb::class_<C>& cls)
{
    cls.def("__repr__", [](C const& x) { return fmt::format("{}", x); })
        .def("__str__", [](C const& x) { return fmt::format("{}", x); })
        .def("__format__", [](C const& x, std::string_view spec) {
            try {
                if (spec.empty()) return fmt::format("{}", x);
                return fmt::format(fmt::runtime("{:" + std::string(spec) + "}"), x);
            }
            catch (fmt::format_error const& err) {
                throw std::invalid_argument(err.what());
            }
        });
}

} // namespace

void bind_linear_maps_types(nb::module_& ega, nb::module_& pga)
{
    auto lm3dp =
        nb::class_<linear_map3dp>(pga, "linear_map3dp",
                                  "A linear (affine, projective) map of pga3dp, 4 x 4, "
                                  "carried to every grade by "
                                  "its exomorphism f(a ^ b) = f(a) ^ f(b).")
            .def(nb::init<>(), "the identity")
            .def(nb::init<std::array<std::array<double, 4>, 4> const&>(), "matrix"_a,
                 "from a 4 x 4 matrix, a list of rows: column j is the image of e_j")
            .def(nb::init<std::array<vec3dp, 4> const&>(), "images"_a,
                 "from the images of e1 .. e4")
            .def(nb::init<mvec3dp_e const&>(), "motor"_a,
                 "a motor's point map, motion_matrix(M): it moves every grade as move3dp "
                 "does")
            .def(
                "vec_image",
                [](linear_map3dp const& f, size_t j) {
                    check_index(j, 4, "vec_image");
                    return f.vec_image(j);
                },
                "j"_a, "f(e_j), j = 0 .. 3")
            .def(
                "bivec_image",
                [](linear_map3dp const& f, size_t k) {
                    check_index(k, 6, "bivec_image");
                    return f.bivec_image(k);
                },
                "k"_a, "the image of the basis bivector k (e41, e42, e43, e23, e31, e12)")
            .def(
                "trivec_image",
                [](linear_map3dp const& f, size_t k) {
                    check_index(k, 4, "trivec_image");
                    return f.trivec_image(k);
                },
                "k"_a, "the image of the basis trivector k (e423, e431, e412, e321)")
            .def("det", &linear_map3dp::det, "the determinant: f(I) = det(f) I");

    auto lm2dp =
        nb::class_<linear_map2dp>(
            pga, "linear_map2dp",
            "A linear map of pga2dp, 3 x 3 (a homography of the plane), carried to every "
            "grade by its exomorphism.")
            .def(nb::init<>(), "the identity")
            .def(nb::init<std::array<std::array<double, 3>, 3> const&>(), "matrix"_a,
                 "from a 3 x 3 matrix, a list of rows: column j is the image of e_j")
            .def(nb::init<std::array<vec2dp, 3> const&>(), "images"_a,
                 "from the images of e1 .. e3")
            .def(nb::init<mvec2dp_u const&>(), "motor"_a,
                 "a motor's point map, motion_matrix(M): it moves lines as move2dp does")
            .def(
                "vec_image",
                [](linear_map2dp const& f, size_t j) {
                    check_index(j, 3, "vec_image");
                    return f.vec_image(j);
                },
                "j"_a, "f(e_j), j = 0 .. 2")
            .def(
                "bivec_image",
                [](linear_map2dp const& f, size_t k) {
                    check_index(k, 3, "bivec_image");
                    return f.bivec_image(k);
                },
                "k"_a, "the image of the basis bivector k (e31, e32, e12)")
            .def("det", &linear_map2dp::det, "the determinant: f(I) = det(f) I");

    auto lm3d =
        nb::class_<linear_map3d>(
            ega, "linear_map3d",
            "A linear map of ega3d, 3 x 3, carried to every grade by its exomorphism.")
            .def(nb::init<>(), "the identity")
            .def(nb::init<std::array<std::array<double, 3>, 3> const&>(), "matrix"_a,
                 "from a 3 x 3 matrix, a list of rows: column j is the image of e_j")
            .def(nb::init<std::array<vec3d, 3> const&>(), "images"_a,
                 "from the images of e1 .. e3")
            .def(nb::init<mvec3d_e const&>(), "rotor"_a,
                 "a rotor's map, rotation_matrix(R): it moves every grade as rotate does")
            .def(
                "vec_image",
                [](linear_map3d const& f, size_t j) {
                    check_index(j, 3, "vec_image");
                    return f.vec_image(j);
                },
                "j"_a, "f(e_j), j = 0 .. 2")
            .def(
                "bivec_image",
                [](linear_map3d const& f, size_t k) {
                    check_index(k, 3, "bivec_image");
                    return f.bivec_image(k);
                },
                "k"_a, "the image of the basis bivector k (e23, e31, e12)")
            .def("det", &linear_map3d::det, "the determinant: f(I) = det(f) I");

    auto cam =
        nb::class_<camera3dp>(pga, "camera3dp",
                              "A pinhole camera, the 3 x 4 map from pga3dp onto the "
                              "image's pga2dp: an image "
                              "point (x, y, w) is the pixel (x / w, y / w), w the depth.")
            .def(nb::init<std::array<std::array<double, 4>, 3> const&>(), "matrix"_a,
                 "from a 3 x 4 camera matrix, a list of rows; its sign is chosen so that "
                 "the left 3 x 3 block has a positive determinant")
            .def(
                nb::init<mvec3dp_e const&, double, double, double, double, double>(),
                "pose"_a, "fx"_a, "fy"_a, "cx"_a, "cy"_a, "skew"_a = 0.0,
                "a pinhole camera at the pose (camera frame -> world), looking along its "
                "frame's +z axis; focal lengths fx, fy > 0 and the principal point (cx, "
                "cy) "
                "in pixels")
            .def(
                "vec_image",
                [](camera3dp const& c, size_t j) {
                    check_index(j, 4, "vec_image");
                    return c.vec_image(j);
                },
                "j"_a, "the image of e_j, j = 0 .. 3")
            .def(
                "bivec_image",
                [](camera3dp const& c, size_t k) {
                    check_index(k, 6, "bivec_image");
                    return c.bivec_image(k);
                },
                "k"_a, "the image of the basis line k (e41 .. e12)")
            .def(
                "trivec_image",
                [](camera3dp const& c, size_t k) {
                    check_index(k, 4, "trivec_image");
                    return c.trivec_image(k);
                },
                "k"_a,
                "the image of the basis plane k (e423 .. e321), an e321 coefficient")
            .def(
                "ray_image",
                [](camera3dp const& c, size_t i) {
                    check_index(i, 3, "ray_image");
                    return c.ray_image(i);
                },
                "i"_a, "the ray of the image's basis vector i")
            .def(
                "plane_image",
                [](camera3dp const& c, size_t k) {
                    check_index(k, 3, "plane_image");
                    return c.plane_image(k);
                },
                "k"_a, "the plane of the image's basis line k (e31, e32, e12)")
            .def("center", &camera3dp::center, "the camera's center")
            .def("matrix", &camera3dp::matrix, "the camera matrix, its sign as chosen");
    add_format(lm3dp);
    add_format(lm2dp);
    add_format(lm3d);
    add_format(cam);
}

void bind_linear_maps(nb::module_& ega, nb::module_& pga)
{
    pga.def(
        "grade_matrix",
        [](linear_map3dp const& f, int k) -> nb::object {
            switch (k) {
                case 1:
                    return nb::cast(grade_matrix<1>(f));
                case 2:
                    return nb::cast(grade_matrix<2>(f));
                case 3:
                    return nb::cast(grade_matrix<3>(f));
                default:
                    throw std::out_of_range("grade_matrix: grade 1 .. 3");
            }
        },
        "f"_a, "k"_a,
        "the matrix of f on grade k: 4 x 4 (points), 6 x 6 (lines), 4 x 4 (planes)");
    pga.def(
        "grade_matrix",
        [](linear_map2dp const& f, int k) -> nb::object {
            switch (k) {
                case 1:
                    return nb::cast(grade_matrix<1>(f));
                case 2:
                    return nb::cast(grade_matrix<2>(f));
                default:
                    throw std::out_of_range("grade_matrix: grade 1 .. 2");
            }
        },
        "f"_a, "k"_a, "the matrix of f on grade k: 3 x 3 (points), 3 x 3 (lines)");
    ega.def(
        "grade_matrix",
        [](linear_map3d const& f, int k) -> nb::object {
            switch (k) {
                case 1:
                    return nb::cast(grade_matrix<1>(f));
                case 2:
                    return nb::cast(grade_matrix<2>(f));
                default:
                    throw std::out_of_range("grade_matrix: grade 1 .. 2");
            }
        },
        "f"_a, "k"_a, "the matrix of f on grade k: 3 x 3 (vectors), 3 x 3 (bivectors)");
}
