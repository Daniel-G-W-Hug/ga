// Hand-written bindings for the files for ParaView (ga/ga_usr_grid_vtk.hpp).
//
// Python has no grid fields, so write_vti and write_tiles take NumPy arrays here: the
// values of a field at the nodes, the index along axis 0 first, with the spacing of the
// grid. A value with several components has one more axis, its components in the order of
// the library's type (the order in which NumPy reads them from an object of that type).
// Which type they are an array cannot say; where it matters, a field is the pair (array,
// type), e.g. (B, ega.bivec3d).
//
// The arrays are copied into grid fields and go through the library's own functions, so a
// file written from Python is the file C++ writes.

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <array>
#include <cstddef>
#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "ga/ga_ega.hpp"
#include "ga/ga_usr_grid_vtk.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace hd::ga;

namespace {

using numbers = nb::ndarray<double const, nb::c_contig, nb::device::cpu>;

// one value per axis, or the same for every axis
template <typename T> using per_axis = std::variant<T, std::vector<T>>;

// the grid the arrays of one call lie on
struct grid_t {
    std::vector<double> spacing; // its length is the number of axes
    std::vector<double> origin;
    std::vector<bool> periodic;
};

[[noreturn]] void refuse(std::string const& who, std::string const& what)
{
    throw std::invalid_argument(who + ": " + what);
}

template <typename T>
std::vector<T> for_axes(std::string const& who, char const* name,
                        per_axis<T> const& given, size_t axes)
{
    if (auto const* one = std::get_if<T>(&given)) return std::vector<T>(axes, *one);
    auto const& all = std::get<std::vector<T>>(given);
    if (all.size() != axes) {
        refuse(who, std::string(name) + " needs one value per axis, " +
                        std::to_string(axes) + " as the spacing has");
    }
    return all;
}

grid_t make_grid(std::string const& who, std::vector<double> spacing,
                 std::optional<std::vector<double>> origin,
                 per_axis<bool> const& periodic)
{
    size_t const axes = spacing.size();
    if (axes < 1 || axes > 3) refuse(who, "spacing needs one value per axis, 1 to 3");
    grid_t g;
    g.spacing = std::move(spacing);
    g.origin = for_axes<double>(
        who, "origin", origin ? per_axis<double>(*origin) : per_axis<double>(0.0), axes);
    g.periodic = for_axes<bool>(who, "periodic", periodic, axes);
    return g;
}

// the values as doubles in the order of C, whatever the array is or can be made from
numbers to_numbers(std::string const& who, nb::handle values)
{
    nb::module_ const np = nb::module_::import_("numpy");
    nb::object const given = np.attr("asarray")(values);
    auto const kind = nb::cast<std::string>(given.attr("dtype").attr("kind"));
    if (kind != "f" && kind != "i" && kind != "u" && kind != "b") {
        refuse(who, "a field is an array of real numbers");
    }
    return nb::cast<numbers>(
        np.attr("asarray")(given, "dtype"_a = np.attr("float64"), "order"_a = "C"));
}

// a value type of a field and how many numbers it has
template <typename T, size_t N> struct kind {};

template <typename T, size_t... I>
T value_from(double const* v, std::index_sequence<I...>)
{
    return T(v[I]...);
}

template <typename T, size_t N, size_t D>
std::shared_ptr<grid_field<T, D>> to_field(numbers const& values, grid_t const& g)
{
    std::array<size_t, D> n{};
    std::array<value_t, D> h{}, origin{};
    std::array<grid_boundary, D> ends{};
    for (size_t a = 0; a < D; ++a) {
        n[a] = values.shape(a);
        h[a] = g.spacing[a];
        origin[a] = g.origin[a];
        ends[a] = g.periodic[a] ? grid_boundary::periodic : grid_boundary::bounded;
    }
    auto field = std::make_shared<grid_field<T, D>>(n, h, origin, ends);
    for (size_t at = 0; at < field->size(); ++at) {
        auto const idx = field->index_of(at);
        size_t flat = 0; // in the array the last axis varies fastest
        for (size_t a = 0; a < D; ++a)
            flat = flat * n[a] + size_t(idx[a]);
        field->values()[at] =
            value_from<T>(values.data() + flat * N, std::make_index_sequence<N>{});
    }
    return field;
}

// Calls use(field) with the grid field of `given`, an array or a pair (array, type).
// Without a type it is `plain(components)`, 0 components for an array without an axis of
// its own for them.
template <typename Plain, typename Use>
void with_field(std::string const& who, std::string const& name, nb::handle given,
                grid_t const& g, Plain plain, Use use)
{
    nb::object type;
    nb::handle values = given;
    if (nb::isinstance<nb::tuple>(given)) {
        auto const pair = nb::borrow<nb::tuple>(given);
        if (nb::len(pair) != 2)
            refuse(who, name + " is an array or a pair (array, type)");
        values = pair[0];
        type = nb::borrow(pair[1]);
    }
    numbers const array = to_numbers(who, values);
    size_t const axes = g.spacing.size();
    if (array.ndim() != axes && array.ndim() != axes + 1) {
        refuse(who, name + " has " + std::to_string(array.ndim()) +
                        " axes; on a grid of " + std::to_string(axes) +
                        " it needs as many, and one more for the components of a value");
    }
    size_t const components = (array.ndim() == axes) ? 0 : array.shape(axes);
    if (!type.is_valid()) type = plain(components);

    bool known = false;
    auto const attempt = [&]<typename T, size_t N>(kind<T, N>, nb::handle python_type) {
        if (known || !type.is(python_type)) return;
        known = true;
        if (components != N && !(N == 1 && components == 0)) {
            refuse(who, name + ": a value of this type has " + std::to_string(N) +
                            " numbers, the array has " +
                            std::to_string(components == 0 ? 1 : components));
        }
        if (axes == 1) use(to_field<T, N, 1>(array, g));
        else if (axes == 2) use(to_field<T, N, 2>(array, g));
        else use(to_field<T, N, 3>(array, g));
    };
    attempt(kind<double, 1>{}, nb::handle(reinterpret_cast<PyObject*>(&PyFloat_Type)));
    attempt(kind<scalar2d, 1>{}, nb::type<scalar2d>());
    attempt(kind<vec2d, 2>{}, nb::type<vec2d>());
    attempt(kind<pscalar2d, 1>{}, nb::type<pscalar2d>());
    attempt(kind<mvec2d, 4>{}, nb::type<mvec2d>());
    attempt(kind<mvec2d_e, 2>{}, nb::type<mvec2d_e>());
    attempt(kind<scalar3d, 1>{}, nb::type<scalar3d>());
    attempt(kind<vec3d, 3>{}, nb::type<vec3d>());
    attempt(kind<bivec3d, 3>{}, nb::type<bivec3d>());
    attempt(kind<pscalar3d, 1>{}, nb::type<pscalar3d>());
    attempt(kind<mvec3d, 8>{}, nb::type<mvec3d>());
    attempt(kind<mvec3d_e, 4>{}, nb::type<mvec3d_e>());
    attempt(kind<mvec3d_u, 4>{}, nb::type<mvec3d_u>());
    if (!known) {
        refuse(who, name + ": the type of a value is float or a type of ga_py.ega: a "
                           "scalar, vector, bivector, pseudoscalar or multivector");
    }
}

using triples =
    nb::ndarray<double const, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>;

tile_options single_tiles(double largest_edge, double area)
{
    tile_options options;
    options.largest_edge = largest_edge;
    options.area = area;
    return options;
}

} // namespace

void bind_grid_vtk(nb::module_& top)
{
    top.def(
        "write_vti",
        [](std::filesystem::path const& file, nb::dict const& fields,
           std::vector<double> spacing, std::optional<std::vector<double>> origin,
           per_axis<bool> const& periodic) {
            grid_t const g =
                make_grid("write_vti", std::move(spacing), std::move(origin), periodic);
            if (nb::len(fields) == 0) refuse("write_vti", "no field given");

            std::vector<detail::vtk_array> arrays;
            detail::vtk_geometry geo;
            std::vector<std::shared_ptr<void>> alive; // the arrays point into the fields
            auto const plain = [](size_t components) -> nb::object {
                if (components == 0)
                    return nb::borrow(reinterpret_cast<PyObject*>(&PyFloat_Type));
                if (components == 2) return nb::borrow(nb::type<vec2d>());
                if (components == 3) return nb::borrow(nb::type<vec3d>());
                refuse("write_vti", "an array with " + std::to_string(components) +
                                        " components needs its type: (array, type)");
            };
            for (auto const& [key, value] : fields) {
                auto const name = nb::cast<std::string>(key);
                with_field("write_vti", "the field '" + name + "'", value, g, plain,
                           [&](auto field) {
                               detail::vtk_add(arrays, geo, name, *field);
                               alive.push_back(std::move(field));
                           });
            }
            detail::write_image_file(file, geo, arrays);
        },
        "file"_a, "fields"_a, "spacing"_a, "origin"_a = nb::none(), "periodic"_a = false,
        "Writes the fields of one grid to a file of VTK image data (.vti) for "
        "ParaView.\n\n"
        "fields: a dict from the name to the values at the nodes, an array of the shape "
        "of the grid for numbers, with one more axis for the components of a vector (2 "
        "or "
        "3). For another type a pair (array, type), e.g. (B, ga_py.ega.bivec3d); a "
        "multivector is written grade by grade. spacing and origin: one value per axis "
        "(1, 2 or 3 axes). periodic: for every axis or one value per axis; the node that "
        "closes a period is added. Raises ValueError for arrays that do not fit, "
        "RuntimeError when the file cannot be written.");

    char const* const tiles_doc =
        "Draws bivectors as tiles into a file of VTK polygons (.vtp) for ParaView: each "
        "in its plane, the area proportional to the magnitude, with an arrow in its "
        "sense of rotation. Returns the area drawn for the magnitude 1, to be given as "
        "`area` to the next file of a sequence; otherwise largest_edge is the edge of "
        "the largest tile.";
    top.def(
        "write_tiles",
        [](std::filesystem::path const& file, std::vector<vec3d> const& points,
           std::vector<bivec3d> const& bivectors, double largest_edge, double area) {
            return write_tiles(file, points, bivectors, single_tiles(largest_edge, area));
        },
        "file"_a, "points"_a, "bivectors"_a, "largest_edge"_a = 0.0, "area"_a = 0.0,
        tiles_doc);
    top.def(
        "write_tiles",
        [](std::filesystem::path const& file, triples const& points,
           triples const& bivectors, double largest_edge, double area) {
            std::vector<vec3d> P(points.shape(0));
            for (size_t i = 0; i < P.size(); ++i)
                P[i] = vec3d(points(i, 0), points(i, 1), points(i, 2));
            std::vector<bivec3d> B(bivectors.shape(0));
            for (size_t i = 0; i < B.size(); ++i)
                B[i] = bivec3d(bivectors(i, 0), bivectors(i, 1), bivectors(i, 2));
            return write_tiles(file, P, B, single_tiles(largest_edge, area));
        },
        "file"_a, "points"_a, "bivectors"_a, "largest_edge"_a = 0.0, "area"_a = 0.0,
        "The same, points and bivectors as arrays of the shape (n, 3).");
    top.def(
        "write_tiles",
        [](std::filesystem::path const& file, nb::object const& field,
           std::vector<double> spacing, std::optional<std::vector<double>> origin,
           per_axis<size_t> const& every, double largest_edge, double area) {
            grid_t const g =
                make_grid("write_tiles", std::move(spacing), std::move(origin), false);
            tile_options options = single_tiles(largest_edge, area);
            auto const steps =
                for_axes<size_t>("write_tiles", "every", every, g.spacing.size());
            for (size_t a = 0; a < steps.size(); ++a)
                options.every[a] = steps[a];
            auto const plain = [&g](size_t components) -> nb::object {
                if (components == 3) return nb::borrow(nb::type<bivec3d>());
                if (components == 0 && g.spacing.size() == 2)
                    return nb::borrow(nb::type<pscalar2d>());
                refuse("write_tiles",
                       "a field of bivectors has three numbers at every node, in the "
                       "plane one; for multivectors give (array, type)");
            };
            double drawn = 0.0;
            with_field("write_tiles", "the field", field, g, plain, [&](auto values) {
                using T = typename std::remove_cvref_t<decltype(*values)>::value_type;
                if constexpr (requires(T const& v) { detail::tile_bivector(v); }) {
                    drawn = write_tiles(file, *values, options);
                }
                else {
                    refuse(
                        "write_tiles",
                        "a field of this type has no bivectors; of a vector field b "
                        "draw the dual, whose components e23, e31, e12 are those of b");
                }
            });
            return drawn;
        },
        "file"_a, "field"_a, "spacing"_a, "origin"_a = nb::none(), "every"_a = 1,
        "largest_edge"_a = 0.0, "area"_a = 0.0,
        "The bivectors of a field at the nodes of a grid, as write_vti takes it: an "
        "array with the components e23, e31, e12, in the plane with the one of e12, or a "
        "pair (array, type) for multivectors. every: a tile at every n-th node, for all "
        "axes or one value per axis. Without a size the tiles do not overlap.");

    top.def(
        "write_pvd",
        [](std::filesystem::path const& file,
           std::vector<std::pair<double, std::filesystem::path>> const& steps) {
            write_pvd(file, steps);
        },
        "file"_a, "steps"_a,
        "Writes the list of a sequence (.pvd), the file to open in ParaView: pairs "
        "(time, file) in their order. The files are found relative to the list.");
}
