#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>  // std::min, std::max
#include <array>      // std::array
#include <bit>        // std::endian
#include <cmath>      // std::sqrt, std::isfinite
#include <cstddef>    // std::size_t, std::ptrdiff_t
#include <cstdint>    // std::uint64_t (the length in front of every array), std::uint8_t
#include <filesystem> // std::filesystem::path
#include <fstream>    // std::ofstream
#include <functional> // std::function
#include <initializer_list> // std::initializer_list
#include <limits>           // std::numeric_limits
#include <locale>           // std::locale::classic
#include <memory>           // std::shared_ptr
#include <ostream>          // std::ostream
#include <stdexcept>        // std::invalid_argument, std::runtime_error
#include <string>           // std::string
#include <string_view>      // std::string_view
#include <type_traits>      // std::is_arithmetic_v, std::is_same_v
#include <utility>          // std::move, std::pair
#include <vector>           // std::vector

#include "detail/type_t/ga_mvec2d.hpp" // gr0 ... gr2 of a multivector
#include "detail/type_t/ga_mvec3d.hpp" // gr0 ... gr3 of a multivector
#include "ega/ga_ega3d_ops.hpp"        // the plane of a tile and its edges
#include "ga_usr_grid.hpp"             // grid_field, to_nodes, detail::grid_blades
#include "ga_usr_utilities.hpp"        // pi

/////////////////////////////////////////////////////////////////////////////////////////
// Grid fields written to a file, to look at them in ParaView or any other program that
// reads VTK's formats. The files are written here, with the standard library alone:
// neither the VTK library nor ParaView is needed to build or to run a program that does.
//
// This header is not part of ga_ega.hpp: include it where a field is written.
//
//     #include "ga/ga_usr_grid_vtk.hpp"
//
//     write_vti("field.vti", "E", E, "B", B, "div E", nabla_contract(E, 2));
//
// writes the fields under the names given, each name followed by its field. All of them
// lie on one grid: the same nodes, spacings and origin.
//
// WHAT A VALUE BECOMES. An array of the file has one number per node, or three that the
// reader takes as an arrow:
//
//     a number, a scalar, a pseudoscalar   one number
//     a vector                             three, the third zero in the plane
//     a bivector of ega3d                  three, on e23, e31, e12. They are the
//                                          components of its dual vector, so the arrow
//                                          drawn is normal to the bivector's plane: the
//                                          flux density B = dual(b) is shown as b
//     a multivector                        an array for every grade it has, named
//                                          "<name>_scalar", "_vector", "_bivector",
//                                          "_pseudoscalar"
//
// The blades are the names of the components (e1, e2, e3; e23, e31, e12).
//
// WHERE THE VALUES LIE. The file holds values at nodes. A STAGGERED field is interpolated
// there, to_nodes(s) at order 2; for another order pass to_nodes(s, order) yourself. On a
// PERIODIC axis the node past the last one is the first one again, and the grid does not
// store it. The file does, so the picture covers the whole period; an average taken over
// the points of the file counts that plane twice.
//
// The numbers are written as they are in memory, binary and without rounding.
//
// BIVECTORS AS TILES. write_tiles draws a bivector as what it is, a piece of its plane:
//
//     write_tiles("tiles.vtp", B);              // one tile per node of a field
//     write_tiles("tiles.vtp", points, Bs);     // one tile for every point and bivector
//
// The tile lies in the plane of the bivector, its area is the magnitude, and an arrow on
// it turns in the bivector's sense. So a flux density needs no dual to be drawn, nor does
// an angular velocity or an angular momentum. The direction of the tile's edges means
// nothing. (The picture is that of S. Jensen, "Teaching magnetism with bivectors",
// arXiv:2309.02548.) The two sides differ, by an array `side` of the file: 1 on the side
// from which the arrow is seen turning counterclockwise, -1 on the other, 0 on the arrow.
// ParaView opens the file with it, red, blue and a light arrow. The array `color` has the
// orange, blue and black of the article; it is shown when it is chosen and "Map Scalars"
// is switched off. The array `magnitude` is the third.
//
// The field is one of bivectors of ega3d, of pseudoscalars of ega2d, whose tiles lie in
// the plane, or of multivectors, whose grade-2 part is drawn. tile_options says which
// nodes get a tile and how large the tiles are. Area is magnitude, so a bivector a
// hundred times smaller has a tile of a tenth of the edge.
//
// A SEQUENCE in time is one file per step and a file that lists them, which is the one to
// open:
//
//     std::vector<std::pair<double, std::filesystem::path>> steps;
//     ...                                     // in the loop over the time steps
//     steps.emplace_back(t, "wave_" + std::to_string(k) + ".vti");
//     write_vti(steps.back().second, "E", E, "B", B);
//     ...                                     // after it
//     write_pvd("wave.pvd", steps);
//
// The tiles of a sequence have to be drawn to one scale. write_tiles returns the one it
// used, for the next step to take:
//
//     tile_options opt;
//     ...                                     // in the loop over the time steps
//     opt.area = write_tiles("tiles_" + std::to_string(k) + ".vtp", B, opt);
//
// An example, the field of two bar magnets as arrows and as tiles, with a script that
// draws the pictures: ga_test/utilities/vtk_examples.cpp and .py.
//
// provides:
//
// - write_vti(file, name, field, ...)     : fields on one grid, VTK image data
// - write_tiles(file, field[, options])   : the bivectors of a field as tiles, VTK
//                                           polygons
// - write_tiles(file, points, bivectors[, options])  : single bivectors as tiles
// - tile_options                          : which nodes, how large
// - write_pvd(file, steps)                : the list of a sequence's times and files
//
// All of them replace a file that exists, and throw std::runtime_error when the file
// cannot be written. write_vti refuses (std::invalid_argument) fields on different grids,
// a name that is empty and a name that appears twice; write_tiles a step between nodes
// that is zero, a negative size, and lists of different length.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga {

namespace detail {

// one array of the file: its description, and the function that writes its numbers
struct vtk_array {
    std::string name;
    char const* type{}; // "Float64", "UInt8", ...
    std::array<char const*, 3>
        blades{};             // the names of three components, if they have any
    std::size_t components{}; // 1 or 3
    std::uint64_t bytes{};
    std::function<void(std::ostream&)> write;
};

// the points of the file: the nodes of the grid, a periodic axis closed by its first node
struct vtk_geometry {
    std::array<std::size_t, 3> points{1, 1, 1};
    std::array<double, 3> spacing{1.0, 1.0, 1.0};
    std::array<double, 3> origin{0.0, 0.0, 0.0};

    std::size_t size() const { return points[0] * points[1] * points[2]; }
    friend bool operator==(vtk_geometry const&, vtk_geometry const&) = default;
};

template <typename T, std::size_t D>
vtk_geometry vtk_geometry_of(grid_field<T, D> const& g)
{
    vtk_geometry geo;
    for (std::size_t a = 0; a < D; ++a) {
        bool const periodic = (g.boundary(a) == grid_boundary::periodic);
        geo.points[a] = g.extent(a) + (periodic ? 1 : 0);
        geo.spacing[a] = double(g.spacing(a));
        geo.origin[a] = double(g.origin(a));
    }
    return geo;
}

// the name of a blade from the axes it spans (bit a = axis a), see grid_blades
constexpr char const* vtk_blade_name(unsigned axes)
{
    constexpr std::array<char const*, 8> names{"1",  "e1",  "e2",  "e12",
                                               "e3", "e31", "e23", "e123"};
    return names[axes];
}

// Adds the array of part(value) at every node. The part is a plain number or a graded
// value, whose components and blades grid_blades knows.
template <typename T, std::size_t D, typename Part>
void vtk_add_part(std::vector<vtk_array>& arrays, std::string name,
                  std::shared_ptr<grid_field<T, D> const> g, Part part)
{
    using P = std::remove_cvref_t<decltype(part(std::declval<T const&>()))>;

    std::size_t stored = 1; // the components of the value
    vtk_array array;
    array.blades = {"1", "0", "0"}; // a vector of the plane has no third one: "0"
    if constexpr (!std::is_arithmetic_v<P>) {
        stored = grid_blades<P>::axes.size();
        for (std::size_t c = 0; c < stored; ++c)
            array.blades[c] = vtk_blade_name(grid_blades<P>::axes[c]);
    }
    auto const component = [part](T const& value, std::size_t c) {
        if constexpr (std::is_arithmetic_v<P>) {
            (void)c;
            return part(value);
        }
        else {
            return grid_blades<P>::get(part(value), c);
        }
    };
    // float as it is, every other number as a double
    using C = decltype(component(std::declval<T const&>(), 0));
    using number = std::conditional_t<std::is_same_v<C, float>, float, double>;
    static_assert(sizeof(float) == 4 && sizeof(double) == 8);

    array.name = std::move(name);
    array.type = std::is_same_v<number, float> ? "Float32" : "Float64";
    array.components = (stored == 1) ? 1 : 3;
    vtk_geometry const geo = vtk_geometry_of(*g);
    array.bytes = std::uint64_t(geo.size()) * array.components * sizeof(number);
    array.write = [g = std::move(g), geo, component, stored,
                   width = array.components](std::ostream& os) {
        std::vector<number> row(geo.points[0] * width); // the nodes along axis 0
        for (std::size_t k = 0; k < geo.points[2]; ++k) {
            for (std::size_t j = 0; j < geo.points[1]; ++j) {
                for (std::size_t i = 0; i < geo.points[0]; ++i) {
                    std::array<std::size_t, 3> const at{i, j, k};
                    typename grid_field<T, D>::index idx{};
                    for (std::size_t a = 0; a < D; ++a)
                        idx[a] = std::ptrdiff_t(at[a]);
                    T const& value = (*g)(idx); // wraps past the end of a period
                    for (std::size_t c = 0; c < stored; ++c)
                        row[i * width + c] = number(component(value, c));
                }
                os.write(reinterpret_cast<char const*>(row.data()),
                         std::streamsize(row.size() * sizeof(number)));
            }
        }
    };
    arrays.push_back(std::move(array));
}

// which grades a multivector type holds
template <typename T> inline constexpr bool has_gr0 = requires(T const& M) { gr0(M); };
template <typename T> inline constexpr bool has_gr1 = requires(T const& M) { gr1(M); };
template <typename T> inline constexpr bool has_gr2 = requires(T const& M) { gr2(M); };
template <typename T> inline constexpr bool has_gr3 = requires(T const& M) { gr3(M); };

// the arrays of a field at the nodes: one, or one for every grade of a multivector
template <typename T, std::size_t D>
void vtk_add_nodes(std::vector<vtk_array>& arrays, std::string const& name,
                   std::shared_ptr<grid_field<T, D> const> const& g)
{
    if constexpr (std::is_arithmetic_v<T> || requires { grid_blades<T>::axes; }) {
        vtk_add_part(arrays, name, g, [](T const& value) { return value; });
    }
    else {
        static_assert(has_gr0<T> || has_gr1<T>,
                      "write_vti: a field of numbers, of graded EGA2D / EGA3D values or "
                      "of their multivectors");
        if constexpr (has_gr0<T>) {
            vtk_add_part(arrays, name + "_scalar", g, [](T const& M) { return gr0(M); });
        }
        if constexpr (has_gr1<T>) {
            vtk_add_part(arrays, name + "_vector", g, [](T const& M) { return gr1(M); });
        }
        if constexpr (has_gr2<T>) {
            // the pseudoscalar of ega2d, one number, or the bivector of ega3d
            using P = std::remove_cvref_t<decltype(gr2(std::declval<T const&>()))>;
            constexpr char const* grade =
                (grid_blades<P>::axes.size() == 1) ? "_pseudoscalar" : "_bivector";
            vtk_add_part(arrays, name + grade, g, [](T const& M) { return gr2(M); });
        }
        if constexpr (has_gr3<T>) {
            vtk_add_part(arrays, name + "_pseudoscalar", g,
                         [](T const& M) { return gr3(M); });
        }
    }
}

// The arrays and the grid of (name, field) and of the pairs behind it. The functions that
// write keep a pointer to the field, which lives as long as the call of write_vti.
inline void vtk_add(std::vector<vtk_array>&, vtk_geometry&) {}

template <typename T, std::size_t D, grid_placement P, typename... Rest>
void vtk_add(std::vector<vtk_array>& arrays, vtk_geometry& geo, std::string_view name,
             grid_field<T, D, P> const& field, Rest const&... rest)
{
    std::string const label(name);
    if (label.empty()) throw std::invalid_argument("write_vti: a field without a name");

    std::shared_ptr<grid_field<T, D> const> g;
    if constexpr (P == grid_placement::staggered) {
        g = std::make_shared<grid_field<T, D> const>(to_nodes(field));
    }
    else {
        g = std::shared_ptr<grid_field<T, D> const>(std::shared_ptr<void>{}, &field);
    }

    if (arrays.empty()) {
        geo = vtk_geometry_of(*g);
    }
    else if (vtk_geometry_of(*g) != geo) {
        throw std::invalid_argument("write_vti: the field '" + label +
                                    "' lies on another grid than the first one");
    }
    vtk_add_nodes(arrays, label, g);
    vtk_add(arrays, geo, rest...);
}

// text inside an attribute of an XML element
inline std::string xml_escaped(std::string const& text)
{
    std::string out;
    for (char const c : text) {
        switch (c) {
            case '&':
                out += "&amp;";
                break;
            case '<':
                out += "&lt;";
                break;
            case '>':
                out += "&gt;";
                break;
            case '"':
                out += "&quot;";
                break;
            default:
                out += c;
        }
    }
    return out;
}

// a file open for writing, its numbers with a decimal point whatever the program's locale
// says, and with every digit
inline std::ofstream vtk_open(std::filesystem::path const& file, char const* caller)
{
    std::ofstream os(file, std::ios::binary | std::ios::trunc);
    if (!os) {
        throw std::runtime_error(std::string(caller) + ": cannot open '" + file.string() +
                                 "' for writing");
    }
    os.imbue(std::locale::classic());
    os.precision(std::numeric_limits<double>::max_digits10);
    return os;
}

inline void vtk_close(std::ofstream& os, std::filesystem::path const& file,
                      char const* caller)
{
    os.close();
    if (!os) {
        throw std::runtime_error(std::string(caller) + ": writing '" + file.string() +
                                 "' failed");
    }
}

// the first lines of a file, up to the element of its kind
inline void vtk_begin(std::ostream& os, char const* kind)
{
    os << "<?xml version=\"1.0\"?>\n<VTKFile type=\"" << kind
       << "\" version=\"1.0\" byte_order=\""
       << (std::endian::native == std::endian::little ? "LittleEndian" : "BigEndian")
       << "\" header_type=\"UInt64\">\n";
}

// describes an array whose numbers begin `offset` bytes into the data behind the
// description, and moves the offset past them
inline void vtk_describe(std::ostream& os, vtk_array const& array, std::uint64_t& offset)
{
    os << "        <DataArray type=\"" << array.type << "\" Name=\""
       << xml_escaped(array.name) << "\" NumberOfComponents=\"" << array.components
       << '"';
    for (std::size_t c = 0; array.components > 1 && c < array.components; ++c) {
        if (array.blades[c] != nullptr)
            os << " ComponentName" << c << "=\"" << array.blades[c] << '"';
    }
    os << " format=\"appended\" offset=\"" << offset << "\"/>\n";
    offset += sizeof(std::uint64_t) + array.bytes;
}

// the numbers of the arrays in the order they were described, and the last lines
inline void vtk_end(std::ostream& os, std::vector<vtk_array> const& arrays)
{
    os << "  <AppendedData encoding=\"raw\">\n_";
    for (auto const& array : arrays) {
        os.write(reinterpret_cast<char const*>(&array.bytes), sizeof(array.bytes));
        array.write(os);
    }
    os << "\n  </AppendedData>\n</VTKFile>\n";
}

// the arrays over the grid in one file of VTK image data
inline void write_image_file(std::filesystem::path const& file, vtk_geometry const& geo,
                             std::vector<vtk_array> const& arrays)
{
    for (std::size_t n = 0; n < arrays.size(); ++n) {
        for (std::size_t m = 0; m < n; ++m) {
            if (arrays[m].name == arrays[n].name) {
                throw std::invalid_argument("write_vti: two arrays have the name '" +
                                            arrays[n].name + "'");
            }
        }
    }

    std::ofstream os = vtk_open(file, "write_vti");
    auto const extent = [&] {
        for (std::size_t a = 0; a < 3; ++a)
            os << (a == 0 ? "0 " : " 0 ") << geo.points[a] - 1;
    };
    auto const triple = [&](std::array<double, 3> const& x) {
        os << x[0] << ' ' << x[1] << ' ' << x[2];
    };

    vtk_begin(os, "ImageData");
    os << "  <ImageData WholeExtent=\"";
    extent();
    os << "\" Origin=\"";
    triple(geo.origin);
    os << "\" Spacing=\"";
    triple(geo.spacing);
    os << "\">\n    <Piece Extent=\"";
    extent();
    os << "\">\n      <PointData>\n";
    std::uint64_t offset = 0;
    for (auto const& array : arrays)
        vtk_describe(os, array, offset);
    os << "      </PointData>\n    </Piece>\n  </ImageData>\n";
    vtk_end(os, arrays);
    vtk_close(os, file, "write_vti");
}

} // namespace detail

// The fields, each behind its name, in one file of VTK image data (extension .vti). See
// the top of this header for what a value becomes.
template <typename... NamesAndFields>
void write_vti(std::filesystem::path const& file,
               NamesAndFields const&... names_and_fields)
{
    static_assert(sizeof...(NamesAndFields) >= 2 && sizeof...(NamesAndFields) % 2 == 0,
                  "write_vti(file, name, field, name, field, ...)");

    std::vector<detail::vtk_array> arrays;
    detail::vtk_geometry geo;
    detail::vtk_add(arrays, geo, names_and_fields...);
    detail::write_image_file(file, geo, arrays);
}

// How write_tiles draws. The area of a tile is its bivector's magnitude times one number,
// the same for every tile of the file.
struct tile_options {
    // a tile at every n-th node along each axis, from the first node on; fields only
    std::array<std::size_t, 3> every{1, 1, 1};
    // the edge of the largest tile. Zero: the smallest distance between the tiles of a
    // field, so that they do not overlap, and 1 for single bivectors
    value_t largest_edge{0.0};
    // the area drawn for the magnitude 1, in place of largest_edge; zero: not given
    value_t area{0.0};
};

namespace detail {

// the polygons of the tiles
struct tile_mesh {
    std::vector<double> points; // three per point
    std::vector<std::int64_t> corners;
    std::vector<std::int64_t> ends; // of every polygon in corners
    std::vector<std::uint8_t> color;
    std::vector<std::int32_t>
        side; // 1: the arrow turns counterclockwise; -1; 0: the arrow
    std::vector<double> magnitude;

    std::int64_t point(vec3d const& p)
    {
        points.insert(points.end(), {double(p.x), double(p.y), double(p.z)});
        return std::int64_t(points.size() / 3) - 1;
    }
    void polygon(std::initializer_list<std::int64_t> at, int which, double mag)
    {
        static constexpr std::array<std::array<std::uint8_t, 3>, 3> colors{
            {{30, 115, 215}, {15, 15, 15}, {255, 185, 30}}}; // blue, black, orange
        corners.insert(corners.end(), at.begin(), at.end());
        ends.push_back(std::int64_t(corners.size()));
        auto const& c = colors[std::size_t(which + 1)];
        color.insert(color.end(), c.begin(), c.end());
        side.push_back(which);
        magnitude.push_back(mag);
    }
};

// The tile of B at P, `edge` long, its sides and arrows `gap` apart.
inline void add_tile(tile_mesh& mesh, vec3d const& P, bivec3d const& B, value_t edge,
                     value_t gap)
{
    using namespace ega;
    double const mag = double(value_t(nrm(B)));
    bivec3d const plane = normalize(B);
    vec3d const up(dual(plane)); // off the side that sees the arrow counterclockwise
    // two edges with u ^ v = plane: u as upright as the plane lets it be, v a quarter
    // turn further in the sense of B
    vec3d const axis = (std::abs(up.z) < 0.8) ? e3_3d : e1_3d;
    vec3d const u = normalize(vec3d(project_onto(axis, plane)));
    vec3d const v = rotate(u, get_rotor(plane, value_t(0.5 * pi)));

    value_t const a = value_t(0.5) * edge;
    for (int const which : {1, -1}) {
        vec3d const c = P + value_t(which) * gap * up;
        auto const corner = [&](value_t x, value_t y) {
            return mesh.point(c + a * x * u + a * y * v);
        };
        std::int64_t const p0 = corner(-1, -1), p1 = corner(1, -1), p2 = corner(1, 1),
                           p3 = corner(-1, 1);
        // listed counterclockwise as seen from its own side
        if (which == 1) mesh.polygon({p0, p1, p2, p3}, which, mag);
        else mesh.polygon({p3, p2, p1, p0}, which, mag);

        // the arrow, above its side: a ring of short pieces from the angle t0 to t1 in
        // the sense of B, then the head
        vec3d const k = P + value_t(3 * which) * gap * up;
        auto const ring = [&](value_t r, value_t t) {
            return mesh.point(k + a * r * (std::cos(t) * u + std::sin(t) * v));
        };
        constexpr int pieces = 16;
        value_t const t0 = value_t(0.3), t1 = value_t(5.0);
        std::int64_t in = ring(value_t(0.50), t0), out = ring(value_t(0.62), t0);
        for (int n = 1; n <= pieces; ++n) {
            value_t const t = t0 + (t1 - t0) * value_t(n) / value_t(pieces);
            std::int64_t const in_next = ring(value_t(0.50), t);
            std::int64_t const out_next = ring(value_t(0.62), t);
            mesh.polygon({in, out, out_next, in_next}, 0, mag);
            in = in_next;
            out = out_next;
        }
        mesh.polygon({ring(value_t(0.34), t1), ring(value_t(0.78), t1),
                      ring(value_t(0.58), t1 + value_t(0.65))},
                     0, mag);
    }
}

template <typename N>
vtk_array vtk_list(char const* name, char const* type, std::size_t components,
                   std::vector<N> const& values)
{
    vtk_array array;
    array.name = name;
    array.type = type;
    array.components = components;
    array.bytes = std::uint64_t(values.size()) * sizeof(N);
    array.write = [&values](std::ostream& os) {
        os.write(reinterpret_cast<char const*>(values.data()),
                 std::streamsize(values.size() * sizeof(N)));
    };
    return array;
}

// the tiles of the bivectors at the points, the largest edge `largest` if the options
// name neither an edge nor an area
inline value_t write_tile_file(std::filesystem::path const& file,
                               std::vector<vec3d> const& points,
                               std::vector<bivec3d> const& bivectors,
                               tile_options const& options, value_t largest)
{
    if (!(options.largest_edge >= 0.0) || !(options.area >= 0.0) ||
        !std::isfinite(options.largest_edge) || !std::isfinite(options.area)) {
        throw std::invalid_argument(
            "write_tiles: the size of a tile must be finite and not negative");
    }
    std::vector<value_t> mag;
    value_t top = 0.0;
    for (auto const& B : bivectors) {
        mag.push_back(value_t(ega::nrm(B)));
        if (std::isfinite(mag.back())) top = std::max(top, mag.back());
    }
    if (options.largest_edge > 0.0) largest = options.largest_edge;
    value_t const area = (options.area > 0.0) ? options.area
                         : (top > 0.0)        ? largest * largest / top
                                              : value_t(0.0);
    largest = std::sqrt(area * top);

    tile_mesh mesh;
    for (std::size_t n = 0; n < points.size(); ++n) {
        // no plane to draw: zero, rounding beside the largest, or not a number
        if (!std::isfinite(mag[n]) || !(mag[n] > value_t(1.0e-12) * top)) continue;
        value_t const edge = std::sqrt(area * mag[n]);
        // far enough apart for the picture to keep the sides apart, near enough for a
        // small tile to stay flat
        value_t const gap = std::min(value_t(0.005) * largest, value_t(0.05) * edge);
        add_tile(mesh, points[n], bivectors[n], edge, gap);
    }

    std::vector<vtk_array> const arrays{
        vtk_list("color", "UInt8", 3, mesh.color),
        vtk_list("side", "Int32", 1, mesh.side),
        vtk_list("magnitude", "Float64", 1, mesh.magnitude),
        vtk_list("Points", "Float64", 3, mesh.points),
        vtk_list("connectivity", "Int64", 1, mesh.corners),
        vtk_list("offsets", "Int64", 1, mesh.ends)};

    std::ofstream os = vtk_open(file, "write_tiles");
    vtk_begin(os, "PolyData");
    os << "  <PolyData>\n    <Piece NumberOfPoints=\"" << mesh.points.size() / 3
       << "\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\" "
       << "NumberOfPolys=\"" << mesh.ends.size() << "\">\n"
       << "      <CellData Scalars=\"side\">\n";
    std::uint64_t offset = 0;
    for (std::size_t n : {0u, 1u, 2u})
        vtk_describe(os, arrays[n], offset);
    os << "      </CellData>\n      <Points>\n";
    vtk_describe(os, arrays[3], offset);
    os << "      </Points>\n      <Polys>\n";
    vtk_describe(os, arrays[4], offset);
    vtk_describe(os, arrays[5], offset);
    os << "      </Polys>\n    </Piece>\n  </PolyData>\n";
    vtk_end(os, arrays);
    vtk_close(os, file, "write_tiles");
    return area;
}

// the bivector a tile is drawn for: of ega3d; the pseudoscalar of ega2d, in the plane;
// the grade-2 part of a multivector
template <typename T> bivec3d tile_bivector(BiVec3d<T> const& B)
{
    return {value_t(B.x), value_t(B.y), value_t(B.z)};
}
template <typename T> bivec3d tile_bivector(PScalar2d<T> B)
{
    return {value_t(0.0), value_t(0.0), value_t(T(B))};
}
template <typename M>
    requires(has_gr2<M>)
bivec3d tile_bivector(M const& m)
{
    return tile_bivector(gr2(m));
}

} // namespace detail

// The bivectors of a field as tiles, a file of VTK polygons (extension .vtp). See the top
// of this header. Returns the area drawn for the magnitude 1, to give to the next file of
// a sequence as tile_options::area; zero if there was no bivector to draw.
template <typename T, std::size_t D, grid_placement P>
value_t write_tiles(std::filesystem::path const& file, grid_field<T, D, P> const& field,
                    tile_options const& options = {})
{
    static_assert(
        requires(T const& value) { detail::tile_bivector(value); },
        "write_tiles: a field of bivectors, or of multivectors that have them; of a "
        "vector field b draw the dual, B = dual(b)");

    if constexpr (P == grid_placement::staggered) {
        return write_tiles(file, to_nodes(field), options);
    }
    else {
        std::vector<vec3d> points;
        std::vector<bivec3d> bivectors;
        value_t nearest = 0.0; // the smallest distance between two tiles along an axis
        for (std::size_t a = 0; a < D; ++a) {
            if (options.every[a] == 0) {
                throw std::invalid_argument(
                    "write_tiles: a tile at every 0-th node along axis " +
                    std::to_string(a));
            }
            value_t const d = value_t(options.every[a]) * field.spacing(a);
            bool const several = field.extent(a) > options.every[a];
            if (several && (nearest == 0.0 || d < nearest)) nearest = d;
        }
        for (std::size_t n = 0; n < field.size(); ++n) {
            auto const at = field.index_of(n);
            bool chosen = true;
            for (std::size_t a = 0; a < D; ++a)
                chosen = chosen && std::size_t(at[a]) % options.every[a] == 0;
            if (!chosen) continue;
            auto const p = field.point(at);
            if constexpr (D == 1) points.emplace_back(p, value_t(0.0), value_t(0.0));
            else if constexpr (D == 2) points.emplace_back(p.x, p.y, value_t(0.0));
            else points.push_back(p);
            bivectors.push_back(detail::tile_bivector(field.values()[n]));
        }
        return detail::write_tile_file(file, points, bivectors, options,
                                       nearest > 0.0 ? nearest : value_t(1.0));
    }
}

// Single bivectors as tiles, each centered on its point.
inline value_t write_tiles(std::filesystem::path const& file,
                           std::vector<vec3d> const& points,
                           std::vector<bivec3d> const& bivectors,
                           tile_options const& options = {})
{
    if (points.size() != bivectors.size()) {
        throw std::invalid_argument("write_tiles: " + std::to_string(points.size()) +
                                    " points for " + std::to_string(bivectors.size()) +
                                    " bivectors");
    }
    return detail::write_tile_file(file, points, bivectors, options, value_t(1.0));
}

// The times of a sequence and the file of each, in the order given (extension .pvd). The
// files are named as they were for write_vti; the list refers to them from the folder it
// lies in, so the folder can be moved as a whole.
inline void write_pvd(std::filesystem::path const& file,
                      std::vector<std::pair<double, std::filesystem::path>> const& steps)
{
    std::ofstream os = detail::vtk_open(file, "write_pvd");
    os << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"1.0\">\n"
       << "  <Collection>\n";
    for (auto const& [time, step] : steps) {
        // XML is UTF-8, which a path need not be on every platform
        auto const from_here =
            step.lexically_proximate(file.parent_path()).generic_u8string();
        std::string const name(reinterpret_cast<char const*>(from_here.data()),
                               from_here.size());
        os << "    <DataSet timestep=\"" << time << "\" file=\""
           << detail::xml_escaped(name) << "\"/>\n";
    }
    os << "  </Collection>\n</VTKFile>\n";
    detail::vtk_close(os, file, "write_pvd");
}

} // namespace hd::ga
