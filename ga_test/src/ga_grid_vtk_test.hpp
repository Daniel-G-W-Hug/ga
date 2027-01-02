#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <locale>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ega/ga_ega2d_ops_calculus.hpp" // nabla of a grid field
#include "ga/ega/ga_ega3d_ops_calculus.hpp"
#include "ga/ga_usr_grid_vtk.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// write_vti, write_tiles and write_pvd (ga/ga_usr_grid_vtk.hpp): what is in the files,
// read back with the reader below, which knows the format and nothing of the library. No
// VTK is needed.
/////////////////////////////////////////////////////////////////////////////////////////

namespace vtk_files {

using namespace hd::ga;
namespace fs = std::filesystem;

// a folder of its own for the files of a test, removed with everything in it at the end
struct scratch_folder {
    fs::path path;

    scratch_folder()
    {
        std::random_device rd; // two test programs may run at the same time
        path = fs::temp_directory_path() /
               ("ga_vtk_test_" + std::to_string(rd()) + "_" + std::to_string(rd()));
        fs::create_directories(path);
    }
    ~scratch_folder()
    {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
    scratch_folder(scratch_folder const&) = delete;
    scratch_folder& operator=(scratch_folder const&) = delete;
};

inline std::string content(fs::path const& file)
{
    std::ifstream is(file, std::ios::binary);
    REQUIRE(is.good());
    return {std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>()};
}

// the value of an attribute in the text of one element; empty if it has none
inline std::string attribute(std::string const& element, std::string const& name)
{
    std::string const key = " " + name + "=\"";
    std::size_t const at = element.find(key);
    if (at == std::string::npos) return {};
    std::size_t const begin = at + key.size();
    return element.substr(begin, element.find('"', begin) - begin);
}

struct file_array {
    std::string type;
    std::string components;
    std::vector<std::string> blades;
    std::vector<double> values;
};

struct image {
    std::string extent, origin, spacing;
    std::vector<std::pair<std::string, file_array>> arrays;

    file_array const& operator[](std::string const& name) const
    {
        for (auto const& [n, a] : arrays) {
            if (n == name) return a;
        }
        throw std::runtime_error("no array " + name);
    }
    bool has(std::string const& name) const
    {
        for (auto const& entry : arrays) {
            if (entry.first == name) return true;
        }
        return false;
    }
};

// the text of the first element with this tag at or after `from`, without its ">"
inline std::string element(std::string const& text, std::string const& tag,
                           std::size_t from = 0)
{
    std::size_t const begin = text.find("<" + tag + " ", from);
    return begin == std::string::npos ? std::string{}
                                      : text.substr(begin, text.find('>', begin) - begin);
}

// every array of a file, its numbers as doubles whatever their type
inline std::vector<std::pair<std::string, file_array>>
read_arrays(std::string const& text)
{
    std::vector<std::pair<std::string, file_array>> arrays;
    CHECK(attribute(element(text, "VTKFile"), "header_type") == "UInt64");
    std::string const marker = "<AppendedData encoding=\"raw\">\n_";
    std::size_t const data = text.find(marker) + marker.size();
    std::size_t end = data;
    for (std::size_t at = text.find("<DataArray "); at < data;
         at = text.find("<DataArray ", at + 1)) {
        std::string const e = element(text, "DataArray", at);
        file_array a;
        a.type = attribute(e, "type");
        a.components = attribute(e, "NumberOfComponents");
        for (char const* c : {"0", "1", "2"})
            a.blades.push_back(attribute(e, std::string("ComponentName") + c));

        std::size_t const begin = data + std::stoull(attribute(e, "offset"));
        CHECK(begin == end); // one array behind the other
        std::uint64_t bytes = 0;
        std::memcpy(&bytes, text.data() + begin, sizeof(bytes));
        char const* const first = text.data() + begin + sizeof(bytes);
        REQUIRE(begin + sizeof(bytes) + bytes <= text.size());
        auto const numbers = [&]<typename N>(N) {
            for (std::size_t n = 0; n < bytes / sizeof(N); ++n) {
                N x{};
                std::memcpy(&x, first + n * sizeof(N), sizeof(N));
                a.values.push_back(double(x));
            }
        };
        if (a.type == "Float32") numbers(float{});
        else if (a.type == "Float64") numbers(double{});
        else if (a.type == "UInt8") numbers(std::uint8_t{});
        else if (a.type == "Int32") numbers(std::int32_t{});
        else if (a.type == "Int64") numbers(std::int64_t{});
        end = begin + sizeof(bytes) + bytes;
        arrays.emplace_back(attribute(e, "Name"), std::move(a));
    }
    // nothing but the closing tags behind the last array
    CHECK(text.substr(end) == "\n  </AppendedData>\n</VTKFile>\n");
    return arrays;
}

inline image read_vti(fs::path const& file)
{
    std::string const text = content(file);
    image im;
    std::string const head = element(text, "ImageData");
    im.extent = attribute(head, "WholeExtent");
    im.origin = attribute(head, "Origin");
    im.spacing = attribute(head, "Spacing");
    CHECK(attribute(element(text, "Piece"), "Extent") == im.extent);
    im.arrays = read_arrays(text);
    return im;
}

// a tile of a file of tiles, as its polygons say
struct tile {
    vec3d center{};
    bivec3d front{};    // the area of the side `side` = 1, in the sense of its corners
    bivec3d back{};     // the same of the side -1
    bivec3d arrow{};    // what its arrows sweep about the center, piece by piece
    int arrow_parts{0}; // the pieces that turn in the sense of `front`
    int parts{0};
    double magnitude{0.0};
    double depth{
        0.0}; // the largest distance of a point from the plane through the center
};

// The tiles of a file: a side 1 begins one, everything up to the next belongs to it.
inline std::vector<tile> read_tiles(fs::path const& file)
{
    using namespace hd::ga::ega;
    std::string const text = content(file);
    image all; // for the access by name
    all.arrays = read_arrays(text);
    std::string const piece = element(text, "Piece");
    auto const& x = all["Points"].values;
    auto const& corner = all["connectivity"].values;
    auto const& end = all["offsets"].values;
    auto const& side = all["side"].values;
    CHECK(attribute(piece, "NumberOfPoints") == std::to_string(x.size() / 3));
    CHECK(attribute(piece, "NumberOfPolys") == std::to_string(end.size()));
    CHECK(attribute(element(text, "CellData"), "Scalars") == "side");
    CHECK(side.size() == end.size());
    CHECK(all["color"].values.size() == 3 * end.size());
    CHECK(all["magnitude"].values.size() == end.size());

    std::vector<tile> tiles;
    vec3d before{}; // the middle of the piece of the arrow before this one
    bool first = true;
    for (std::size_t n = 0; n < end.size(); ++n) {
        std::vector<vec3d> q;
        for (std::size_t c = (n == 0) ? 0 : std::size_t(end[n - 1]);
             c < std::size_t(end[n]); ++c) {
            std::size_t const p = 3 * std::size_t(corner.at(c));
            q.emplace_back(value_t(x.at(p)), value_t(x.at(p + 1)), value_t(x.at(p + 2)));
        }
        vec3d middle{};
        for (auto const& p : q)
            middle = middle + p * value_t(1.0 / double(q.size()));
        bivec3d area{};
        for (std::size_t k = 0; k < q.size(); ++k) {
            area = area + value_t(0.5) * wdg(vec3d(q[k] - middle),
                                             vec3d(q[(k + 1) % q.size()] - middle));
        }
        double const* const rgb = all["color"].values.data() + 3 * n;
        if (side[n] == 1) {
            tiles.emplace_back();
            tiles.back().center = middle;
            tiles.back().front = area;
            CHECK((rgb[0] > 200 && rgb[2] < 60)); // orange
        }
        REQUIRE(!tiles.empty());
        tile& t = tiles.back();
        t.magnitude = all["magnitude"].values[n];
        if (side[n] == -1) {
            t.back = area;
            t.center = value_t(0.5) * (t.center + middle); // between the two sides
            CHECK((rgb[0] < 60 && rgb[2] > 200));          // blue
        }
        if (side[n] != 0) {
            first = true;
            continue;
        }
        vec3d const about = project_onto(vec3d(middle - t.center), t.front);
        if (!first) {
            bivec3d const swept = wdg(before, about);
            ++t.parts;
            if (value_t(dot(swept, t.front)) > 0.0) ++t.arrow_parts;
        }
        before = about;
        first = false;
        for (auto const& p : q) {
            vec3d const off = reject_from(vec3d(p - t.center), t.front);
            t.depth = std::max(t.depth, double(value_t(nrm(off))));
        }
    }
    return tiles;
}

inline constexpr std::array<axis_boundary, 3> all_bounded{
    grid_boundary::bounded, grid_boundary::bounded, grid_boundary::bounded};

} // namespace vtk_files

TEST_SUITE("grid fields in a file")
{
    using namespace vtk_files;
    using namespace hd::ga::ega;

    TEST_CASE("write_vti: every value of every field, at its place, without rounding")
    {
        scratch_folder const folder;
        // as many nodes, as large a spacing on no two axes
        std::array<std::size_t, 3> const n{4, 3, 2};
        std::array<value_t, 3> const h{0.1, 0.25, 1.0 / 3.0};
        std::array<value_t, 3> const o{1.0, -2.0, 1.0e-7};
        grid_field<scalar3d, 3> phi(n, h, o, all_bounded);
        grid_field<vec3d, 3> E(n, h, o, all_bounded);
        grid_field<bivec3d, 3> B(n, h, o, all_bounded);
        grid_field<pscalar3d, 3> q(n, h, o, all_bounded);
        grid_field<value_t, 3> T(n, h, o, all_bounded);
        phi.sample([](vec3d const& r) { return scalar3d(r.x / 3 + r.y * r.z); });
        E.sample([](vec3d const& r) { return vec3d(r.x / 7, r.y / 7, r.z / 7); });
        B.sample([](vec3d const& r) { return bivec3d(r.y / 3, r.z / 3, r.x / 3); });
        q.sample([](vec3d const& r) { return pscalar3d(r.x * r.y / 11); });
        T.sample([](vec3d const& r) { return r.z + r.x / 13; });

        fs::path const file = folder.path / "fields.vti";
        write_vti(file, "phi", phi, "E", E, "B", B, "q", q, "T", T);
        image const im = read_vti(file);

        CHECK(im.extent == "0 3 0 2 0 1");
        REQUIRE(im.arrays.size() == 5);
        // the numbers of the grid come back as they were
        std::istringstream origin(im.origin);
        std::istringstream spacing(im.spacing);
        for (std::size_t a = 0; a < 3; ++a) {
            double x = 0, s = 0;
            origin >> x;
            spacing >> s;
            CHECK(x == o[a]);
            CHECK(s == h[a]);
        }

        CHECK(im["phi"].components == "1");
        CHECK(im["E"].components == "3");
        CHECK(im["B"].components == "3");
        CHECK(im["q"].components == "1");
        CHECK(im["T"].components == "1");
        CHECK(im["phi"].type == "Float64");
        CHECK(im["E"].blades == std::vector<std::string>{"e1", "e2", "e3"});
        CHECK(im["B"].blades == std::vector<std::string>{"e23", "e31", "e12"});

        int wrong = 0;
        for (std::size_t p = 0; p < phi.size(); ++p) {
            // VTK's order is the storage's, axis 0 fastest
            if (im["phi"].values.at(p) != value_t(phi.values()[p])) ++wrong;
            if (im["q"].values.at(p) != value_t(q.values()[p])) ++wrong;
            if (im["T"].values.at(p) != T.values()[p]) ++wrong;
            vec3d const e(im["E"].values.at(3 * p), im["E"].values.at(3 * p + 1),
                          im["E"].values.at(3 * p + 2));
            bivec3d const b(im["B"].values.at(3 * p), im["B"].values.at(3 * p + 1),
                            im["B"].values.at(3 * p + 2));
            vec3d const& e0 = E.values()[p];
            bivec3d const& b0 = B.values()[p];
            if (e.x != e0.x || e.y != e0.y || e.z != e0.z) ++wrong;
            if (b.x != b0.x || b.y != b0.y || b.z != b0.z) ++wrong;
        }
        CHECK(wrong == 0);
        CHECK(im["E"].values.size() == 3 * E.size());
    }

    TEST_CASE("write_vti: a bivector is shown as its dual vector")
    {
        scratch_folder const folder;
        grid_field<vec3d, 3> b({3, 2, 2}, {1.0, 1.0, 1.0}, {}, all_bounded);
        b.sample([](vec3d const& r) { return vec3d(1.0 + r.x, 2.0 - r.y, 3.0 * r.z); });
        auto const B = grid_map(b, [](vec3d const& v) { return bivec3d(dual(v)); });
        write_vti(folder.path / "b.vti", "b", b, "B", B);
        image const im = read_vti(folder.path / "b.vti");
        CHECK(im["B"].values == im["b"].values);
        CHECK(im["B"].blades != im["b"].blades);
    }

    TEST_CASE("write_vti: the plane, a line, and float")
    {
        scratch_folder const folder;
        // in the plane a vector gets a third component, zero; the area one number
        grid_field<vec2d, 2> v({3, 2}, {0.5, 0.25}, {1.0, 2.0},
                               {grid_boundary::bounded, grid_boundary::bounded});
        v.sample([](vec2d const& r) { return vec2d(r.x, -r.y); });
        auto const w = grid_map(v, [](vec2d const& u) { return pscalar2d(u.x * u.y); });
        write_vti(folder.path / "plane.vti", "v", v, "w", w);
        image const plane = read_vti(folder.path / "plane.vti");
        CHECK(plane.extent == "0 2 0 1 0 0");
        CHECK(plane.origin == "1 2 0");
        CHECK(plane.spacing == "0.5 0.25 1");
        CHECK(plane["v"].blades == std::vector<std::string>{"e1", "e2", "0"});
        CHECK(plane["v"].values == std::vector<double>{1.0, -2.0, 0, 1.5, -2.0, 0, 2.0,
                                                       -2.0, 0, 1.0, -2.25, 0, 1.5, -2.25,
                                                       0, 2.0, -2.25, 0});
        CHECK(plane["w"].components == "1");
        CHECK(plane["w"].values == std::vector<double>{-2, -3, -4, -2.25, -3.375, -4.5});

        // on a line
        grid_field<value_t, 1> u({4}, {0.5}, {}, {grid_boundary::bounded});
        u.sample([](value_t x) { return x * x; });
        write_vti(folder.path / "line.vti", "u", u);
        image const line = read_vti(folder.path / "line.vti");
        CHECK(line.extent == "0 3 0 0 0 0");
        CHECK(line["u"].values == std::vector<double>{0.0, 0.25, 1.0, 2.25});

        // float stays float
        grid_field<Vec2d<float>, 2> f({2, 1}, {1.0, 1.0}, {},
                                      {grid_boundary::bounded, grid_boundary::bounded});
        f.values() = {Vec2d<float>(0.1f, 0.2f), Vec2d<float>(0.3f, 0.4f)};
        write_vti(folder.path / "float.vti", "f", f);
        image const single = read_vti(folder.path / "float.vti");
        CHECK(single["f"].type == "Float32");
        CHECK(single["f"].values ==
              std::vector<double>{0.1f, 0.2f, 0.0, 0.3f, 0.4f, 0.0});
    }

    TEST_CASE("write_vti: a multivector is written grade by grade")
    {
        scratch_folder const folder;
        std::array<std::size_t, 3> const n{5, 4, 3};
        grid_field<vec3d, 3> E(n, {0.1, 0.2, 0.3}, {}, all_bounded);
        // div E = 6, and curl e_3 * 2
        E.sample(
            [](vec3d const& r) { return vec3d(r.x - r.y, r.x + 2.0 * r.y, 3.0 * r.z); });
        auto const dE = nabla(E);
        write_vti(folder.path / "nabla.vti", "nabla E", dE);
        image const im = read_vti(folder.path / "nabla.vti");
        // nabla of a field gives the full multivector; of a vector, its even grades
        REQUIRE(im.arrays.size() == 4);
        CHECK(im["nabla E_vector"].values == std::vector<double>(3 * dE.size(), 0.0));
        CHECK(im["nabla E_pseudoscalar"].values == std::vector<double>(dE.size(), 0.0));
        CHECK(im["nabla E_scalar"].components == "1");
        CHECK(im["nabla E_bivector"].components == "3");
        int wrong = 0;
        for (std::size_t p = 0; p < dE.size(); ++p) {
            auto const& B = im["nabla E_bivector"].values;
            bivec3d const at = gr2(dE.values()[p]);
            if (im["nabla E_scalar"].values.at(p) != value_t(gr0(dE.values()[p])))
                ++wrong;
            if (B.at(3 * p) != at.x || B.at(3 * p + 1) != at.y || B.at(3 * p + 2) != at.z)
                ++wrong;
        }
        CHECK(wrong == 0);
        CHECK(im["nabla E_scalar"].values[7] == doctest::Approx(6.0));
        CHECK(im["nabla E_bivector"].values[3 * 7 + 2] == doctest::Approx(2.0));

        // the other multivectors: which grades, and that each has its own numbers
        grid_field<mvec3d, 3> M({2, 1, 1}, {1, 1, 1}, {}, all_bounded);
        M.values() = {mvec3d(1, 2, 3, 4, 5, 6, 7, 8),
                      mvec3d(9, 10, 11, 12, 13, 14, 15, 16)};
        auto const U =
            grid_map(M, [](mvec3d const& m) { return mvec3d_u(gr1(m), gr3(m)); });
        write_vti(folder.path / "mv.vti", "M", M, "U", U);
        image const mv = read_vti(folder.path / "mv.vti");
        REQUIRE(mv.arrays.size() == 6);
        CHECK(mv["M_scalar"].values == std::vector<double>{1, 9});
        CHECK(mv["M_vector"].values == std::vector<double>{2, 3, 4, 10, 11, 12});
        CHECK(mv["M_bivector"].values == std::vector<double>{5, 6, 7, 13, 14, 15});
        CHECK(mv["M_pseudoscalar"].values == std::vector<double>{8, 16});
        CHECK(mv["U_vector"].values == mv["M_vector"].values);
        CHECK(mv["U_pseudoscalar"].values == mv["M_pseudoscalar"].values);

        // in the plane grade two is the pseudoscalar
        grid_field<mvec2d, 2> M2({2, 1}, {1, 1}, {},
                                 {grid_boundary::bounded, grid_boundary::bounded});
        M2.values() = {mvec2d(1, 2, 3, 4), mvec2d(5, 6, 7, 8)};
        auto const C =
            grid_map(M2, [](mvec2d const& m) { return mvec2d_e(gr0(m), gr2(m)); });
        write_vti(folder.path / "mv2.vti", "M", M2, "C", C);
        image const mv2 = read_vti(folder.path / "mv2.vti");
        REQUIRE(mv2.arrays.size() == 5);
        CHECK(mv2["M_vector"].values == std::vector<double>{2, 3, 0, 6, 7, 0});
        CHECK(mv2["M_pseudoscalar"].values == std::vector<double>{4, 8});
        CHECK(mv2["C_scalar"].values == std::vector<double>{1, 5});
        CHECK(mv2["C_pseudoscalar"].values == std::vector<double>{4, 8});
        CHECK_FALSE(mv2.has("M_bivector"));
    }

    TEST_CASE("write_vti: a staggered field at the nodes, a period closed")
    {
        scratch_folder const folder;
        // periodic along x and z, walls along y
        std::array<axis_boundary, 3> const kinds{
            grid_boundary::periodic, grid_boundary::bounded, grid_boundary::periodic};
        std::array<std::size_t, 3> const n{4, 3, 5};
        std::array<value_t, 3> const h{0.25, 0.5, 0.2};
        staggered_field<bivec3d, 3> B(n, h, {}, kinds);
        B.sample([](vec3d const& r) {
            return bivec3d(std::sin(2.0 * pi * r.x), r.y * std::cos(2.0 * pi * r.z), r.y);
        });
        auto const at_nodes = to_nodes(B);
        write_vti(folder.path / "B.vti", "B", B, "B again", at_nodes);
        image const im = read_vti(folder.path / "B.vti");

        // one plane of nodes more along each periodic axis, the first one once more
        CHECK(im.extent == "0 4 0 2 0 5");
        REQUIRE(im["B"].values.size() == 3 * 5 * 3 * 6);
        CHECK(im["B"].values == im["B again"].values);
        int wrong = 0;
        for (std::ptrdiff_t k = 0; k <= 5; ++k)
            for (std::ptrdiff_t j = 0; j < 3; ++j)
                for (std::ptrdiff_t i = 0; i <= 4; ++i) {
                    bivec3d const& b = at_nodes(i % 4, j, k % 5);
                    std::size_t const p = 3 * std::size_t(i + 5 * (j + 3 * k));
                    auto const& v = im["B"].values;
                    if (v[p] != b.x || v[p + 1] != b.y || v[p + 2] != b.z) ++wrong;
                }
        CHECK(wrong == 0);
    }

    TEST_CASE("write_vti: names as they are, a decimal point in every locale, refusals")
    {
        scratch_folder const folder;
        grid_field<value_t, 1> u({2}, {0.5}, {0.25}, {grid_boundary::bounded});
        u.values() = {1.0, 2.0};

        // characters that mean something in XML
        fs::path const file = folder.path / "names.vti";
        write_vti(file, "|u| < 1 & \"more\" > 0", u);
        CHECK(content(file).find("Name=\"|u| &lt; 1 &amp; &quot;more&quot; &gt; 0\"") !=
              std::string::npos);

        // a program whose numbers have a decimal comma
        struct comma : std::numpunct<char> {
            char do_decimal_point() const override { return ','; }
            char do_thousands_sep() const override { return '.'; }
            std::string do_grouping() const override { return "\3"; }
        };
        std::locale const before = std::locale::global(
            std::locale(std::locale::classic(), new comma)); // owned by the locale
        write_vti(file, "u", u);
        write_pvd(folder.path / "names.pvd", {{1234.5, file}});
        std::locale::global(before);
        CHECK(read_vti(file).origin == "0.25 0 0");
        CHECK(read_vti(file).spacing == "0.5 1 1");
        CHECK(content(folder.path / "names.pvd").find("timestep=\"1234.5\"") !=
              std::string::npos);

        // a file that exists is replaced
        write_vti(file, "v", u);
        CHECK_FALSE(read_vti(file).has("u"));

        // refused: another grid (nodes, spacing, origin, a period), no name, a name twice
        grid_field<value_t, 1> const more({3}, {0.5}, {0.25}, {grid_boundary::bounded});
        grid_field<value_t, 1> const finer({2}, {0.4}, {0.25}, {grid_boundary::bounded});
        grid_field<value_t, 1> const moved({2}, {0.5}, {0.5}, {grid_boundary::bounded});
        grid_field<value_t, 1> const closed({2}, {0.5}, {0.25});
        for (auto const* other : {&more, &finer, &moved, &closed}) {
            CHECK_THROWS_WITH_AS(
                write_vti(file, "u", u, "w", *other),
                "write_vti: the field 'w' lies on another grid than the first one",
                std::invalid_argument);
        }
        // another condition at the same walls is the same grid
        grid_field<value_t, 1> const held({2}, {0.5}, {0.25}, {grid_boundary::dirichlet});
        CHECK_NOTHROW(write_vti(file, "u", u, "w", held));
        CHECK_THROWS_WITH_AS(write_vti(file, "", u), "write_vti: a field without a name",
                             std::invalid_argument);
        CHECK_THROWS_WITH_AS(write_vti(file, "u", u, "u", u),
                             "write_vti: two arrays have the name 'u'",
                             std::invalid_argument);
        // refused before the file is touched
        CHECK(read_vti(file).has("w"));

        // a folder that is not there
        CHECK_THROWS_AS(write_vti(folder.path / "none" / "u.vti", "u", u),
                        std::runtime_error);
        CHECK_THROWS_AS(write_pvd(folder.path / "none" / "u.pvd", {}),
                        std::runtime_error);
    }

    TEST_CASE("write_tiles: a tile is its bivector - plane, area and orientation")
    {
        scratch_folder const folder;
        // the basis planes in both senses, and planes in general position, two of them
        // nearly level, where the choice of the tile's edges changes
        std::vector<bivec3d> const Bs{
            {0, 0, 2},       {0, 0, -2},        {3, 0, 0},         {-3, 0, 0},
            {0, 1, 0},       {0, -0.5, 0},      {0.3, -1.1, 0.7},  {-2.0, 0.4, 1.5},
            {0.5, 0.5, 0.9}, {0.55, 0.5, -1.0}, {1e-3, 2e-3, 1e-3}};
        std::vector<vec3d> points;
        for (std::size_t n = 0; n < Bs.size(); ++n)
            points.emplace_back(4.0 * value_t(n), -1.0, 0.5 * value_t(n));

        fs::path const file = folder.path / "tiles.vtp";
        value_t const area = write_tiles(file, points, Bs);
        auto const tiles = read_tiles(file);
        REQUIRE(tiles.size() == Bs.size());
        // the largest, of magnitude 3, has the edge 1
        CHECK(area == doctest::Approx(1.0 / 3.0).epsilon(1e-14));
        for (std::size_t n = 0; n < Bs.size(); ++n) {
            CAPTURE(n);
            tile const& t = tiles[n];
            double const mag = value_t(nrm(Bs[n]));
            CHECK(t.magnitude == mag);
            CHECK(is_close(t.center, points[n]));
            // the corners of a side run as the arrow does when seen from that side: as B
            // on the one, against it on the other
            // (to the rounding of a corner's position, up to 40, times the edge)
            double const rounding = 4e-14 * std::sqrt(double(area) * mag);
            CHECK(value_t(nrm(t.front - area * Bs[n])) < rounding);
            CHECK(value_t(nrm(t.back + area * Bs[n])) < rounding);
            // the arrows, on both sides, turn as B all along
            CHECK(t.parts == 2 * 16);
            CHECK(t.arrow_parts == t.parts);
            // and lie beside their side, close to the plane
            CHECK(t.depth > 0.0);
            CHECK(t.depth <= 0.16 * std::sqrt(double(area) * mag));
        }
    }

    TEST_CASE("write_tiles: how large, and one scale for a sequence")
    {
        scratch_folder const folder;
        fs::path const file = folder.path / "tiles.vtp";
        std::vector<vec3d> const points{{0, 0, 0}, {5, 0, 0}};
        std::vector<bivec3d> const Bs{{0, 0, 4}, {0, 1, 0}};
        auto const size = [&](std::size_t n) {
            return double(value_t(nrm(read_tiles(file).at(n).front)));
        };

        value_t const a = write_tiles(file, points, Bs, {.largest_edge = 0.5});
        CHECK(size(0) == doctest::Approx(0.25));
        CHECK(size(1) == doctest::Approx(0.0625)); // a quarter, half the edge
        // the next step, half as strong, at the same scale: half the area
        std::vector<bivec3d> const later{{0, 0, 2}, {0, 0.5, 0}};
        CHECK(write_tiles(file, points, later, {.area = a}) == a);
        CHECK(size(0) == doctest::Approx(0.125));
        // the area goes before the edge, which the options of a sequence may still hold
        CHECK(write_tiles(file, points, later, {.largest_edge = 0.5, .area = a}) == a);
        CHECK(size(0) == doctest::Approx(0.125));
        // left to itself it would be drawn as large as the step before
        write_tiles(file, points, later, {.largest_edge = 0.5});
        CHECK(size(0) == doctest::Approx(0.25));

        // without a plane there is no tile: zero, rounding, not a number
        value_t const nan = std::numeric_limits<value_t>::quiet_NaN();
        write_tiles(file, {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}},
                    {bivec3d{}, {1e-17, 0, 0}, {nan, 0, 0}, {0, 0, 1}});
        auto const one = read_tiles(file);
        REQUIRE(one.size() == 1);
        CHECK(one[0].center.x == doctest::Approx(3.0));
        // nothing to draw: a file without a tile, no scale, and the next step finds one
        tile_options opt;
        opt.area = write_tiles(file, {{0, 0, 0}}, {bivec3d{}}, opt);
        CHECK(opt.area == 0.0);
        CHECK(read_tiles(file).empty());
        opt.area = write_tiles(file, points, Bs, opt);
        CHECK(opt.area == doctest::Approx(0.25));

        CHECK_THROWS_WITH_AS(write_tiles(file, points, {{0, 0, 1}}),
                             "write_tiles: 2 points for 1 bivectors",
                             std::invalid_argument);
        CHECK_THROWS_AS(write_tiles(file, points, Bs, {.largest_edge = -1.0}),
                        std::invalid_argument);
        CHECK_THROWS_AS(write_tiles(file, points, Bs, {.area = nan}),
                        std::invalid_argument);
        CHECK_THROWS_AS(write_tiles(folder.path / "none" / "t.vtp", points, Bs),
                        std::runtime_error);
    }

    TEST_CASE("write_tiles: the bivectors of a field")
    {
        scratch_folder const folder;
        fs::path const file = folder.path / "tiles.vtp";
        // in space: every second node along x, every node along y, every third along z
        grid_field<bivec3d, 3> B({5, 3, 7}, {0.5, 0.8, 0.3}, {1.0, 2.0, 3.0},
                                 all_bounded);
        B.sample([](vec3d const& r) { return bivec3d(r.x, -r.y, r.z); });
        value_t const a = write_tiles(file, B, {.every = {2, 1, 3}});
        auto const some = read_tiles(file);
        REQUIRE(some.size() == 3 * 3 * 3);
        // axis 0 first; the largest edge is the smallest distance, 0.8 along y
        double top = 0;
        for (std::size_t n = 0; n < some.size(); ++n) {
            vec3d const r(1.0 + 1.0 * value_t(n % 3), 2.0 + 0.8 * value_t(n / 3 % 3),
                          3.0 + 0.9 * value_t(n / 9));
            CHECK(is_close(some[n].center, r));
            CHECK(is_close(some[n].front, bivec3d(a * bivec3d(r.x, -r.y, r.z))));
            top = std::max(top, double(value_t(nrm(some[n].front))));
        }
        CHECK(std::sqrt(top) == doctest::Approx(0.8));

        // in the plane: the pseudoscalar, its tile in the plane, by its sign one way or
        // the other; a periodic axis does not repeat its first tiles
        grid_field<pscalar2d, 2> w({4, 2}, {1.0, 1.0}, {},
                                   {grid_boundary::periodic, grid_boundary::bounded});
        w.sample([](vec2d const& r) { return pscalar2d(r.x - 1.5); });
        write_tiles(file, w);
        auto const flat = read_tiles(file);
        REQUIRE(flat.size() == 8);
        for (std::size_t n = 0; n < flat.size(); ++n) {
            bivec3d const& f = flat[n].front;
            CHECK(std::abs(f.x) + std::abs(f.y) < 1e-14);
            CHECK((f.z > 0.0) == (n % 4 > 1));
            CHECK(std::abs(flat[n].center.z) < 1e-14);
        }

        // of a multivector its grade 2, and a staggered field at the nodes
        grid_field<vec3d, 3> E({4, 4, 4}, {0.5, 0.5, 0.5}, {}, all_bounded);
        E.sample([](vec3d const& r) { return vec3d(-r.y, r.x, 3.0 * r.z); });
        write_tiles(file, nabla(E)); // div 3, curl 2 e12 everywhere
        auto const curl = read_tiles(file);
        REQUIRE(curl.size() == 64);
        for (auto const& t : curl) {
            CHECK(t.magnitude == doctest::Approx(2.0));
            CHECK(is_close(t.front, bivec3d(0, 0, 0.25), 1e-12));
        }
        staggered_field<bivec3d, 3> S({4, 4, 4}, {0.5, 0.5, 0.5}, {}, all_bounded);
        S.sample([](vec3d const& r) { return bivec3d(r.y, 1.0, r.x * r.x); });
        write_tiles(file, S);
        std::string const staggered = content(file);
        write_tiles(file, to_nodes(S));
        CHECK(staggered == content(file));

        CHECK_THROWS_WITH_AS(write_tiles(file, B, {.every = {1, 0, 1}}),
                             "write_tiles: a tile at every 0-th node along axis 1",
                             std::invalid_argument);
    }

    TEST_CASE("write_pvd: the times of a sequence, its files relative to the list")
    {
        scratch_folder const folder;
        fs::create_directories(folder.path / "steps");
        write_pvd(folder.path / "wave.pvd", {{0.0, folder.path / "w 0.vti"},
                                             {0.1, folder.path / "steps" / "w&1.vti"}});
        CHECK(
            content(folder.path / "wave.pvd") ==
            "<?xml version=\"1.0\"?>\n"
            "<VTKFile type=\"Collection\" version=\"1.0\">\n"
            "  <Collection>\n"
            "    <DataSet timestep=\"0\" file=\"w 0.vti\"/>\n"
            "    <DataSet timestep=\"0.10000000000000001\" file=\"steps/w&amp;1.vti\"/>\n"
            "  </Collection>\n"
            "</VTKFile>\n");
    }
}
