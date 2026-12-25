#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>    // std::array (the rows)
#include <concepts> // std::floating_point
#include <cstddef>  // size_t
#include <mdspan>   // std::mdspan
#include <type_traits>

/////////////////////////////////////////////////////////////////////////////////////////
// A matrix that lies in foreign memory, read through a std::mdspan: the input of the
// overloads of get_rotor_from_matrix(), polar_decomposition() (ega2d, ega3d) and
// get_motor_from_matrix() (pga2dp, pga3dp) that take a view.
//
// The view says where the entry [i, j], row i and column j, lies: std::layout_right is
// a matrix stored by rows (C, NumPy's default), std::layout_left one stored by columns
// (Eigen's and Fortran's default), std::layout_stride one with gaps, such as a block of a
// larger matrix:
//
//     double const* a = ...;                             // 9 values, by columns
//     auto const R = get_rotor_from_matrix(
//         std::mdspan<double const, std::extents<int, 3, 3>, std::layout_left>(a));
//
// Both extents are part of the view's type, as above: the size decides the algebra (2 x 2
// is a turn in the plane, 3 x 3 one in space), so a view of dynamic extents, which
// std::mdspan(a, 3, 3) makes, is not accepted. The entries' type, float or double, is the
// result's. The default tolerances are those of value_t: a float matrix read in a program
// whose value_t is double needs a `tol` of its own precision, 1e-6 say.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// a view of ROWS x COLS floating-point values, its size known to the compiler
template <typename E, typename Extents, size_t ROWS, size_t COLS>
concept matrix_view =
    std::floating_point<std::remove_cv_t<E>> && (Extents::rank() == 2) &&
    (Extents::static_extent(0) == ROWS) && (Extents::static_extent(1) == COLS);

// a matrix_view's matrix as the array of rows the library's matrix functions take
template <typename E, typename Extents, typename Layout, typename Accessor>
constexpr auto matrix_rows(std::mdspan<E, Extents, Layout, Accessor> const& m)
{
    using T = std::remove_cv_t<E>;
    std::array<std::array<T, Extents::static_extent(1)>, Extents::static_extent(0)>
        rows{};
    for (size_t i = 0; i < rows.size(); ++i)
        for (size_t j = 0; j < rows[i].size(); ++j)
            rows[i][j] = static_cast<T>(m[i, j]);
    return rows;
}

} // namespace hd::ga::detail
