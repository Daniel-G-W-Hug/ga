// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <mdspan>
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// One matrix laid out in memory in every way another library may hand it over, for the
// overloads that take a std::mdspan (ga/detail/ga_matrix_view.hpp)
/////////////////////////////////////////////////////////////////////////////////////////

namespace matrix_views {

template <size_t N> using square = std::extents<int, N, N>;

// Calls f(view) for eight views of m and returns their number: by rows, by columns, and
// as a block inside a larger matrix stored by rows or by columns, each with constant and
// with mutable entries. Everything around the block is NaN, so an entry read from the
// wrong place shows in the result.
template <typename T, size_t N, typename F>
int for_each(std::array<std::array<T, N>, N> const& m, F&& f)
{
    constexpr size_t W = N + 2; // the larger matrix; the block starts at [1, 1]
    T const nan = std::numeric_limits<T>::quiet_NaN();
    std::vector<T> rows(N * N), cols(N * N), in_rows(W * W, nan), in_cols(W * W, nan);
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            rows[i * N + j] = m[i][j];
            cols[j * N + i] = m[i][j];
            in_rows[(i + 1) * W + (j + 1)] = m[i][j];
            in_cols[(j + 1) * W + (i + 1)] = m[i][j];
        }
    }
    using ext = square<N>;
    using strided = std::layout_stride::mapping<ext>;
    int const w = static_cast<int>(W);
    strided const by_rows(ext{}, std::array<int, 2>{w, 1});
    strided const by_cols(ext{}, std::array<int, 2>{1, w});
    size_t const first = W + 1;

    f(std::mdspan<T const, ext>(rows.data()));
    f(std::mdspan<T, ext>(rows.data()));
    f(std::mdspan<T const, ext, std::layout_left>(cols.data()));
    f(std::mdspan<T, ext, std::layout_left>(cols.data()));
    f(std::mdspan<T const, ext, std::layout_stride>(in_rows.data() + first, by_rows));
    f(std::mdspan<T, ext, std::layout_stride>(in_rows.data() + first, by_rows));
    f(std::mdspan<T const, ext, std::layout_stride>(in_cols.data() + first, by_cols));
    f(std::mdspan<T, ext, std::layout_stride>(in_cols.data() + first, by_cols));
    return 8;
}

} // namespace matrix_views
