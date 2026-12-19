// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_constants.cpp -- the named constants as globals in Lua

#include "ga_lua.hpp"

////////////////////////////////////////////////////////////////////////////////
// make defined constants available as global variables in lua
////////////////////////////////////////////////////////////////////////////////
void register_constants(sol::state& lua)
{
    // TODO: manipulate global lua metatable such that these entries
    //       cannot be modified by the user

    using namespace hd::ga;
    using namespace hd::ga::ega;
    using namespace hd::ga::cga;

    // general constants
    lua["eps"] = eps;                     // this is from ga_value_t.hpp,
                                          // while all else is from ga_usr_consts.hpp
    lua["eps_congruent"] = eps_congruent; // is_congruent's default tolerance

    // 2d constants
    lua["e1_2d"] = e1_2d; // as 2d vector
    lua["e2_2d"] = e2_2d;
    lua["x_dir_2d"] = x_dir_2d;
    lua["y_dir_2d"] = y_dir_2d;
    lua["O_2d"] = O_2d;

    lua["e1_2d_mv"] = e1_2d_mv; // as 2d multivector
    lua["e2_2d_mv"] = e2_2d_mv;

    lua["I_2d"] = I_2d; // as pscalar2d
    lua["e12_2d"] = I_2d;
    lua["I_2d_mv"] = I_2d_mv;     // as 2d multivector
    lua["I_2d_mv_e"] = I_2d_mv_e; // as even-grade 2d multivector

    lua["one_2d"] = one_2d;           // scalar 1
    lua["one_2d_mv"] = one_2d_mv;     // 1 as 2d multivector
    lua["one_2d_mv_e"] = one_2d_mv_e; // 1 as even-grade 2d multivector

    // 3d constants
    lua["e1_3d"] = e1_3d; // as 3d vector
    lua["e2_3d"] = e2_3d;
    lua["e3_3d"] = e3_3d;
    lua["x_dir_3d"] = x_dir_3d;
    lua["y_dir_3d"] = y_dir_3d;
    lua["z_dir_3d"] = z_dir_3d;
    lua["O_3d"] = O_3d;

    lua["e1_3d_mv"] = e1_3d_mv; // as 3d multivector
    lua["e2_3d_mv"] = e2_3d_mv;
    lua["e3_3d_mv"] = e3_3d_mv;

    lua["e23_3d"] = e23_3d; // as 3d bivector
    lua["e31_3d"] = e31_3d;
    lua["e12_3d"] = e12_3d;
    lua["yz_3d"] = yz_3d;
    lua["zx_3d"] = zx_3d;
    lua["xy_3d"] = xy_3d;


    lua["e23_3d_mv"] = e23_3d_mv; // as 3d multivector
    lua["e31_3d_mv"] = e31_3d_mv;
    lua["e12_3d_mv"] = e12_3d_mv;
    lua["e23_3d_mv_e"] = e23_3d_mv_e; // as even-grade 3d multivector
    lua["e31_3d_mv_e"] = e31_3d_mv_e;
    lua["e12_3d_mv_e"] = e12_3d_mv_e;

    lua["I_3d"] = I_3d; // as pscalar3d
    lua["e123_3d"] = e123_3d;
    lua["I_3d_mv"] = I_3d_mv;     // as 3d multivector
    lua["I_3d_mv_u"] = I_3d_mv_u; // as odd-grade 3d multivector

    lua["one_3d"] = one_3d;           // scalar 1
    lua["one_3d_mv"] = one_3d_mv;     // 1 as 3d multivector
    lua["one_3d_mv_e"] = one_3d_mv_e; // 1 as even-grade 3d multivector

    ////////////////////////////////////////////////////////////////////////////////
    // PGA 2dp constants
    ////////////////////////////////////////////////////////////////////////////////
    using namespace hd::ga::pga;

    // 2dp basis vectors
    lua["e1_2dp"] = e1_2dp;
    lua["e2_2dp"] = e2_2dp;
    lua["e3_2dp"] = e3_2dp;
    lua["O_2dp"] = O_2dp;

    // 2dp direction vectors
    lua["x_dir_2dp"] = x_dir_2dp;
    lua["y_dir_2dp"] = y_dir_2dp;

    // 2dp multivector versions
    lua["e1_2dp_mv"] = e1_2dp_mv;
    lua["e2_2dp_mv"] = e2_2dp_mv;
    lua["e3_2dp_mv"] = e3_2dp_mv;

    // 2dp bivectors
    lua["e31_2dp"] = e31_2dp;
    lua["e32_2dp"] = e32_2dp;
    lua["e12_2dp"] = e12_2dp;

    // 2dp axes as bivectors
    lua["x_axis_2dp"] = x_axis_2dp;
    lua["y_axis_2dp"] = y_axis_2dp;
    lua["H_2dp"] = H_2dp;

    // 2dp multivector / even-grade forms of bivectors
    lua["e31_2dp_mv"] = e31_2dp_mv;
    lua["e31_2dp_mv_e"] = e31_2dp_mv_e;
    lua["e32_2dp_mv"] = e32_2dp_mv;
    lua["e32_2dp_mv_e"] = e32_2dp_mv_e;
    lua["e12_2dp_mv"] = e12_2dp_mv;
    lua["e12_2dp_mv_e"] = e12_2dp_mv_e;

    // 2dp pseudoscalar
    lua["I_2dp"] = I_2dp;
    lua["e321_2dp"] = e321_2dp;
    lua["I_2dp_mv"] = I_2dp_mv;
    lua["I_2dp_mv_u"] = I_2dp_mv_u;

    // 2dp scalar one
    lua["one_2dp"] = one_2dp;
    lua["one_2dp_mv"] = one_2dp_mv;
    lua["one_2dp_mv_e"] = one_2dp_mv_e;

    ////////////////////////////////////////////////////////////////////////////////
    // PGA 3dp constants
    ////////////////////////////////////////////////////////////////////////////////

    // 3dp basis vectors
    lua["e1_3dp"] = e1_3dp;
    lua["e2_3dp"] = e2_3dp;
    lua["e3_3dp"] = e3_3dp;
    lua["e4_3dp"] = e4_3dp;
    lua["O_3dp"] = O_3dp;

    // 3dp direction vectors
    lua["x_dir_3dp"] = x_dir_3dp;
    lua["y_dir_3dp"] = y_dir_3dp;
    lua["z_dir_3dp"] = z_dir_3dp;

    // 3dp multivector versions
    lua["e1_3dp_mv"] = e1_3dp_mv;
    lua["e2_3dp_mv"] = e2_3dp_mv;
    lua["e3_3dp_mv"] = e3_3dp_mv;
    lua["e4_3dp_mv"] = e4_3dp_mv;

    // 3dp bivectors
    lua["e41_3dp"] = e41_3dp;
    lua["e42_3dp"] = e42_3dp;
    lua["e43_3dp"] = e43_3dp;
    lua["e23_3dp"] = e23_3dp;
    lua["e31_3dp"] = e31_3dp;
    lua["e12_3dp"] = e12_3dp;

    // 3dp axes as bivectors
    lua["x_axis_3dp"] = x_axis_3dp;
    lua["y_axis_3dp"] = y_axis_3dp;
    lua["z_axis_3dp"] = z_axis_3dp;

    // 3dp trivectors
    lua["e423_3dp"] = e423_3dp;
    lua["e431_3dp"] = e431_3dp;
    lua["e412_3dp"] = e412_3dp;
    lua["e321_3dp"] = e321_3dp;

    // 3dp planes
    lua["yz_3dp"] = yz_3dp;
    lua["zx_3dp"] = zx_3dp;
    lua["xy_3dp"] = xy_3dp;
    lua["H_3dp"] = H_3dp;

    // 3dp pseudoscalar
    lua["I_3dp"] = I_3dp;
    lua["e1234_3dp"] = e1234_3dp;

    // 3dp multivector / even-grade forms of bivectors
    lua["e41_3dp_mv"] = e41_3dp_mv;
    lua["e41_3dp_mv_e"] = e41_3dp_mv_e;
    lua["e42_3dp_mv"] = e42_3dp_mv;
    lua["e42_3dp_mv_e"] = e42_3dp_mv_e;
    lua["e43_3dp_mv"] = e43_3dp_mv;
    lua["e43_3dp_mv_e"] = e43_3dp_mv_e;
    lua["e23_3dp_mv"] = e23_3dp_mv;
    lua["e23_3dp_mv_e"] = e23_3dp_mv_e;
    lua["e31_3dp_mv"] = e31_3dp_mv;
    lua["e31_3dp_mv_e"] = e31_3dp_mv_e;
    lua["e12_3dp_mv"] = e12_3dp_mv;
    lua["e12_3dp_mv_e"] = e12_3dp_mv_e;

    // 3dp multivector forms of trivectors
    lua["e423_3dp_mv"] = e423_3dp_mv;
    lua["e431_3dp_mv"] = e431_3dp_mv;
    lua["e412_3dp_mv"] = e412_3dp_mv;
    lua["e321_3dp_mv"] = e321_3dp_mv;

    // 3dp pseudoscalar multivector forms
    lua["I_3dp_mv"] = I_3dp_mv;
    lua["I_3dp_mv_e"] = I_3dp_mv_e;

    // 3dp scalar one
    lua["one_3dp"] = one_3dp;
    lua["one_3dp_mv"] = one_3dp_mv;
    lua["one_3dp_mv_e"] = one_3dp_mv_e;

    ////////////////////////////////////////////////////////////////////////////////
    // STA constants (G(1,3,0))
    ////////////////////////////////////////////////////////////////////////////////
    using namespace hd::ga::sta;

    // STA basis vectors (g1..g4 spacelike/timelike)
    lua["g1_4ds"] = g1_4ds;
    lua["g2_4ds"] = g2_4ds;
    lua["g3_4ds"] = g3_4ds;
    lua["g4_4ds"] = g4_4ds;

    // STA basis vectors as multivectors
    lua["g1_4ds_mv"] = g1_4ds_mv;
    lua["g2_4ds_mv"] = g2_4ds_mv;
    lua["g3_4ds_mv"] = g3_4ds_mv;
    lua["g4_4ds_mv"] = g4_4ds_mv;

    // STA direction vectors
    lua["x_dir_4ds"] = x_dir_4ds;
    lua["y_dir_4ds"] = y_dir_4ds;
    lua["z_dir_4ds"] = z_dir_4ds;
    lua["t_dir_4ds"] = t_dir_4ds;

    // STA bivectors
    lua["g14_4ds"] = g14_4ds;
    lua["g24_4ds"] = g24_4ds;
    lua["g34_4ds"] = g34_4ds;
    lua["g23_4ds"] = g23_4ds;
    lua["g31_4ds"] = g31_4ds;
    lua["g12_4ds"] = g12_4ds;

    // STA bivectors as multivectors
    lua["g14_4ds_mv"] = g14_4ds_mv;
    lua["g24_4ds_mv"] = g24_4ds_mv;
    lua["g34_4ds_mv"] = g34_4ds_mv;
    lua["g23_4ds_mv"] = g23_4ds_mv;
    lua["g31_4ds_mv"] = g31_4ds_mv;
    lua["g12_4ds_mv"] = g12_4ds_mv;

    // STA bivectors as even-grade multivectors
    lua["g14_4ds_mv_e"] = g14_4ds_mv_e;
    lua["g24_4ds_mv_e"] = g24_4ds_mv_e;
    lua["g34_4ds_mv_e"] = g34_4ds_mv_e;
    lua["g23_4ds_mv_e"] = g23_4ds_mv_e;
    lua["g31_4ds_mv_e"] = g31_4ds_mv_e;
    lua["g12_4ds_mv_e"] = g12_4ds_mv_e;

    // STA trivectors
    lua["g234_4ds"] = g234_4ds;
    lua["g314_4ds"] = g314_4ds;
    lua["g124_4ds"] = g124_4ds;
    lua["g123_4ds"] = g123_4ds;

    // STA trivectors as multivectors
    lua["g234_4ds_mv"] = g234_4ds_mv;
    lua["g314_4ds_mv"] = g314_4ds_mv;
    lua["g124_4ds_mv"] = g124_4ds_mv;
    lua["g123_4ds_mv"] = g123_4ds_mv;

    // STA pseudoscalar
    lua["I_4ds"] = I_4ds;
    lua["g1234_4ds"] = g1234_4ds;
    lua["I_4ds_mv"] = I_4ds_mv;
    lua["I_4ds_mv_e"] = I_4ds_mv_e;

    // STA scalar one
    lua["one_4ds"] = one_4ds;
    lua["one_4ds_mv"] = one_4ds_mv;
    lua["one_4ds_mv_e"] = one_4ds_mv_e;

    // cga2dc constants
    lua["e1_2dc"] = e1_2dc;
    lua["e2_2dc"] = e2_2dc;
    lua["e3_2dc"] = e3_2dc;
    lua["e4_2dc"] = e4_2dc;
    lua["e1_2dc_mv"] = e1_2dc_mv;
    lua["e2_2dc_mv"] = e2_2dc_mv;
    lua["e3_2dc_mv"] = e3_2dc_mv;
    lua["e4_2dc_mv"] = e4_2dc_mv;
    lua["e31_2dc"] = e31_2dc;
    lua["e32_2dc"] = e32_2dc;
    lua["e12_2dc"] = e12_2dc;
    lua["e14_2dc"] = e14_2dc;
    lua["e24_2dc"] = e24_2dc;
    lua["e34_2dc"] = e34_2dc;
    lua["e31_2dc_mv"] = e31_2dc_mv;
    lua["e32_2dc_mv"] = e32_2dc_mv;
    lua["e12_2dc_mv"] = e12_2dc_mv;
    lua["e14_2dc_mv"] = e14_2dc_mv;
    lua["e24_2dc_mv"] = e24_2dc_mv;
    lua["e34_2dc_mv"] = e34_2dc_mv;
    lua["e31_2dc_mv_e"] = e31_2dc_mv_e;
    lua["e32_2dc_mv_e"] = e32_2dc_mv_e;
    lua["e12_2dc_mv_e"] = e12_2dc_mv_e;
    lua["e14_2dc_mv_e"] = e14_2dc_mv_e;
    lua["e24_2dc_mv_e"] = e24_2dc_mv_e;
    lua["e34_2dc_mv_e"] = e34_2dc_mv_e;
    lua["e314_2dc"] = e314_2dc;
    lua["e324_2dc"] = e324_2dc;
    lua["e124_2dc"] = e124_2dc;
    lua["e321_2dc"] = e321_2dc;
    lua["e314_2dc_mv"] = e314_2dc_mv;
    lua["e324_2dc_mv"] = e324_2dc_mv;
    lua["e124_2dc_mv"] = e124_2dc_mv;
    lua["e321_2dc_mv"] = e321_2dc_mv;
    lua["e314_2dc_mv_u"] = e314_2dc_mv_u;
    lua["e324_2dc_mv_u"] = e324_2dc_mv_u;
    lua["e124_2dc_mv_u"] = e124_2dc_mv_u;
    lua["e321_2dc_mv_u"] = e321_2dc_mv_u;
    lua["one_2dc"] = one_2dc;
    lua["one_2dc_mv"] = one_2dc_mv;
    lua["one_2dc_mv_e"] = one_2dc_mv_e;
    lua["e1234_2dc"] = e1234_2dc;
    lua["I_2dc"] = I_2dc;
    lua["I_2dc_mv"] = I_2dc_mv;
    lua["I_2dc_mv_e"] = I_2dc_mv_e;

    // cga3dc constants
    lua["e1_3dc"] = e1_3dc;
    lua["e2_3dc"] = e2_3dc;
    lua["e3_3dc"] = e3_3dc;
    lua["e4_3dc"] = e4_3dc;
    lua["e5_3dc"] = e5_3dc;
    lua["e_plus_3dc"] = e_plus_3dc; // the orthonormal pair of the null basis
    lua["e_minus_3dc"] = e_minus_3dc;
    lua["e1_3dc_mv"] = e1_3dc_mv;
    lua["e2_3dc_mv"] = e2_3dc_mv;
    lua["e3_3dc_mv"] = e3_3dc_mv;
    lua["e4_3dc_mv"] = e4_3dc_mv;
    lua["e5_3dc_mv"] = e5_3dc_mv;
    lua["e41_3dc"] = e41_3dc;
    lua["e42_3dc"] = e42_3dc;
    lua["e43_3dc"] = e43_3dc;
    lua["e23_3dc"] = e23_3dc;
    lua["e31_3dc"] = e31_3dc;
    lua["e12_3dc"] = e12_3dc;
    lua["e15_3dc"] = e15_3dc;
    lua["e25_3dc"] = e25_3dc;
    lua["e35_3dc"] = e35_3dc;
    lua["e45_3dc"] = e45_3dc;
    lua["e41_3dc_mv"] = e41_3dc_mv;
    lua["e42_3dc_mv"] = e42_3dc_mv;
    lua["e43_3dc_mv"] = e43_3dc_mv;
    lua["e23_3dc_mv"] = e23_3dc_mv;
    lua["e31_3dc_mv"] = e31_3dc_mv;
    lua["e12_3dc_mv"] = e12_3dc_mv;
    lua["e15_3dc_mv"] = e15_3dc_mv;
    lua["e25_3dc_mv"] = e25_3dc_mv;
    lua["e35_3dc_mv"] = e35_3dc_mv;
    lua["e45_3dc_mv"] = e45_3dc_mv;
    lua["e41_3dc_mv_e"] = e41_3dc_mv_e;
    lua["e42_3dc_mv_e"] = e42_3dc_mv_e;
    lua["e43_3dc_mv_e"] = e43_3dc_mv_e;
    lua["e23_3dc_mv_e"] = e23_3dc_mv_e;
    lua["e31_3dc_mv_e"] = e31_3dc_mv_e;
    lua["e12_3dc_mv_e"] = e12_3dc_mv_e;
    lua["e15_3dc_mv_e"] = e15_3dc_mv_e;
    lua["e25_3dc_mv_e"] = e25_3dc_mv_e;
    lua["e35_3dc_mv_e"] = e35_3dc_mv_e;
    lua["e45_3dc_mv_e"] = e45_3dc_mv_e;
    lua["e415_3dc"] = e415_3dc;
    lua["e425_3dc"] = e425_3dc;
    lua["e435_3dc"] = e435_3dc;
    lua["e235_3dc"] = e235_3dc;
    lua["e315_3dc"] = e315_3dc;
    lua["e125_3dc"] = e125_3dc;
    lua["e423_3dc"] = e423_3dc;
    lua["e431_3dc"] = e431_3dc;
    lua["e412_3dc"] = e412_3dc;
    lua["e321_3dc"] = e321_3dc;
    lua["e415_3dc_mv"] = e415_3dc_mv;
    lua["e425_3dc_mv"] = e425_3dc_mv;
    lua["e435_3dc_mv"] = e435_3dc_mv;
    lua["e235_3dc_mv"] = e235_3dc_mv;
    lua["e315_3dc_mv"] = e315_3dc_mv;
    lua["e125_3dc_mv"] = e125_3dc_mv;
    lua["e423_3dc_mv"] = e423_3dc_mv;
    lua["e431_3dc_mv"] = e431_3dc_mv;
    lua["e412_3dc_mv"] = e412_3dc_mv;
    lua["e321_3dc_mv"] = e321_3dc_mv;
    lua["e415_3dc_mv_u"] = e415_3dc_mv_u;
    lua["e425_3dc_mv_u"] = e425_3dc_mv_u;
    lua["e435_3dc_mv_u"] = e435_3dc_mv_u;
    lua["e235_3dc_mv_u"] = e235_3dc_mv_u;
    lua["e315_3dc_mv_u"] = e315_3dc_mv_u;
    lua["e125_3dc_mv_u"] = e125_3dc_mv_u;
    lua["e423_3dc_mv_u"] = e423_3dc_mv_u;
    lua["e431_3dc_mv_u"] = e431_3dc_mv_u;
    lua["e412_3dc_mv_u"] = e412_3dc_mv_u;
    lua["e321_3dc_mv_u"] = e321_3dc_mv_u;
    lua["e4235_3dc"] = e4235_3dc;
    lua["e4315_3dc"] = e4315_3dc;
    lua["e4125_3dc"] = e4125_3dc;
    lua["e3215_3dc"] = e3215_3dc;
    lua["e1234_3dc"] = e1234_3dc;
    lua["e4235_3dc_mv"] = e4235_3dc_mv;
    lua["e4315_3dc_mv"] = e4315_3dc_mv;
    lua["e4125_3dc_mv"] = e4125_3dc_mv;
    lua["e3215_3dc_mv"] = e3215_3dc_mv;
    lua["e1234_3dc_mv"] = e1234_3dc_mv;
    lua["e4235_3dc_mv_e"] = e4235_3dc_mv_e;
    lua["e4315_3dc_mv_e"] = e4315_3dc_mv_e;
    lua["e4125_3dc_mv_e"] = e4125_3dc_mv_e;
    lua["e3215_3dc_mv_e"] = e3215_3dc_mv_e;
    lua["e1234_3dc_mv_e"] = e1234_3dc_mv_e;
    lua["one_3dc"] = one_3dc;
    lua["one_3dc_mv"] = one_3dc_mv;
    lua["one_3dc_mv_e"] = one_3dc_mv_e;
    lua["e12345_3dc"] = e12345_3dc;
    lua["I_3dc"] = I_3dc;
    lua["I_3dc_mv"] = I_3dc_mv;
    lua["I_3dc_mv_u"] = I_3dc_mv_u;
}
