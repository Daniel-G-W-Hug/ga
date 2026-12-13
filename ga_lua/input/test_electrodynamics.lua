-- test_electrodynamics.lua - the electrodynamics of ga_usr_electrodynamics.hpp
--
-- These verify the BINDING: the C++ suite pins the mathematics (ga_sta_test, "the
-- Faraday bivector -- E/B convention pinned by the force law" and "electrodynamics in SI
-- units"). What can only go wrong at this layer is the overload selection -- three
-- forces under one name, the speed of light with and without its default. References
-- are written out here.

print("=======================================================")
print("Testing electrodynamics (ga_usr_electrodynamics.hpp)")
print("=======================================================")

local function rel(a, b) return math.abs(a - b) / math.abs(b) end
local c = 299792458.0

print("\n1. the speed of light, and the field bivector in natural units")
assert(speed_of_light == c, "speed_of_light")
local F1 = faraday_bivector(vec3d.new(0.3, -1.2, 0.8), vec3d.new(1.1, 0.4, -0.6), 1.0)
assert(F1.vx == 0.3 and F1.vy == -1.2 and F1.vz == 0.8, "faraday_bivector: E on g_k4")
assert(F1.mx == -1.1 and F1.my == -0.4 and F1.mz == 0.6, "faraday_bivector: -b on g_jk")
print("  F = " .. tostring(F1))
local E1, b1 = electric_field(F1, 1.0), magnetic_field(F1)
assert(E1.x == 0.3 and E1.y == -1.2 and E1.z == 0.8, "electric_field inverts")
assert(b1.x == 1.1 and b1.y == 0.4 and b1.z == -0.6, "magnetic_field inverts")

print("\n2. SI by default: E / c on g_k4, the four-velocity gamma (c g4 + v)")
local F = faraday_bivector(vec3d.new(3.0e7, -1.2e8, 8.0e7), vec3d.new(1.1, 0.4, -0.6))
assert(rel(F.vy, -1.2e8 / c) < 1e-15, "faraday_bivector: the SI default")
assert(rel(electric_field(F).y, -1.2e8) < 1e-15, "electric_field: the SI default")
local v = vec3d.new(0.2 * c, -0.35 * c, 0.1 * c)
local u = four_velocity(v)
local g = 1.0 / math.sqrt(1.0 - (0.04 + 0.1225 + 0.01))
assert(rel(u.w, g * c) < 1e-15 and rel(u.x, g * 0.2 * c) < 1e-15, "four_velocity")
local ok = pcall(four_velocity, vec3d.new(c, 0.0, 0.0))
assert(not ok, "four_velocity refuses |v| >= c")

print("\n3. lorentz_force: the relativistic overload beside the two magnetostatic ones")
local q = 2.0e-6
local K = lorentz_force(F, u, q)
-- the classical x component, gamma q (E_x + (v x b)_x)
local vxb_x = (-0.35 * c) * (-0.6) - (0.1 * c) * 0.4
assert(rel(K.x, g * q * (3.0e7 + vxb_x)) < 1e-12, "lorentz_force, STA")
local f3 = lorentz_force(vec3d.new(0.0, 0.0, 2.0), vec3d.new(1.5, 0.0, 0.0))
-- I dl x b: x x z = -y
assert(math.abs(f3.y + 3.0) < 1e-15, "lorentz_force, the 3D current element")
local f2 = lorentz_force(vec2d.new(0.0, 2.0), pscalar2d.new(1.5))
-- I_z e3 x b: a current along +z in a field along +y is pushed along -x
assert(math.abs(f2.x + 3.0) < 1e-15, "lorentz_force, the 2D line current")
print("  K = " .. tostring(K))

print("\n4. the rotor rate (q / 2m) F R, at R = 1: (q / 2m) F")
-- (Lua binds no geometric product between these two types, so the reference is the
-- identity rotor, whose product with F is F itself)
local one = mvec4ds_e.new(1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
local dR = lorentz_rotor_rate(F1, one, 2.0, 3.0)
local h = 2.0 / (2.0 * 3.0)
assert(math.abs(dR.c0) < 1e-15 and math.abs(dR.c7) < 1e-15, "lorentz_rotor_rate: grades")
assert(math.abs(dR.c1 - h * F1.vx) < 1e-15 and math.abs(dR.c4 - h * F1.mx) < 1e-15,
       "lorentz_rotor_rate: (q / 2m) F")

print("\nelectrodynamics: all checks passed")
