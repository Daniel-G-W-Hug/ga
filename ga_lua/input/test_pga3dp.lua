-- test_pga3dp.lua - Comprehensive PGA 3DP testing module
-- Tests all Projective Geometric Algebra 3DP (3D + 1 projective) functionality

print("=======================================================")
print("Testing PGA 3DP (Projective Geometric Algebra 3D+1P)")
print("=======================================================")

-- Test precision constant
local eps = eps or 1e-12

-- Test scalar3dp basic operations
print("\n1. Testing scalar3dp basic operations:")
print("-------------------------------------")

local s0 = scalar3dp.new()
local s1 = scalar3dp.new(7.0)
local s2 = scalar3dp.new(2.0)
print("s0:", s0, "empty ctor")
print("s1:", s1, "component ctor")
print("s2:", s2, "component ctor")
print("s1 + s2:", s1 + s2, "addition")
print("s1 * 3:", s1 * 3.0, "scalar multiplication")

-- Test vec3dp basic operations
print("\n2. Testing vec3dp basic operations:")
print("----------------------------------")

local v0 = vec3dp.new()
local v1 = vec3dp.new(1, 2, 3, 0) -- direction vector (w=0)
local v2 = vec3dp.new(3, 4, 5, 1) -- point (w=1)
local v3 = vec3dp.new(-v2)
local v4 = vec3dp.new(4, 6, 8, 1) -- v1 + v2

print("v0:", v0, "empty ctor")
print("v1:", v1, "direction vector (w=0)")
print("v2:", v2, "point (w=1)")
print("v3:", v3, "vector ctor v3 = -v2", "unary minus")
print("v4:", v4, "component ctor")

assert(v4 == v1 + v2)
assert(v1 == v4 - v2)
if v4 == v1 + v2 and v1 == v4 - v2 then
	print("v4 == v1 + v2", "comparison, addition and subtraction")
end

local v5 = 3 * v4
assert(3 * v4 == v4 * 3)
assert(v5 / 3 == v4)
print("3 * v4:", 3 * v4, "scalar multiplication")
print("v5 / 3:", v5 / 3, "scalar division")

-- Test vec3dp geometric operations
print("\n3. Testing vec3dp geometric operations:")
print("--------------------------------------")

print("pga.dot(v1, v2):", pga.dot(v1, v2), "dot product")
print("pga.bulk_nrm_sq(v2): ", pga.bulk_nrm_sq(v2), "squared bulk norm")
print("pga.bulk_nrm(v2): ", pga.bulk_nrm(v2), "bulk norm")
print("pga.weight_nrm(v2): ", pga.weight_nrm(v2), "weight norm")
print("pga.geom_nrm(v2): ", pga.geom_nrm(v2), "geometric norm")

print("pga.wdg(v1,v2):", pga.wdg(v1, v2), "the wedge product creates a line")

-- Test unitization (PGA specific)
print("\n4. Testing unitization (PGA specific):")
print("--------------------------------------")

local v_pt = vec3dp.new(3, 4, 5, 1) -- point vector (can be unitized)
print("point vector v_pt =", v_pt)
print("pga.unitize(v_pt) =", pga.unitize(v_pt))

-- Test bivec3dp operations
print("\n5. Testing bivec3dp operations:")
print("-------------------------------")

local b0 = bivec3dp.new()
local b1 = bivec3dp.new(1, 0, 0, 2, 3, 4) -- line
local b2 = bivec3dp.new(0, 0, 1, 0, 0, 0) -- z-axis line
local line = bivec3dp.new(1, 0, 0, 0, 0, 1) -- 3d line

print("b0:", b0, "empty ctor")
print("b1:", b1, "line")
print("b2:", b2, "z-axis line")
print("line:", line, "3d line")

print("pga.unitize(line) =", pga.unitize(line))

-- Test bivector norms
print("pga.bulk_nrm_sq(line): ", pga.bulk_nrm_sq(line), "squared bulk norm")
print("pga.bulk_nrm(line): ", pga.bulk_nrm(line), "bulk norm")
print("pga.weight_nrm_sq(line): ", pga.weight_nrm_sq(line), "squared weight norm")
print("pga.weight_nrm(line): ", pga.weight_nrm(line), "weight norm")
print("pga.geom_nrm_sq(line): ", pga.geom_nrm_sq(line), "squared geometric norm")
print("pga.geom_nrm(line): ", pga.geom_nrm(line), "geometric norm")

-- Test trivec3dp operations
print("\n6. Testing trivec3dp operations:")
print("-------------------------------")

local tv0 = trivec3dp.new()
local tv1 = trivec3dp.new(1, 2, 3, 4) -- plane
local tv2 = trivec3dp.new(0, 0, 1, 0) -- xy-plane (z = 0)

print("tv0:", tv0, "empty ctor")
print("tv1:", tv1, "plane")
print("tv2:", tv2, "xy-plane")

print("pga.unitize(tv1) =", pga.unitize(tv1))

-- Test trivector norms
print("pga.bulk_nrm_sq(tv1): ", pga.bulk_nrm_sq(tv1), "squared bulk norm")
print("pga.bulk_nrm(tv1): ", pga.bulk_nrm(tv1), "bulk norm")
print("pga.weight_nrm_sq(tv1): ", pga.weight_nrm_sq(tv1), "squared weight norm")
print("pga.weight_nrm(tv1): ", pga.weight_nrm(tv1), "weight norm")
print("pga.geom_nrm_sq(tv1): ", pga.geom_nrm_sq(tv1), "squared geometric norm")
print("pga.geom_nrm(tv1): ", pga.geom_nrm(tv1), "geometric norm")

-- Test pscalar3dp
print("\n7. Testing pscalar3dp:")
print("---------------------")

local ps1 = pscalar3dp.new()
local ps2 = pscalar3dp.new(1.0)
print("ps1:", ps1)
print("ps2:", ps2)

-- Test dualnum3dp
print("\n8. Testing dualnum3dp:")
print("---------------------")

-- Test basic constructors
local dn1 = dualnum3dp.new(2.0, 1.5)
local dn2 = dualnum3dp.new(4.0, 3.0)
print("dn1:", dn1, "dual number (from two components)")
print("dn2:", dn2, "dual number (from two components)")
print("dn1 + dn2:", dn1 + dn2, "addition")
print("dn1 * 2:", dn1 * 2.0, "scalar multiplication")
print("pga.unitize(dn2) =", pga.unitize(dn2))

-- Test constructors from scalar and pseudoscalar
local s_dn = scalar3dp.new(5.0)
local ps_dn = pscalar3dp.new(7.0)
local dn3 = dualnum3dp.new(s_dn, ps_dn)
print("dn3 from scalar+pseudoscalar:", dn3)

-- Test grade extraction
print("pga.gr0(dn3) =", pga.gr0(dn3), "(scalar component)")
print("pga.gr4(dn3) =", pga.gr4(dn3), "(pseudoscalar component)")

-- Test operations with scalar and pseudoscalar
local dn4 = dn1 + s_dn
print("dn1 + scalar =", dn4)
local dn5 = dn1 + ps_dn
print("dn1 + pseudoscalar =", dn5)
local dn6 = dn1 - s_dn
print("dn1 - scalar =", dn6)
local dn7 = dn1 - ps_dn
print("dn1 - pseudoscalar =", dn7)

-- Test PGA 3DP constants
print("\n9. Testing PGA 3DP constants:")
print("-----------------------------")

print("e1_3dp =", e1_3dp)
print("e2_3dp =", e2_3dp)
print("e3_3dp =", e3_3dp)
print("e4_3dp =", e4_3dp)
print("O_3dp =", O_3dp)
print("H_3dp =", H_3dp)
print("x_axis_3dp =", x_axis_3dp)
print("xy_3dp =", xy_3dp)
print("I_3dp =", I_3dp)

-- Test wedge products with constants
print("\n10. Testing wedge products with constants:")
print("-----------------------------------------")

print("e1_3dp ^ e2_3dp =", e1_3dp ^ e2_3dp)
print("e1_3dp ^ e3_3dp =", e1_3dp ^ e3_3dp)
print("e1_3dp ^ e4_3dp =", e1_3dp ^ e4_3dp)
print("e2_3dp ^ e3_3dp =", e2_3dp ^ e3_3dp)

-- Test PGA dual operations
print("\n11. Testing PGA dual operations:")
print("-------------------------------")

local s = scalar3dp.new(2.0)
local v = vec3dp.new(1, 2, 3, 4)
local b = bivec3dp.new(3, 4, 5, 6, 7, 8)
local t = trivec3dp.new(1, 2, 3, 4)
local ps = pscalar3dp.new(1.0)

print("scalar s =", s)
print("pga.l_bulk_dual(s) =", pga.l_bulk_dual(s))
print("pga.l_weight_dual(s) =", pga.l_weight_dual(s))
print("pga.r_bulk_dual(s) =", pga.r_bulk_dual(s))
print("pga.r_weight_dual(s) =", pga.r_weight_dual(s))

print("vector v =", v)
print("pga.l_bulk_dual(v) =", pga.l_bulk_dual(v))
print("pga.l_weight_dual(v) =", pga.l_weight_dual(v))
print("pga.r_bulk_dual(v) =", pga.r_bulk_dual(v))
print("pga.r_weight_dual(v) =", pga.r_weight_dual(v))

print("bivector b =", b)
print("pga.l_bulk_dual(b) =", pga.l_bulk_dual(b))
print("pga.l_weight_dual(b) =", pga.l_weight_dual(b))
print("pga.r_bulk_dual(b) =", pga.r_bulk_dual(b))
print("pga.r_weight_dual(b) =", pga.r_weight_dual(b))

print("trivector t =", t)
print("pga.l_bulk_dual(t) =", pga.l_bulk_dual(t))
print("pga.l_weight_dual(t) =", pga.l_weight_dual(t))
print("pga.r_bulk_dual(t) =", pga.r_bulk_dual(t))
print("pga.r_weight_dual(t) =", pga.r_weight_dual(t))

print("pseudoscalar ps =", ps)
print("pga.l_bulk_dual(ps) =", pga.l_bulk_dual(ps))
print("pga.l_weight_dual(ps) =", pga.l_weight_dual(ps))
print("pga.r_bulk_dual(ps) =", pga.r_bulk_dual(ps))
print("pga.r_weight_dual(ps) =", pga.r_weight_dual(ps))

-- Test complement operations
print("\n12. Testing complement operations:")
print("---------------------------------")

print("pga.l_cmpl(s) =", pga.l_cmpl(s))
print("pga.r_cmpl(s) =", pga.r_cmpl(s))
print("pga.l_cmpl(v) =", pga.l_cmpl(v))
print("pga.r_cmpl(v) =", pga.r_cmpl(v))
print("pga.l_cmpl(b) =", pga.l_cmpl(b))
print("pga.r_cmpl(b) =", pga.r_cmpl(b))
print("pga.l_cmpl(t) =", pga.l_cmpl(t))
print("pga.r_cmpl(t) =", pga.r_cmpl(t))
print("pga.l_cmpl(ps) =", pga.l_cmpl(ps))
print("pga.r_cmpl(ps) =", pga.r_cmpl(ps))

-- Test complement identities
print("pga.l_cmpl(pga.r_cmpl(v)) =", pga.l_cmpl(pga.r_cmpl(v)))
print("pga.r_cmpl(pga.l_cmpl(v)) =", pga.r_cmpl(pga.l_cmpl(v)))
print("original v =", v)

-- Test angle operations
print("\n13. Testing angle operations:")
print("-----------------------------")

local v1_dir = vec3dp.new(1, 0, 0, 0) -- x direction
local v2_dir = vec3dp.new(0, 1, 0, 0) -- y direction
print("direction v1 =", v1_dir)
print("direction v2 =", v2_dir)
print("angle between v1 and v2 =", pga.angle(v1_dir, v2_dir), "radians")
print("angle in degrees =", rad2deg(pga.angle(v1_dir, v2_dir)), "degrees")

-- Test bivector angles
local b1 = bivec3dp.new(1, 0, 0, 0, 0, 1)
local b2 = bivec3dp.new(0, 1, 0, 0, 1, 0)
print("angle between bivectors =", pga.angle(b1, b2), "radians")

-- Test trivector angles
local t1 = trivec3dp.new(1, 0, 0, 1)
local t2 = trivec3dp.new(0, 1, 0, 1)
print("angle between trivectors =", pga.angle(t1, t2), "radians")

-- Test support operations
print("\n14. Testing support operations:")
print("------------------------------")

local line3d = bivec3dp.new(1, 0, 0, 0, 0, 1) -- 3d line
print("line =", line3d)
local support_pt = pga.sup(line3d)
print("support point for 3D line =", support_pt)

-- a plane from its normal and a point (default: the origin), and the normal back
local z2 = pga.plane_from_normal(vec3dp.new(0, 0, 3, 0), vec3dp.new(0, 0, 2, 1))
print("pga.plane_from_normal: z = 2 with the normal e3 =", z2)
assert(z2 == trivec3dp.new(0, 0, 1, -2))
assert(pga.normal_from_plane(z2) == vec3dp.new(0, 0, 1, 0))
assert(pga.sup(z2) == vec3dp.new(0, 0, 2, 1))
assert(pga.plane_from_normal(vec3dp.new(0, 0, 1, 0)) == trivec3dp.new(0, 0, 1, 0))
-- Euclidean arguments, alone and beside a projective one
assert(pga.plane_from_normal(vec3d.new(0, 0, 3), vec3d.new(0, 0, 2)) == z2)
assert(pga.plane_from_normal(vector3d.new(0, 0, 3), point3d.new(0, 0, 2)) == z2)
assert(pga.plane_from_normal(vec3dp.new(0, 0, 3, 0), point3d.new(0, 0, 2)) == z2)
assert(pga.plane_from_normal(vector3d.new(0, 0, 3), vec3dp.new(0, 0, 2, 1)) == z2)
assert(pga.plane_from_normal(vector3d.new(0, 0, 1)) == trivec3dp.new(0, 0, 1, 0))
assert(not pcall(pga.plane_from_normal, vec3dp.new(0, 0, 2, 1), vec3dp.new(0, 0, 1, 0)))

-- Test multivector operations
print("\n15. Testing multivector operations:")
print("----------------------------------")

-- Test mvec3dp_e (even multivector)
local mve1 = mvec3dp_e.new(1, 2, 3, 4, 5, 6, 7, 8) -- scalar, bivec, pscalar
print("mvec3dp_e mve1 =", mve1)
print("pga.gr0(mve1) =", pga.gr0(mve1))
print("pga.gr2(mve1) =", pga.gr2(mve1))
print("pga.gr4(mve1) =", pga.gr4(mve1))
print("pga.rev(mve1) =", pga.rev(mve1))
print("pga.conj(mve1) =", pga.conj(mve1))
print("pga.l_cmpl(mve1) =", pga.l_cmpl(mve1))
print("pga.r_cmpl(mve1) =", pga.r_cmpl(mve1))

-- Test mvec3dp_u (odd multivector)
local mvu1 = mvec3dp_u.new(9, 10, 11, 12, 13, 14, 15, 16) -- vec, trivec
print("mvec3dp_u mvu1 =", mvu1)
print("pga.gr1(mvu1) =", pga.gr1(mvu1))
print("pga.gr3(mvu1) =", pga.gr3(mvu1))
print("pga.rev(mvu1) =", pga.rev(mvu1))
print("pga.conj(mvu1) =", pga.conj(mvu1))
print("pga.l_cmpl(mvu1) =", pga.l_cmpl(mvu1))
print("pga.r_cmpl(mvu1) =", pga.r_cmpl(mvu1))

-- Test mvec3dp (full multivector)
local mv1 = mvec3dp.new(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16) -- all 16 components
print("mvec3dp mv1 =", mv1)
print("pga.gr0(mv1) =", pga.gr0(mv1))
print("pga.gr1(mv1) =", pga.gr1(mv1))
print("pga.gr2(mv1) =", pga.gr2(mv1))
print("pga.gr3(mv1) =", pga.gr3(mv1))
print("pga.gr4(mv1) =", pga.gr4(mv1))
print("pga.rev(mv1) =", pga.rev(mv1))
print("pga.conj(mv1) =", pga.conj(mv1))
print("pga.l_cmpl(mv1) =", pga.l_cmpl(mv1))
print("pga.r_cmpl(mv1) =", pga.r_cmpl(mv1))

-- Test geometric operations
print("\n16. Testing geometric operations:")
print("--------------------------------")

local v1 = vec3dp.new(1, 0, 0, 0)
local v2 = vec3dp.new(0, 1, 0, 0)
print("v1 =", v1)
print("v2 =", v2)
print("pga.wdg(v1, v2) =", pga.wdg(v1, v2))
print("pga.rwdg(v1, bivec3dp.new(1, 0, 0, 0, 0, 0)) =", pga.rwdg(v1, bivec3dp.new(1, 0, 0, 0, 0, 0)))
print("pga.cmt(v1, v2) =", pga.cmt(v1, v2))

-- Test PGA motor functions
print("\n17. Testing PGA motor functions:")
print("-------------------------------")

-- Test rotation motor
local x_axis = vec3dp.new(1, 0, 0, 0)
local z_axis = bivec3dp.new(0, 0, 1, 0, 0, 0) -- z-axis bivector
local phi = math.pi / 6 -- 30 degrees
print("x_axis =", x_axis)
print("z_axis =", z_axis)
print("phi =", phi, "radians (30 degrees)")

local rotation_motor = pga.get_motor(z_axis, phi)
local rotated_result = pga.move3dp(x_axis, rotation_motor)
print("rotation motor =", rotation_motor)
print("rotated x_axis =", rotated_result)

-- Test translation motor
local p = vec3dp.new(1, -0.5, 0, 1)
local delta = vec3dp.new(1, 0.5, 0, 0) -- translation vector
print("point p =", p)
print("translation delta =", delta)

local translation_motor = pga.get_motor(delta)
local translated_result = pga.move3dp(p, translation_motor)
print("translation motor =", translation_motor)
print("translated point =", translated_result)

-- Test motor_from_planes
local p0_3d = vec3dp.new(1, 0.5, 0, 1)
local p1_3d = vec3dp.new(2, 0.5, 0, 1)
local p2_3d = vec3dp.new(2, 1.5, 0, 1)
local p3_3d = vec3dp.new(1, 0.5, 1, 1)

local pl1 = pga.unitize(pga.join(p0_3d, p3_3d, p1_3d)) -- plane
local pl2 = pga.unitize(pga.join(p0_3d, p3_3d, p2_3d)) -- plane
print("plane pl1 =", pl1)
print("plane pl2 =", pl2)

local motor_planes = pga.get_motor_from_planes(pl1, pl2)
print("motor_from_planes =", motor_planes)

-- Test projections, rejections, reflections
print("\n18. Testing projections, rejections, reflections:")
print("------------------------------------------------")

local v_test = vec3dp.new(2, 3, 4, 1)
local v_onto = vec3dp.new(1, 0, 0, 0)
local line_test = bivec3dp.new(0, 0, 1, 0, 0, 0) -- z-axis line
local plane_test = trivec3dp.new(0, 0, 1, 0) -- xy-plane

print("vector v_test =", v_test)
print("vector v_onto =", v_onto)
print("line line_test =", line_test)
print("plane plane_test =", plane_test)

print("pga.project_onto(v_test, v_onto) =", pga.project_onto(v_test, v_onto))
print("pga.reject_from(v_test, v_onto) =", pga.reject_from(v_test, v_onto))
print("pga.project_onto(v_test, line_test) =", pga.project_onto(v_test, line_test))
print("pga.reject_from(v_test, line_test) =", pga.reject_from(v_test, line_test))
print("pga.project_onto(v_test, plane_test) =", pga.project_onto(v_test, plane_test))
print("pga.reject_from(v_test, plane_test) =", pga.reject_from(v_test, plane_test))

-- Test reflections (requires unitized elements)
local unit_plane = pga.unitize(plane_test)
print("unit_plane =", unit_plane)
print("pga.reflect_on(v_test, unit_plane) =", pga.reflect_on(v_test, unit_plane))

-- Test line-on-plane reflection
local unit_line = pga.unitize(line_test)
print("pga.reflect_on(unit_line, unit_plane) =", pga.reflect_on(unit_line, unit_plane))

-- Test plane-on-plane reflection
local another_plane = trivec3dp.new(1, 0, 0, 0) -- yz-plane
local unit_another_plane = pga.unitize(another_plane)
print("pga.reflect_on(unit_plane, unit_another_plane) =", pga.reflect_on(unit_plane, unit_another_plane))

-- Test projection + rejection identity
print("\n19. Testing geometric identities:")
print("--------------------------------")

local proj = pga.project_onto(v_test, v_onto)
local rej = pga.reject_from(v_test, v_onto)
local sum = proj + rej
print("projection + rejection =", sum)
print("original vector =", v_test)
print("identity verified:", sum.x == v_test.x and sum.y == v_test.y and sum.z == v_test.z and sum.w == v_test.w)

-- Test comprehensive wdg operations
print("\n20. Testing comprehensive wdg operations:")
print("---------------------------------------")

print("scalar ^ scalar:", pga.wdg(scalar3dp.new(2), scalar3dp.new(3)))
print("scalar ^ vector:", pga.wdg(scalar3dp.new(2), vec3dp.new(1, 2, 3, 4)))
print("vector ^ vector:", pga.wdg(vec3dp.new(1, 0, 0, 0), vec3dp.new(0, 1, 0, 0)))
print("vector ^ bivector:", pga.wdg(vec3dp.new(1, 0, 0, 0), bivec3dp.new(0, 1, 0, 0, 0, 0)))
print("bivector ^ vector:", pga.wdg(bivec3dp.new(0, 1, 0, 0, 0, 0), vec3dp.new(0, 0, 1, 0)))
print("bivector ^ bivector:", pga.wdg(bivec3dp.new(1, 0, 0, 0, 0, 0), bivec3dp.new(0, 1, 0, 0, 0, 0)))

-- Test comprehensive rwdg operations
print("\n21. Testing comprehensive rwdg operations:")
print("----------------------------------------")

-- Note: Only valid rwdg combinations for PGA 3DP
print("vector << bivector:", pga.rwdg(vec3dp.new(1, 0, 0, 0), bivec3dp.new(0, 1, 1, 0, 0, 0)))
print("bivector << vector:", pga.rwdg(bivec3dp.new(1, 1, 0, 0, 0, 0), vec3dp.new(0, 0, 1, 0)))
print("bivector << trivector:", pga.rwdg(bivec3dp.new(1, 0, 0, 0, 0, 0), trivec3dp.new(0, 1, 0, 0)))
print("trivector << vector:", pga.rwdg(trivec3dp.new(1, 0, 0, 0), vec3dp.new(0, 1, 0, 0)))
print("trivector << bivector:", pga.rwdg(trivec3dp.new(1, 0, 0, 0), bivec3dp.new(0, 1, 0, 0, 0, 0)))

-- Test comprehensive cmt operations
print("\n22. Testing comprehensive cmt operations:")
print("---------------------------------------")

print("vector cmt vector:", pga.cmt(vec3dp.new(1, 0, 0, 0), vec3dp.new(0, 1, 0, 0)))
print("bivector cmt bivector:", pga.cmt(bivec3dp.new(1, 0, 0, 0, 0, 0), bivec3dp.new(0, 1, 0, 0, 0, 0)))
print("vector cmt bivector:", pga.cmt(vec3dp.new(1, 0, 0, 0), bivec3dp.new(0, 1, 0, 0, 0, 0)))
print("bivector cmt vector:", pga.cmt(bivec3dp.new(1, 0, 0, 0, 0, 0), vec3dp.new(0, 1, 0, 0)))

-- Test nested operations
print("\n23. Testing nested operations:")
print("-----------------------------")

local p0_nest = vec3dp.new(1, 0, 0, 1)
local p1_nest = vec3dp.new(2, 0, 0, 1)
local p2_nest = vec3dp.new(1, 1, 0, 1)

-- a line through two points, then a plane through it and a third, and both at once
local line_nest = pga.join(p0_nest, p1_nest) -- line between two points
local plane_nest = pga.join(line_nest, p2_nest) -- plane through line and point
print("nested join result =", plane_nest)
assert(pga.join(p0_nest, p1_nest, p2_nest) == plane_nest)

-- Test to_val operations
print("\n24. Testing to_val operations:")
print("-----------------------------")

print("pga.to_val(scalar3dp) =", pga.to_val(scalar3dp.new(42)))
print("pga.to_val(pscalar3dp) =", pga.to_val(pscalar3dp.new(7)))

-- The Euclidean (ega) content of a pga object: the return trip of the lift. WHICH part
-- comes back is decided by the return type, and to_vec3d(vec3dp) asks about the weight
-- the way try_unitize does -- a point gives its position, an ideal vector its direction.
print("\n25. Testing to_vec3d / to_bivec3d / to_scalar3d:")
print("-----------------------------------------------")

print("pga.to_vec3d(point w=2)   =", pga.to_vec3d(vec3dp.new(2, 4, 6, 2)))
print("pga.to_vec3d(ideal vec)   =", pga.to_vec3d(vec3dp.new(1, 2, 3, 0)))
local line_ec = bivec3dp.new(0, 0, 1, 2, 0, 0)
print("pga.to_vec3d(line)        =", pga.to_vec3d(line_ec))   -- its direction
print("pga.to_bivec3d(line)      =", pga.to_bivec3d(line_ec)) -- its moment
local plane_ec = trivec3dp.new(0, 0, 1, -3)                   -- the plane z = 3
print("pga.to_vec3d(plane)       =", pga.to_vec3d(plane_ec))  -- its normal
print("pga.to_scalar3d(plane)    =", pga.to_scalar3d(plane_ec)) -- its offset

-- The projection family is bound from C++ (it used to be reimplemented in the Lua
-- prelude, which had drifted on both counts checked here).
print("\n26. Testing the projection family, bound from C++:")
print("-------------------------------------------------")

local O_pf = vec3dp.new(0, 0, 0, 1)
local P_pf = vec3dp.new(1, 2, 3, 1)
local L_pf = pga.join(O_pf, vec3dp.new(1, 1, 0, 1))
local T_pf = pga.join(L_pf, vec3dp.new(0, 0, 1, 1))
print("pga.ortho_proj3dp(P, L)   =", pga.ortho_proj3dp(P_pf, L_pf))
print("pga.ortho_proj3dp(P, T)   =", pga.ortho_proj3dp(P_pf, T_pf))
print("pga.central_proj3dp(P, T) =", pga.central_proj3dp(P_pf, T_pf))
print("pga.ortho_antiproj3dp     =", pga.ortho_antiproj3dp(T_pf, P_pf))
print("pga.central_antiproj3dp   =", pga.central_antiproj3dp(L_pf, P_pf))
print("pga.dist3dp(P, plane z=2) =", pga.dist3dp(P_pf, trivec3dp.new(0, 0, 1, -2)))

-- an IDEAL target keeps its weight: the library divides only above safe_epsilon^2
local T_ideal = trivec3dp.new(0, 0, 1e-16, 3)
print("ideal target, ortho_proj  =", pga.ortho_proj3dp(P_pf, T_ideal))
print("ideal target, project_onto=", pga.project_onto(P_pf, T_ideal))

-- a NON-BLADE target represents no subspace, so it throws instead of answering
local NB_pf = pga.join(O_pf, vec3dp.new(1, 0, 0, 1))
    + pga.join(vec3dp.new(0, 1, 0, 1), vec3dp.new(0, 0, 1, 1))
print("is_simple(non-blade)      =", pga.is_simple(NB_pf))
local ok_pf = pcall(function() return pga.ortho_proj3dp(P_pf, NB_pf) end)
print("projecting onto it throws =", not ok_pf)

-- try_unitize returns (object, unitized): an ideal object comes back unchanged
local u_pf, f_pf = pga.try_unitize(vec3dp.new(2, 4, 6, 2))
print("pga.try_unitize(point)    =", u_pf, f_pf)
local i_pf, g_pf = pga.try_unitize(vec3dp.new(2, 4, 6, 0))
print("pga.try_unitize(ideal)    =", i_pf, g_pf)

-- reading a motion off a motor: the shortest motion, the error between two motors,
-- the generator continued through whole turns
local yaw270 = pga.get_motor(bivec3dp.new(0, 0, 1, 0, 0, 0), 1.5 * math.pi)
local short = pga.rlog_shortest(yaw270)
print("pga.rlog_shortest(yaw 270 deg) =", short)
assert(math.abs(2 * short.vz + 0.5 * math.pi) < 1e-12) -- reads -90 deg
local roll = pga.get_motor(bivec3dp.new(1, 0, 0, 0, 0, 0), 0.01)
local err = pga.motion_error_body(yaw270, pga.rgpr(yaw270, roll))
print("pga.motion_error_body(Y, Y roll 0.01) =", err)
assert(math.abs(err.vx - 0.01) < 1e-14 and math.abs(err.vy) < 1e-14)
local L = bivec3dp.new()
for k = 1, 20 do
    L = pga.rlog_continued(pga.get_motor(bivec3dp.new(0, 0, 1, 0, 0, 0), k * 0.7), L)
end
print("pga.rlog_continued after 20 x 0.7 rad: 2 L.vz =", 2 * L.vz)
assert(math.abs(2 * L.vz - 14.0) < 1e-12)

-- distances of bounded objects: two segments; a point or a segment from a convex region
local function P3(x, y, z) return vec3dp.new(x, y, z, 1) end
local d_skew = pga.segment_distance(P3(-1, 0, 0), P3(1, 0, 0), P3(0, -1, 0.3), P3(0, 1, 0.3))
local d_end = pga.segment_distance(P3(-1, 0, 0), P3(1, 0, 0), P3(2, -1, 0.3), P3(2, 1, 0.3))
print("pga.segment_distance skew, beyond an end =", d_skew, d_end)
assert(math.abs(d_skew - 0.3) < 1e-14)
assert(math.abs(d_end - math.sqrt(1.09)) < 1e-14) -- the unbounded lines would read 0.3
local box = pga.box_faces(0.2, 0.3, 0.5, P3(1, 2, 3))
assert(#box == 6)
print("pga.convex_distance beside a face, inside =",
    pga.convex_distance(box, P3(1.35, 2, 3)), pga.convex_distance(box, P3(1, 2, 3)))
assert(math.abs(pga.convex_distance(box, P3(1.35, 2, 3)) - 0.25) < 1e-14)
assert(math.abs(pga.convex_distance(box, P3(1, 2, 3)) + 0.1) < 1e-14)
local d_seg, t_seg, f_seg = pga.convex_distance(box, P3(0, 2, 3), P3(2, 2, 3))
print("pga.convex_distance through the box: distance, t, face =", d_seg, t_seg, f_seg)
assert(math.abs(d_seg + 0.1) < 1e-14 and math.abs(t_seg - 0.5) < 1e-14)
assert(f_seg == 1 or f_seg == 2)

-- a motor's turn about a direction: a twist of 0.4 about z, then a swing about x
local z_line = pga.unitize(pga.join(P3(0, 0, 0), P3(0, 0, 1)))
local x_line = pga.unitize(pga.join(P3(0, 0, 0), P3(1, 0, 0)))
local swing_twist = pga.rgpr(pga.get_motor(x_line, 1.1), pga.get_motor(z_line, 0.4))
print("pga.turn_about(swing after twist, z) =",
    pga.turn_about(swing_twist, vec3dp.new(0, 0, 1, 0)))
assert(math.abs(pga.turn_about(swing_twist, vec3dp.new(0, 0, 1, 0)) - 0.4) < 1e-14)
assert(math.abs(pga.turn_about(swing_twist, vec3dp.new(0, 0, -1, 0)) + 0.4) < 1e-14)

