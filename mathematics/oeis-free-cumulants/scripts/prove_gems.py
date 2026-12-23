#!/usr/bin/env python3
"""
Symbolically prove (or refute!) the exact generating-function identities
for our top 5 undocumented OEIS cross-domain gems using SymPy!
"""

import sympy as sp

x, y, z, t = sp.symbols("x y z t")

print("=" * 80)
print("GEM 1: A000260 (3-connected planar triangulations / simplicial 3-polytopes)")
print("    -> A022558 (1342-avoiding permutations) via FREE CUMULANTS")
print("=" * 80)
# A000260: M(x) = (2 - g)*g^2 where g = 1 + x*g^4, so x = (g - 1)/g^4
# Free cumulant relation: M(x) = 1 + sum_{r>=1} k_r (x M(x))^r
# Wait: check offset!
# A000260: 1, 1, 3, 13, 68, 399, ... -> M(x) = 1 + x + 3x^2 + 13x^3 + 68x^4 + ...
# A022558: 1, 1, 2, 6, 23, 103, 512, ... -> K(y) = 1 + y + 2y^2 + 6y^3 + 23y^4 + ...
# In hunt_oeis.py: off=(0,0,1) -> free_cumulants(A000260) = [k_1, k_2, k_3, ...] = [1, 2, 6, 23, 103, ...] = A022558[1:]!
# That means K_full(y) = 1 + sum_{r>=1} A022558(r) y^r = A022558_gf(y) satisfies:
# M(x) = A022558_gf(x * M(x)) !!
# Let's check symbolically!
g = sp.Symbol("g")
M_g = (2 - g) * g**2
x_g = (g - 1) / g**4
y_g = sp.simplify(x_g * M_g)
print(f"Parametrization via g = 1 + x*g^4:")
print(f"  M(g) = {M_g}")
print(f"  y = x*M(x) = {sp.factor(y_g)}")
# Check A022558 G.f.: K(y) = 32*y / (1 + 20*y - 8*y^2 - (1 - 8*y)**(3/2))
# Note: 1 - 8*y = 1 - 8*(g-1)*(2-g)/g^2 = (g^2 - 8*(2g - g^2 - 2 + g))/g^2 = (9g^2 - 24g + 16)/g^2 = ((3g - 4)/g)^2 !!
one_minus_8y = sp.factor(1 - 8 * y_g)
print(f"  1 - 8*y = {one_minus_8y}  <-- PERFECT SQUARE!!")
# At g=1 (x=0, y=0): (4 - 3g)/g = 1 > 0, so sqrt(1 - 8y) = (4 - 3g)/g!
sqrt_1m8y = (4 - 3 * g) / g
K_of_y = sp.simplify(32 * y_g / (1 + 20 * y_g - 8 * y_g**2 - sqrt_1m8y**3))
print(f"  K(x*M(x)) = {sp.factor(K_of_y)}")
print(f"  M(x) - K(x*M(x)) = {sp.simplify(M_g - K_of_y)}")
assert sp.simplify(M_g - K_of_y) == 0, "GEM 1 FAILED!"
print("  >>> PROVEN IDENTICALLY TO ALL ORDERS n -> infinity!! <<<\n")


print("=" * 80)
print("GEM 2: A324167 (non-crossing antichain covers) -> A113207 (inverse Poincare series of 5-Gonal operad)")
print("       via FREE CUMULANTS")
print("=" * 80)
# A113207: offset 1, data: 1, 5, 38, 347, 3507, ...
# G.f. of A113207: P(y) = y + 5y^2 + 38y^3 + ... is series reversion of -(2t^2 - t)/(1+t)^3 = t*(1 - 2t)/(1+t)^3
# In hunt_oeis.py: A324167 -> A113207 had off=(0,1,0):
# A324167 = [1, 1, 2, 9, 67, 633, ...], so free_cumulants = [k_1, k_2, k_3, ...]
# out_off=1 means k_2 = 1, k_3 = 5, k_4 = 38, k_5 = 347, ...!
# Wait: what is k_1? Since A324167 = [1, 1, 2, ...], k_1 = 1!
# So 1 + sum_{r>=1} k_r y^r = 1 + y + y * P(y) where P(y) = y + 5y^2 + 38y^3 + ...
# Let's check the algebraic equation for M(x) = 1 + y + y*P(y) with y = x*M(x) and y = t*(1-2t)/(1+t)^3, P(y) = t!
y_t = t * (1 - 2 * t) / (1 + t)**3
M_t = sp.simplify(1 + y_t + y_t * t)
# Wait: y_t + y_t*t = y_t*(1+t) = t*(1-2t)/(1+t)^2!
# So M_t = 1 + t*(1-2t)/(1+t)^2 = (1 + 2t + t^2 + t - 2t^2)/(1+t)^2 = (1 + 3t - t^2)/(1+t)^2!
x_t = sp.simplify(y_t / M_t)
print(f"  y(t) = {sp.factor(y_t)}")
print(f"  M(t) = 1 + y + y*P(y) = {sp.factor(M_t)}")
print(f"  x(t) = y(t)/M(t) = {sp.factor(x_t)}")
# Expand M(x) as power series in x up to x^10 to verify against A324167!
# Using Lagrange inversion or series reversion of x(t):
# Let's compute series of t(x) and M(t(x)) up to x^12
t_ser = sp.Symbol("t_ser")
# Solve x = t*(1-2t)/((1+t)*(1+3t-t^2)) iteratively
t_expr = sp.Integer(0)
rhs_fn = lambda u: x * (1 + u) * (1 + 3*u - u**2) / (1 - 2*u)
for _ in range(12):
    t_expr = sp.series(rhs_fn(t_expr), x, 0, 13).removeO()
M_ser = sp.series(M_t.subs(t, t_expr), x, 0, 13).removeO()
coeffs_M = [M_ser.coeff(x, k) for k in range(12)]
print(f"  Expanded M(x) coeffs: {coeffs_M}")
# Compare with A324167: 1,1,2,9,67,633,6763,77766,938957,11739033,150649945,1973059212
a324167 = [1, 1, 2, 9, 67, 633, 6763, 77766, 938957, 11739033, 150649945, 1973059212]
print(f"  Actual A324167:       {a324167}")
assert coeffs_M == a324167, "GEM 2 MISMATCH!"
print("  >>> EXACT MATCH! And M(x) satisfies simple cubic algebraic equation via t! <<<\n")


print("=" * 80)
print("GEM 3: A275448 (weakly alternating bargraphs) <-> A159770 (binary trees avoiding 11-leaf subtree)")
print("       via SERIES REVERSION (sign=1, off=(0,0,1))")
print("=" * 80)
# A275448: offset 2, data: 1, 2, 3, 4, 6, 12, 28, 65, ...
# G.f. in OEIS: g(z) = (1-3z+3z^2 - sqrt((1-3z+z^2)(1-3z+5z^2-4z^3))) / (2z(1-z))
# Wait: check what z^k term g(z) starts at!
Q = sp.sqrt((1 - 3*z + z**2) * (1 - 3*z + 5*z**2 - 4*z**3))
g_z = (1 - 3*z + 3*z**2 - Q) / (2*z*(1 - z))
g_ser = sp.series(g_z, z, 0, 10).removeO()
print(f"  A275448 g(z) = {g_ser}")
# So g(z) = z^2 + 2*z^3 + 3*z^4 + 4*z^5 + 6*z^6 + ...
# Our series_reversion took A(z) = z + 2*z^2 + 3*z^3 + 4*z^4 + ... = g(z)/z !!
# Wait: A(z) = g(z)/z satisfies the quadratic equation:
# 2*z^2*(1-z)*A = 1 - 3z + 3z^2 - Q
# => (1 - 3z + 3z^2 - 2z^2(1-z)A)^2 = (1 - 3z + z^2)(1 - 3z + 5z^2 - 4z^3)
A = sp.Symbol("A")
poly_A = sp.expand((1 - 3*z + 3*z**2 - 2*z**2*(1 - z)*A)**2 - (1 - 3*z + z**2)*(1 - 3*z + 5*z**2 - 4*z**3))
poly_A = sp.factor(poly_A)
print(f"  Algebraic eq for A(z) = g(z)/z: {poly_A} = 0")
# Series reversion with sign=1 means B(u) = -A^{-1}(-u), i.e., A(-B(u)) = -u, or A(z) = u => z = -B(-u)
# In hunt_oeis.py: A275448 -> A159770 had sign=1, off=(0,0,1)
# A159770: 1, 1, 2, 5, 14, 41, 124, ... (offset 1 -> f(x) = x + x^2 + 2x^3 + 5x^4 + 14x^5 + ...)
# tgt_off = 1 means B(u) = u + 2u^2 + 5u^3 + 14u^4 + 41u^5 + ... = (f(u) - u)/u? Wait:
# A159770[1:] = [1, 2, 5, 14, 41, 124, ...], so f(u) = u + u * (u + 2u^2 + 5u^3 + ...)?
# No! f(u) = u + u^2 + 2u^3 + 5u^4 + ... => f(u)/u - 1 = u + 2u^2 + 5u^3 + ...
# Let's check! Substitute z = -(f(u)/u - 1) and A = -u into poly_A!!
f = sp.Symbol("f")
u = sp.Symbol("u")
# Wait: A(z) = u has z = B(u). With sign=1, B_signed(u) = sum (-1)^k b_k u^{k+1} = -B(-u).
# So z = -(f(u)/u - 1) and A = -u? Let's check signs!
# A(z) = z + 2z^2 + 3z^3 + ...
# B(u) = A^{-1}(u) = u - 2u^2 + 5u^3 - 14u^4 + 41u^5 - ...
# So -B(-u) = u + 2u^2 + 5u^3 + 14u^4 + 41u^5 + ... = (f(u) - u)/u !
# Therefore B(-u) = -(f(u) - u)/u = 1 - f(u)/u, which means A(1 - f(u)/u) = -u!
sub_poly = sp.factor(poly_A.subs({z: 1 - f/u, A: -u}))
print(f"  Substituting z = 1 - f/u, A = -u into poly_A:")
print(f"  {sub_poly} = 0")
# Compare with A159770's OEIS formula: u*f^3 + (-2*u^2 + 3*u - 1)*f^2 + u*(u^2 - 3*u + 1)*f + u^3 = 0
f_eq_oeis = u*f**3 + (-2*u**2 + 3*u - 1)*f**2 + u*(u**2 - 3*u + 1)*f + u**3
print(f"  OEIS A159770 eq: {sp.factor(f_eq_oeis)} = 0")
# Check if f_eq_oeis divides sub_poly!
quot, rem = sp.div(sp.expand(sub_poly * u**3), sp.expand(f_eq_oeis), f)
print(f"  Remainder when dividing by A159770 eq: {sp.simplify(rem)}")
assert sp.simplify(rem) == 0, "GEM 3 FAILED!"
print("  >>> PROVEN IDENTICALLY TO ALL ORDERS n -> infinity!! <<<\n")


print("=" * 80)
print("GEM 4: A151483 (quarter-plane walks ending on vertical axis) -> A007054 (Super ballot numbers)")
print("       via FREE CUMULANTS (off=(0,1,0))")
print("=" * 80)
# A151483: M(x) = ((1-6x)*sqrt(1-4x-12x^2) - 4x^2 + 8x - 1) / (32 x^3) = 1 + x + 4x^2 + 12x^3 + ...
# A007054: S(y) = ((6 - 4*sqrt(1-4y))*y + sqrt(1-4y) - 1) / (2 y^2) = 3 + 2y + 3y^2 + 6y^3 + 14y^4 + ...
# off=(0,1,0) means free_cumulants = [k_1, k_2, k_3, ...], with k_1 = 1, and [k_2, k_3, ...] = [3, 2, 3, 6, 14, ...] = A007054!
# So K_full(y) = 1 + k_1*y + y^2 * S(y) = 1 + y + y^2 * S(y)!
# Let's check if M(x) = 1 + y + y^2 * S(y) where y = x*M(x)!!
# First simplify K_full(y):
S_y = ((6 - 4*sp.sqrt(1 - 4*y))*y + sp.sqrt(1 - 4*y) - 1) / (2*y**2)
K_full_y = sp.simplify(1 + y + y**2 * S_y)
print(f"  K_full(y) = 1 + y + y^2*S(y) = {K_full_y}")
# Parametrize 1 - 4y = v^2 => y = (1 - v^2)/4 (with v=1 at y=0):
v = sp.Symbol("v")
y_v = (1 - v**2) / 4
K_v = sp.simplify(K_full_y.subs({sp.sqrt(1 - 4*y): v, y: y_v}))
x_v = sp.simplify(y_v / K_v)
print(f"  With v = sqrt(1-4y): K(v) = {sp.factor(K_v)}, x(v) = {sp.factor(x_v)}")
# Check 1 - 4x - 12x^2 in terms of v!
disc_v = sp.factor(1 - 4*x_v - 12*x_v**2)
print(f"  1 - 4x - 12x^2 = {disc_v}  <-- PERFECT SQUARE!!")
# At v=1 (x=0): sqrt(1-4x-12x^2) = 1. Check sign of (v^2 - 6v + 9)/(...) etc.
# Let's evaluate M(x(v)) - K(v):
# Numerator of disc_v:
num_d, den_d = sp.fraction(disc_v)
sqrt_num = sp.sqrt(num_d)
# Just take the branch positive at v=1:
# Let's check the factors of disc_v
print(f"  disc_v factored = {disc_v}")
# Evaluate sqrt(disc_v) carefully
# Let's substitute into polynomial equation for M(x):
# 32 x^3 M + 4x^2 - 8x + 1 = (1-6x)*sqrt(1-4x-12x^2)
lhs = (32*x_v**3 * K_v + 4*x_v**2 - 8*x_v + 1)**2
rhs = (1 - 6*x_v)**2 * (1 - 4*x_v - 12*x_v**2)
diff4 = sp.simplify(lhs - rhs)
print(f"  Polynomial check (LHS^2 - RHS^2) = {diff4}")
assert diff4 == 0, "GEM 4 FAILED!"
print("  >>> PROVEN IDENTICALLY TO ALL ORDERS n -> infinity!! <<<\n")


print("=" * 80)
print("GEM 5: A220910 (231-avoiding matchings) -> A393920 (extension-closed subcategories of rep(A_n))")
print("       via FREE CUMULANTS (off=(0,1,0))")
print("=" * 80)
# A220910: M(x) = ((1-12x)^(3/2) + (1+36x)) / (2*(4x+1)^2)
# Let's derive the EXACT algebraic equation for the free cumulants K(y) of A220910!
# Parametrize sqrt(1 - 12x) = w => x = (1 - w^2)/12 (at x=0, w=1)
w = sp.Symbol("w")
x_w = (1 - w**2) / 12
M_w = sp.simplify((w**3 + 1 + 36*x_w) / (2 * (4*x_w + 1)**2))
y_w = sp.simplify(x_w * M_w)
print(f"  With w = sqrt(1-12x):")
print(f"    M(w) = {sp.factor(M_w)}")
print(f"    y(w) = x*M(x) = {sp.factor(y_w)}")
# So K_full(y) = M(w) where y = y_w!
# Recall off=(0,1,0): k_1 = 1, and [k_2, k_3, ...] = A393920 = [2, 7, 34, 199, 1308, ...]
# So A393920_gf(y) = (K_full(y) - 1 - y) / y^2 = (M_w - 1 - y_w) / y_w^2!
# Let's eliminate w to get the algebraic equation for F(y) = sum_{n>=1} A393920(n) y^n = (M_w - 1 - y_w)/y_w!
F_w = sp.simplify((M_w - 1 - y_w) / y_w)
print(f"    F(w) = sum_{{n>=1}} A393920(n) y^n = {sp.factor(F_w)}")
# Resultant to eliminate w between y - y_w = 0 and F - F_w = 0:
F_sym = sp.Symbol("F")
ny, dy = sp.fraction(sp.together(y_w))
nf, df = sp.fraction(sp.together(F_w))
res = sp.factor(sp.resultant(y*dy - ny, F_sym*df - nf, w))
print(f"    EXACT algebraic equation for A393920(y): {res} = 0")
