"""
gauss_type2_recheck.py -- independent recomputation of the type-(i) and type-(ii)
Gauss-measure expectations of ThreePrimesIV, Section otherradii ("The Gauss measure").

Claude, 17 December 2026. Written to check ChatGPT's audit finding that the article's
printed type-(ii) combined total (948.1 / 948.2) does not match an independent recomputation.
Requires numpy (not standard-library only, unlike the other programs of this folder).

Method: reconstructs the double integral
    E[count] = integral_{(0,1)^2} N(M(x,y); c1, c2) * f(x,y) dx dy
over the natural-extension density f(x,y) = 1/(ln2 (1+xy)^2) on (0,1)^2, with
M(x,y) = 1/x + y, using the substitution x = u^2 (u in (0,1)) to tame the 1/x
singularity, evaluated by a midpoint-rule Riemann sum on an n x n grid (numpy, vectorised).

Validation step: for type (i) (g=1 exactly), N is the indicator of M in [1/c2, 1/c1];
the resulting probabilities are checked against the article's own printed values
0.1449, 0.1974, 0.2020 for the pairs (2,3), (2,5), (3,5) before trusting the method
for type (ii).

Type (ii): N(M) = #{g integer, g>=2 : g^2 in [M c1, M c2]} = max(0, floor(sqrt(M c2))
    - max(2, ceil(sqrt(M c1))) + 1), with c_i = t_i / (2 sqrt(ln p ln p')),
    t1 = ln 2.75, t2 = ln 4, scaled by half the quotient count N_pq/2 per orientation.
"""
import math
import numpy as np

ln2, ln3, ln5 = math.log(2), math.log(3), math.log(5)
t1, t2 = math.log(2.75), math.log(4)


def c1c2(lp, lq):
    s = 2 * math.sqrt(lp * lq)
    return t1 / s, t2 / s


PAIRS = {
    '23': c1c2(ln2, ln3),
    '25': c1c2(ln2, ln5),
    '35': c1c2(ln3, ln5),
}
N_QUOT = {'23': 1905, '25': 1932, '35': 1907}


def grid(n):
    u = (np.arange(n) + 0.5) / n
    y = (np.arange(n) + 0.5) / n
    U, Y = np.meshgrid(u, y, indexing='ij')
    X = U * U
    M = 1.0 / X + Y
    dens = 1.0 / (ln2 * (1 + X * Y) ** 2)
    jac = 2 * U
    weight = dens * jac / (n * n)
    return M, weight


def prob_type1(M, weight, c1, c2):
    lo, hi = 1.0 / c2, 1.0 / c1
    indicator = ((M >= lo) & (M <= hi)).astype(float)
    return (indicator * weight).sum()


def expect_type2(M, weight, c1, c2):
    lo = np.maximum(2, np.ceil(np.sqrt(M * c1) - 1e-10))
    hi = np.floor(np.sqrt(M * c2) + 1e-10)
    cnt = np.maximum(0, hi - lo + 1)
    return (cnt * weight).sum()


def main():
    n = 12000
    M, weight = grid(n)

    print("=== validation: type (i) probability P(M in [1/c2,1/c1]) ===")
    print("(article's printed values: 0.1449, 0.1974, 0.2020)")
    for k, (c1, c2) in PAIRS.items():
        P = prob_type1(M, weight, c1, c2)
        print(f"  {k}: P = {P:.6f}")

    print()
    print("=== type (ii): per-orientation and combined expectation ===")
    print("(article's printed per-orientation values: 190.0/190.1, 159.2/159.2, 124.8/124.8;")
    print(" combined total printed as 948.1 (sum of rounded) / 948.2 (used downstream))")
    total = 0.0
    for k, (c1, c2) in PAIRS.items():
        I = expect_type2(M, weight, c1, c2)
        per_orientation = N_QUOT[k] / 2 * I
        pair_total = 2 * per_orientation
        total += pair_total
        print(f"  {k}: I = {I:.6f}  per-orientation = {per_orientation:.4f}  pair total = {pair_total:.4f}")
    print(f"  COMBINED TOTAL (all three pairs, both orientations each) = {total:.4f}")


if __name__ == "__main__":
    main()
