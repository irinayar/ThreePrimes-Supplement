"""
check_ninerad_margins.py

Independent check of the numeric margins used in the proof of Theorem "eventual lower bound for K"
(K >= (2-r)/r for r <= 0.2108) of ThreePrimesIIIJournal.tex, Section 4.

The proof fixes L = 0.43, U = 1.32 and requires, for the two stated radii:
  (1+r)/(1-r) < e^L   and   e^U < (1-r)/r
with positive margins. It also uses U/L > 9/4 (so the intervals [L/k^2, U/k^2], k>=2, overlap and
cover (0, U/4]).

This script checks these inequalities directly in double precision (exact decimal arithmetic is not
needed: the margins are large, see the output) for r = 1/5 and r = 1/10, and reports the resulting
K bounds (2-r)/r.
"""
import math

L, U = 0.43, 1.32

print(f"L={L} U={U}")
print(f"U/L = {U/L:.6f}  (need > 9/4 = {9/4})  -> {'OK' if U/L > 9/4 else 'FAIL'}")
print()

for r in [1/5, 1/10]:
    lhs1 = (1+r)/(1-r)
    rhs1 = math.exp(L)
    lhs2 = math.exp(U)
    rhs2 = (1-r)/r
    ok1 = lhs1 < rhs1
    ok2 = lhs2 < rhs2
    K_bound = (2-r)/r
    print(f"r = {r}:")
    print(f"  (1+r)/(1-r) = {lhs1:.6f}  <  e^L = {rhs1:.6f}  margin = {rhs1-lhs1:.6f}  -> {'OK' if ok1 else 'FAIL'}")
    print(f"  e^U = {lhs2:.6f}  <  (1-r)/r = {rhs2:.6f}  margin = {rhs2-lhs2:.6f}  -> {'OK' if ok2 else 'FAIL'}")
    print(f"  K >= (2-r)/r = {K_bound}")
    print()
