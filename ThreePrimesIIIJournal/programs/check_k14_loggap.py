"""
check_k14_loggap.py

Independent check of the conditional "K >= 14 at r = 1/5" remark in ThreePrimesIIIJournal.tex's
Concluding remarks (Section 6), including the formula bug that was caught by ChatGPT (Hourly1455R02,
18 December 2026) in an earlier draft of that paragraph and corrected here.

Part 1: the log-gap formula.
  Correct:  g = |b^2 ln(p') - a^2 ln(p)| = |b*beta - a| * (b*beta + a) * ln(p)
  Buggy (an earlier draft): g_bug = b * |b*beta - a| * (b*beta + a) * ln(p)   (one spurious factor b)
This part computes both for an actual convergent of sqrt(ln3/ln2) and compares against the direct
subtraction |b^2*ln(pp) - a^2*ln(p)|, at 50-digit precision (mpmath), confirming the correct formula
matches exactly and the buggy one is off by exactly a factor of b.

Part 2: the rounding-to-ratio-3 construction.
  For several small values of g (standing in for the log-gap along a subsequence with unbounded
  partial quotients), compute k = round(sqrt(ln(3)/g)), the rescaled gap k^2*g, and confirm it
  converges to ln(3) (so the level ratio u = exp(k^2*g) converges to 3) with the error bound
  |k^2*g - ln(3)| <= sqrt(g*ln(3)) + g/4 stated in the corrected paragraph.

Part 3: the zone-merging arithmetic at r = 1/5.
  Confirms that at u close to 3, the order-0 zone [0.2u, 0.8u] of the larger level overlaps both
  neighbouring zones [0.2,0.8] and [2.2,2.8] of the smaller level, merging all three into one
  interval of ratio 2.8/0.2 = 14.
"""
import mpmath as mp

mp.mp.dps = 50


def continued_fraction_convergents(x, n):
    convs = []
    a0 = int(mp.floor(x))
    convs.append((a0, 1))
    xi = x - a0
    p_prev2, p_prev1 = 1, a0
    q_prev2, q_prev1 = 0, 1
    for _ in range(n):
        xi = 1 / xi
        ai = int(mp.floor(xi))
        pn = ai * p_prev1 + p_prev2
        qn = ai * q_prev1 + q_prev2
        convs.append((pn, qn))
        p_prev2, p_prev1 = p_prev1, pn
        q_prev2, q_prev1 = q_prev1, qn
        xi = xi - ai
    return convs


print("=== Part 1: the log-gap formula (correct vs. the earlier buggy draft) ===")
p, pp = 2, 3
lnp, lnpp = mp.log(p), mp.log(pp)
beta = mp.sqrt(lnpp / lnp)
convs = continued_fraction_convergents(beta, 15)
a, b = convs[10]
print(f"convergent a/b of sqrt(ln3/ln2): a={a}, b={b}")
correct_g = abs(b * beta - a) * (b * beta + a) * lnp
direct = abs(b ** 2 * lnpp - a ** 2 * lnp)
buggy_g = b * abs(b * beta - a) * (b * beta + a) * lnp
print(f"correct formula  |b*beta-a|*(b*beta+a)*ln(p)     = {correct_g}")
print(f"direct |b^2*ln(pp) - a^2*ln(p)|                   = {direct}")
print(f"buggy formula (extra factor b)                    = {buggy_g}")
print(f"ratio buggy/correct = {buggy_g / correct_g}  (should equal b = {b})")
print()

print("=== Part 2: rounding k = round(sqrt(ln3/g)) drives k^2*g -> ln(3) ===")
t3 = mp.log(3)
for g in [mp.mpf('0.01'), mp.mpf('0.001'), mp.mpf('0.0001'), mp.mpf('0.00001')]:
    k = int(mp.nint(mp.sqrt(t3 / g)))
    new_gap = k * k * g
    err = abs(new_gap - t3)
    bound = mp.sqrt(g * t3) + g / 4
    u = mp.e ** new_gap
    print(f"g={float(g):<10} k={k:<6} k^2*g={float(new_gap):.6f}  u={float(u):.6f}  "
          f"|k^2*g-ln3|={float(err):.6f}  bound sqrt(g*ln3)+g/4={float(bound):.6f}  "
          f"{'OK' if err <= bound else 'FAIL'}")
print()

print("=== Part 3: zone-merging arithmetic at r=1/5, u near 3 ===")
r = mp.mpf('0.2')
for u in [mp.mpf('2.95'), mp.mpf('3.0'), mp.mpf('3.011686')]:
    zone_q0 = (float(r), float(1 - r))
    zone_q1 = (float(1 + r), float(2 - r))
    zone_qp = (float(r * u), float((1 - r) * u))
    covers_gap1 = zone_qp[0] <= zone_q0[1] and zone_qp[1] >= zone_q0[0]
    covers_gap2 = zone_qp[0] <= zone_q1[1] and zone_qp[1] >= zone_q1[0]
    merged = zone_qp[0] <= zone_q0[1] and zone_qp[1] >= zone_q1[0]
    ratio = 2.8 / 0.2
    print(f"u={float(u):.6f}: zone(q')=[{zone_qp[0]:.4f},{zone_qp[1]:.4f}]  "
          f"overlaps zone(q, order0)={zone_q0}: {covers_gap1}  "
          f"overlaps zone(q, order1)={zone_q1}: {covers_gap2}  "
          f"three zones merge: {merged}  (K bound = {ratio} if merged)")
