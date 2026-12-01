using System;
using System.Linq;
// Exact criterion for a violating set (tunable g): Psi(eta,s,c,gamma) = t*^2 - eta - K + c at K = ceil(w)+extra, w = eta^2+eta, s = eta*alpha - Delta, c = ceil(Delta)-Delta, gamma = K - w.
class P {
  // direct definition: given eta, alpha, Delta (via s,c), K: x = sqrt(K/w), g = x, Q = eta^2 g^2 - 4(eta alpha - Delta - eta) = eta^2 x^2 - 4(s - eta), t* = (eta x + sqrt Q)/2, y = t*^2 - eta - Delta, margin = y - (K - ceil(Delta)) = t*^2 - eta - K + c  (Delta = ceil - c)
  static double Direct(double eta, double s, double c, double K) { double w = eta * eta + eta; double x = Math.Sqrt(K / w); double Q = eta * eta * x * x - 4 * (s - eta); double ts = (eta * x + Math.Sqrt(Q)) / 2; return ts * ts - eta - K + c; }
  // closed form: Psi = c - s - K + u^2/2 + u v/2, u^2 = eta K/(eta+1), v = sqrt(u^2 + 4(eta - s))
  static double Psi(double eta, double s, double c, double K) { double u2 = eta * K / (eta + 1); double u = Math.Sqrt(u2); double v = Math.Sqrt(u2 + 4 * (eta - s)); return c - s - K + u2 / 2 + u * v / 2; }
  // rigorous upper bound: Ub = c - 1 - 2s - gamma/(2(eta+1)) + e/(2(eta+2)),  e = 4 + 4s - gamma1, gamma1 = eta gamma/(eta+1)
  static double Ub(double a, double s, double c, double g) { double g1 = a * g / (a + 1); double e = 4 + 4 * s - g1; return c - 1 - 2 * s - g / (2 * (a + 1)) + e / (2 * (a + 2)); }
  // lower bound: Ub - corr1 - corr2 - corr3 - corr4 (needs z = e/(a+2)^2 < 1/2)
  static double Lo(double a, double s, double c, double g) {
    double g1 = a * g / (a + 1); double e = 4 + 4 * s - g1; double z = e / ((a + 2) * (a + 2)); if (z >= 0.5) return double.NaN;
    double c1 = a * e * e / (16 * Math.Pow(a + 2, 3)); double c2 = a * e * e * e / (32 * Math.Pow(a + 2, 5) * (1 - z)); double c3 = g1 * g1 * (a + 2) / (16 * a * a * a); double c4 = g1 * e / (8 * a * (a + 2));
    double R = z * z * z / (16 * (1 - z)); double c5 = g1 * (a + 2) / (4 * a) * (z * z / 8 + R);
    return Ub(a, s, c, g) - c1 - c2 - c3 - c4 - c5;
  }
  static void Main() {
    { var r2 = new Random(5150); double maxSum = 0, maxS1 = 0, maxS2 = 0, maxS3 = 0, maxS4 = 0, maxS5 = 0; long ex = 0, cnt = 0, exLo = 0; double minMargin = 1e9;
      for (int i = 0; i < 20000000; i++) { double a = 7 + r2.NextDouble() * (i % 2 == 0 ? 20 : 200); double gam = r2.NextDouble() * 2; double s = r2.NextDouble() / (a + 1); double g1 = a * gam / (a + 1); double E = 4 + 4 * s - g1; double z = E / ((a + 2) * (a + 2));
        double c1 = a * E * E / (16 * Math.Pow(a + 2, 3)), c2 = a * E * E * E / (32 * Math.Pow(a + 2, 5) * (1 - z)), c3 = g1 * g1 * (a + 2) / (16 * a * a * a), c4 = g1 * E / (8 * a * (a + 2)), c5 = g1 * (a + 2) / (4 * a) * (z * z / 8 + z * z * z / (16 * (1 - z))); double sc = (a + 2) * (a + 2); maxS1 = Math.Max(maxS1, c1 * sc); maxS2 = Math.Max(maxS2, c2 * sc); maxS3 = Math.Max(maxS3, c3 * sc); maxS4 = Math.Max(maxS4, c4 * sc); maxS5 = Math.Max(maxS5, c5 * sc); maxSum = Math.Max(maxSum, (c1 + c2 + c3 + c4 + c5) * sc);
        // sufficiency test: choose c with N = 4/(a+2) below 2: 1-c = (2 - 4/(a+2) - gam - 2 s (a+1)) / (a+2) * u
        double room = 2 - 4 / (a + 2) - gam - 2 * s * (a + 1); if (room <= 0) continue; double oneMinusC = room * r2.NextDouble() / (a + 2); double c = 1 - oneMinusC; double K = a * a + a + gam; double N = oneMinusC * (a + 2) + 2 * s * (a + 1) + gam; double p = Psi(a, s, c, K); cnt++; if (p <= 0) ex++; minMargin = Math.Min(minMargin, p * (a + 2) / (2 - N)); if (Lo(a, s, c, gam) > p + 1e-9) exLo++; }
      Console.WriteLine($"constants over eta>=7, gamma<2, s<1/(eta+1): max (eta+2)^2 c1..c5 = {maxS1:F4} {maxS2:F4} {maxS3:F4} {maxS4:F4} {maxS5:F4}; max sum = {maxSum:F4}; sufficiency test N<=2-4/(eta+2): {cnt} points, Psi<=0 in {ex}, Lo>Psi in {exLo}, min Psi*(eta+2)/(2-N) = {minMargin:F4}"); }
    { var rr = new Random(77); double kmax = -1e9, kmaxNec = 1e9; long cnt = 0, necF = 0; double worstEta = 0; for (int i = 0; i < 20000000; i++) { double eta = 2 + rr.NextDouble() * 120; double w = eta * eta + eta; double gam = rr.NextDouble() * 2; double K = w + gam; double c = 1 - rr.NextDouble() * 2.2 / (eta + 2); double s = rr.NextDouble() * 1.2 / (eta + 1); if (c < 0) continue; double N = (1 - c) * (eta + 2) + 2 * s * (eta + 1) + gam; double p = Psi(eta, s, c, K); cnt++; if (p > 0 && N >= 2) necF++; if (p <= 0) { double k = (2 - N) * eta; if (k > kmax) { kmax = k; worstEta = eta; } } } Console.WriteLine($"boundary scan: {cnt} cases; strong necessary condition (1-c)(eta+2)+2s(eta+1)+gamma<2 failed in {necF}; sup over Psi<=0 of (2-N-gamma)*eta = {kmax:F4} (at eta={worstEta:F2}); so N+gamma < 2 - kappa/eta with kappa >= that value is sufficient on this sample"); }
    foreach (var t in new[]{ (66922L, 66919L), (1051L, 1051L), (1066422L, 1066411L), (1085936136L, 1085936129L), (1108932736100L, 1108932736097L) }) { double eta = Math.Log2(t.Item1), Dl = Math.Log2(t.Item2); double s = eta - Dl, c = Math.Ceiling(Dl) - Dl, w = eta * eta + eta, K = Math.Ceiling(w); double N = (1 - c) * (eta + 2) + 2 * s * (eta + 1); Console.WriteLine($"m={t.Item1} B={t.Item2}: eta={eta:F6} s={s:E3} c={c:F6} gamma={K - w:F6} Psi={Psi(eta, s, c, K):F6} N={N:F4} (necessary: N<2) Lo={Lo(eta, s, c, K - w):F6}"); }
    foreach (var t in new[]{ (16.030193, 0.0, 0.9699, 0.0027), (16.0302, 0.0, 0.9699, 0.5), (40.0, 0.0, 0.99, 0.5), (5.0, 0.1, 0.5, 0.3) }) { double w = t.Item1 * t.Item1 + t.Item1; double K = w + t.Item4; Console.WriteLine($"eta={t.Item1} s={t.Item2} c={t.Item3} gamma={t.Item4}: Psi={Psi(t.Item1, t.Item2, t.Item3, K):F6} Ub={Ub(t.Item1, t.Item2, t.Item3, t.Item4):F6} Lo={Lo(t.Item1, t.Item2, t.Item3, t.Item4):F6}"); }
    var r = new Random(2026); double maxDiff = 0; long n = 0, psiPos = 0, necFail = 0, ubFail = 0, loFail = 0, loValid = 0, loPos = 0, monoFail = 0; double maxNec = -1, minNotPos = 1e9, maxLoGap = 0, maxUbGap = 0;
    double maxN_pos = -1e9; // max over Psi>0 of N = (1-c)(eta+2) + 2 s (eta+1)
    double minN_nonpos = 1e9; // min over Psi<=0 of N
    for (int i = 0; i < 3000000; i++) {
      double eta = 1.5 + r.NextDouble() * 80; double s = r.NextDouble() < 0.5 ? r.NextDouble() * 3.0 / (eta + 1) : r.NextDouble() * 1.0; double c = r.NextDouble(); double w = eta * eta + eta; double K = Math.Ceiling(w); double gam = K - w; if (i % 3 == 0) { K = Math.Ceiling(w) + r.Next(0, 3); gam = K - w; }
      double d = Direct(eta, s, c, K), p = Psi(eta, s, c, K); maxDiff = Math.Max(maxDiff, Math.Abs(d - p)); n++;
      double ub = Ub(eta, s, c, gam); if (p > ub + 1e-9) ubFail++; maxUbGap = Math.Max(maxUbGap, ub - p);
      double lo = Lo(eta, s, c, gam); if (!double.IsNaN(lo)) { loValid++; if (lo > p + 1e-12) loFail++; maxLoGap = Math.Max(maxLoGap, p - lo); if (lo > 0) loPos++; }
      double N = (1 - c) * (eta + 2) + 2 * s * (eta + 1);
      if (p > 0) { psiPos++; if (N >= 2) necFail++; if (N > maxN_pos) maxN_pos = N; } else if (N < minN_nonpos) minN_nonpos = N;
      // monotonicity in K
      if (i % 10 == 0) { double p1 = Psi(eta, s, c, K + 1); if (p1 > p + 1e-9) monoFail++; }
    }
    Console.WriteLine($"cases={n}: max |Direct - closed form| = {maxDiff:E2}");
    Console.WriteLine($"Psi > 0 in {psiPos} cases; necessary condition N=(1-c)(eta+2)+2s(eta+1) < 2 failed in {necFail}; max N over Psi>0 = {maxN_pos:F6}; min N over Psi<=0 = {minN_nonpos:F6}");
    Console.WriteLine($"upper bound Psi <= Ub violated in {ubFail} cases (max Ub - Psi = {maxUbGap:E3}); lower bound Lo <= Psi violated in {loFail} of {loValid} valid cases (max Psi - Lo = {maxLoGap:E3}); Lo > 0 (sufficient) in {loPos}");
    Console.WriteLine($"Psi nonincreasing in K violated in {monoFail} of {n / 10} cases");
  }
}
