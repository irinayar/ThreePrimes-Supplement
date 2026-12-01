using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.RegularExpressions;
// Exact (integer) pigeonhole bounds for the multiples of D, compared with the exact least elements u_S(1/k) recorded in the supplement outputs.
class P {
  static double Log2Big(BigInteger x) { if (x <= 0) return double.NegativeInfinity; int sh = Math.Max(0, (int)x.GetBitLength() - 60); return sh + Math.Log2((double)(x >> sh)); }
  static int Forced(int p, long k) { int a = 0; while (BigInteger.Pow(p, 2 * a + 1) <= k) a++; return a; }
  // Pi(N0): weighted (box counts min(m, floor(mK/q)+1)) or uniform (m for every retained coordinate q <= mK)
  static BigInteger Pi(BigInteger N0, int[] S, int[] a, BigInteger D, long m, bool weighted) {
    BigInteger K = D * N0, mK = m * K, prod = 1;
    for (int i = 0; i < S.Length; i++) { for (int n = a[i] + 1; ; n++) { BigInteger q = BigInteger.Pow(S[i], n * n); if (q > mK) break; BigInteger B = weighted ? BigInteger.Min(m, mK / q + 1) : m; prod *= B; if (prod > (BigInteger.One << 400)) return prod; } }
    return prod;
  }
  static BigInteger LeastN0(int[] S, int[] a, BigInteger D, long m, bool weighted) { BigInteger N = 1; for (int it = 0; it < 10000; it++) { BigInteger P2 = Pi(N, S, a, D, m, weighted); if (P2 <= N) return N; N = P2; if (N > (BigInteger.One << 380)) return N; } return N; }
  static BigInteger DOf(int[] S, int[] a) { BigInteger D = 1; for (int i = 0; i < S.Length; i++) D *= BigInteger.Pow(S[i], a[i] * a[i]); return D; }
  // reference: Theorem 3.1 of v8 (real eta = log2 m, forced exponents)
  static (double L, double B) Thm(int[] S, long k) { double eta = Math.Log2(k); double g = S.Sum(p => 1 / Math.Sqrt(Math.Log2(p))); double aS = Math.Max(1, g * g); double alpha = 0, Dl = 0; foreach (int p in S) { int a = Forced(p, k); alpha += a; Dl += (double)a * a * Math.Log2(p); } double L = Math.Ceiling(aS * (eta * eta + eta) - 1e-9); double Q = eta * eta * g * g - 4 * (eta * alpha - Dl - eta); double ts = (eta * g + Math.Sqrt(Q)) / 2; double M = Math.Max(0, Math.Ceiling(ts * ts - eta - Dl - 1e-9)); return (L, Dl + M); }
  // heuristic H: least T with T * prod rho >= 1 (forced exponents)
  static double Heur(int[] S, int[] a, double lD, long m) {
    double lT = 0;
    for (int it = 0; it < 200; it++) {
      double lK = lD + lT; double f = 0;
      for (int i = 0; i < S.Length; i++) for (int n = a[i] + 1; ; n++) {
        double lq = n * n * Math.Log2(S[i]); if (lq > lK + Math.Log2(m) + 2) break; double rho;
        if (lq <= lK) rho = 2.0 / m; else { double r = Math.Pow(2, lK - lq); rho = r <= 1 - 1.0 / m ? 1.0 / (m * r) : (r - 1 + 2.0 / m) / r; }
        rho = Math.Min(1, rho); f += -Math.Log2(rho);
      }
      if (Math.Abs(f - lT) < 1e-9) break; lT = f;
    }
    return lT;
  }
  record Row(long k, double lu, double lT31, double lL, double lUu, double lUw, double lUwBest, double lH, double diag);
  static IEnumerable<string> ReadShared(string f) { using var sr = new StreamReader(new FileStream(f, FileMode.Open, FileAccess.Read, FileShare.ReadWrite)); string l; while ((l = sr.ReadLine()) != null) yield return l; }
  static void Main(string[] args) {
    if (args[0] == "scan") { var S = args[1].Split(',').Select(int.Parse).ToArray(); int hit = 0, tot = 0; for (long k = 4; k <= long.Parse(args[2]); k++) { long m = k; var a = S.Select(p => Forced(p, k)).ToArray(); var D = DOf(S, a); var N = LeastN0(S, a, D, m, false); var K = D * N; bool any = false; double lg = 0; for (int i = 0; i < S.Length; i++) for (int n = a[i] + 1; ; n++) { var q = BigInteger.Pow(S[i], n * n); if (q > K * m) break; if (q > K) { any = true; lg = Log2Big(q) - Log2Big(K); } } tot++; if (any) { hit++; if (hit <= 5) Console.WriteLine($"  k={k}: coordinate in (K, mK], log2(q/K)={lg:F2}, N_u={Log2Big(N):F1}, N_w={Log2Big(LeastN0(S, a, D, m, true)):F1}"); } } Console.WriteLine($"{hit} of {tot} k have a retained coordinate with q > K at the uniform fixed point"); return; }
    if (args[0] == "dbg") { var S = args[1].Split(',').Select(int.Parse).ToArray(); long k = long.Parse(args[2]); long m = k; var a = S.Select(p => Forced(p, k)).ToArray(); var D = DOf(S, a); foreach (bool w in new[]{ false, true }) { var N = LeastN0(S, a, D, m, w); var K = D * N; Console.WriteLine($"weighted={w}: a=[{string.Join(",", a)}] log2 D={Log2Big(D):F2} log2 N0={Log2Big(N):F2} log2 K={Log2Big(K):F2} log2 mK={Log2Big(K * m):F2}"); for (int i = 0; i < S.Length; i++) for (int n = a[i] + 1; n < a[i] + 14; n++) { var q = BigInteger.Pow(S[i], n * n); Console.WriteLine($"   p={S[i]} n={n} log2 q={Log2Big(q):F2} B={(w ? BigInteger.Min(m, K * m / q + 1) : (q <= K * m ? m : 1))}"); if (q > K * m * 8) break; } } return; }
    string dir = args[0]; int skippedW = 0;
    var files = new List<string> { Path.Combine(dir, "least_elements_pair_k2-40_with_bound_checks.txt"), Path.Combine(dir, "least_elements_pair_k25-100_full_run_earlier_program_version.txt"), Path.Combine(dir, "least_elements_triple_k2-24_with_bound_checks.txt") }; files.AddRange(args.Skip(1));
    var rx = new Regex(@"^S=\{([0-9,]+)\} delta=1/(\d+): u=(\d+)\s+D_S=(\d+)"); var data = new SortedDictionary<string, SortedDictionary<long, BigInteger>>();
    foreach (var f in files) foreach (var line in ReadShared(f)) { if (line.Contains("status=witness-only")) { skippedW++; continue; } var mt = rx.Match(line); if (!mt.Success) continue; string S = mt.Groups[1].Value; long k = long.Parse(mt.Groups[2].Value); if (!data.ContainsKey(S)) data[S] = new SortedDictionary<long, BigInteger>(); data[S][k] = BigInteger.Parse(mt.Groups[3].Value); }
    Console.WriteLine($"records: {data.Values.Sum(d => d.Count)}  (witness-only rows skipped: {skippedW})");
    long zeroCoords = 0, allCoords = 0; int viol = 0, vOrd = 0, wLess = 0; double wMaxGain = 0; var cases = new List<(string S, long k, double luTrue, double lw, double lu2, double lb)>();
    foreach (var kv in data) {
      var S = kv.Key.Split(',').Select(int.Parse).ToArray(); var rows = new List<Row>();
      foreach (var kk in kv.Value) {
        long k = kk.Key; BigInteger u = kk.Value; long m = k; var a = S.Select(p => Forced(p, k)).ToArray(); BigInteger D = DOf(S, a);
        BigInteger Nu = LeastN0(S, a, D, m, false), Nw = LeastN0(S, a, D, m, true); BigInteger Uu = D * Nu, Uw = D * Nw;
        BigInteger best = Uw; var ranges = S.Select((p, i) => Enumerable.Range(0, a[i] + 3).ToArray()).ToArray(); var idx = new int[S.Length];
        while (true) {
          var av = idx.Select((v, i) => ranges[i][v]).ToArray(); var Dv = DOf(S, av); var Nv = LeastN0(S, av, Dv, m, true); var Bv = Dv * Nv; if (Bv < best) best = Bv;
          int c = 0; while (c < S.Length) { idx[c]++; if (idx[c] < ranges[c].Length) break; idx[c] = 0; c++; } if (c == S.Length) break;
        }
        if (u > Uw) viol++; if (Uw < Uu) { wLess++; wMaxGain = Math.Max(wMaxGain, Log2Big(Uu) - Log2Big(Uw)); } if (!(Uw <= Uu)) vOrd++;
        var th = Thm(S, k); double lD = Log2Big(D); double lH = lD + Heur(S, a, lD, m);
        double sum = 0; int cnt = 0; int zeros = 0;
        for (int i = 0; i < S.Length; i++) for (int n = a[i] + 1; ; n++) { BigInteger q = BigInteger.Pow(S[i], n * n); if (q > m * u) break; BigInteger rem = u % q; BigInteger dist = BigInteger.Min(rem, q - rem); if (dist.IsZero) { zeros++; continue; } double lr = Log2Big(dist * m) - Log2Big(q); sum += -lr; cnt++; }
        rows.Add(new Row(k, Log2Big(u), th.B, th.L, Log2Big(Uu), Log2Big(Uw), Log2Big(best), lH, cnt > 0 ? sum / cnt : 0)); zeroCoords += zeros; allCoords += zeros + cnt;
      }
      var big = rows.Where(r => r.k >= 20).ToList(); if (big.Count == 0) big = rows;
      Console.WriteLine($"S={{{kv.Key}}}: n={rows.Count} (k>=20: {big.Count}); mean over k>=20 of (log2 bound - log2 u): Thm3.1 {big.Average(r => r.lT31 - r.lu):F1}, exact-uniform {big.Average(r => r.lUu - r.lu):F1}, exact-weighted {big.Average(r => r.lUw - r.lu):F1}, best-a weighted {big.Average(r => r.lUwBest - r.lu):F1}, heuristic H {big.Average(r => r.lH - r.lu):F1}; gain Thm3.1 -> weighted {big.Average(r => r.lT31 - r.lUw):F1} bits; mean log2(1/r) of the least element per coordinate {big.Average(r => r.diag):F2}");
      foreach (var r in rows.Where(r => kv.Key.Contains(',') && (r.k % 20 == 0 || r.k == rows.Last().k))) Console.WriteLine($"     k={r.k}: log2 u={r.lu:F2}  H={r.lH:F1} (H-u={r.lH - r.lu:+0.0;-0.0})  exact bound {r.lUu:F1}  Thm3.1 {r.lT31:F1}");
      var lr2 = rows.Last(); Console.WriteLine($"   last k={lr2.k}: log2 u={lr2.lu:F2}  Thm3.1 {lr2.lT31:F1}  L {lr2.lL:F0}  uniform {lr2.lUu:F1}  weighted {lr2.lUw:F1}  best-a {lr2.lUwBest:F1}  H {lr2.lH:F1}");
      foreach (var r in rows) cases.Add((kv.Key, r.k, r.lu, r.lUw, r.lUu, r.lT31));
    }
    Console.WriteLine($"coordinates of the least elements with q | u exactly (distance 0): {zeroCoords} of {allCoords}");
    Console.WriteLine($"weighted strictly smaller than uniform exact in {wLess} records (largest gain {wMaxGain:F2} bits)");
    Console.WriteLine($"u <= U_w violated in {viol} records; U_w <= U_u violated in {vOrd}; weighted <= Thm3.1 violated in {cases.Count(c => c.lw > c.lb + 1e-9)}; uniform exact <= Thm3.1 violated in {cases.Count(c => c.lu2 > c.lb + 1e-9)}");
    int tested = 0, failed = 0;
    foreach (var c in cases.Where(c => c.S.Contains(',') && c.k >= 4).OrderBy(c => c.S).ThenBy(c => c.k).Where((c, i) => i % 5 == 0).Take(120)) {
      var S = c.S.Split(',').Select(int.Parse).ToArray(); long k = c.k; long m = k; var a = S.Select(p => Forced(p, k)).ToArray(); BigInteger D = DOf(S, a); BigInteger N0 = LeastN0(S, a, D, m, true); BigInteger K = D * N0; if (N0 > 3000000 || N0 < 50) continue; if (tested >= 40) break;
      var coords = new List<BigInteger>(); for (int i = 0; i < S.Length; i++) for (int n = a[i] + 1; ; n++) { BigInteger q = BigInteger.Pow(S[i], n * n); if (q > m * K) break; coords.Add(q); }
      var seen = new Dictionary<string, long>(); long x1 = -1, y1 = -1;
      for (long x = 0; x <= (long)N0; x++) { var sb = new System.Text.StringBuilder(); foreach (var q in coords) { BigInteger r = (D * x) % q; sb.Append((r * m / q).ToString()).Append(','); } string key = sb.ToString(); if (seen.TryGetValue(key, out long x0)) { x1 = x0; y1 = x; break; } seen[key] = x; }
      bool ok = x1 >= 0;
      if (ok) { BigInteger kk = D * (y1 - x1); for (int i = 0; i < S.Length && ok; i++) for (int n = a[i] + 1; n < a[i] + 401; n++) { BigInteger q = BigInteger.Pow(S[i], n * n); if (q > 100 * m * K) break; BigInteger rem = kk % q; BigInteger dist = BigInteger.Min(rem, q - rem); if (dist * m >= q) { ok = false; break; } } }
      tested++; if (!ok) failed++; if (tested <= 12) Console.WriteLine($"  collision test S={{{c.S}}} k={k}: N0={N0}, points={N0 + 1}, collision found: {x1 >= 0}, P_S(k') < 1/m verified: {ok}");
    }
    Console.WriteLine($"collision tests: {tested} cases, {failed} failures");
  }
}
