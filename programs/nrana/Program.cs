using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.RegularExpressions;
class P {
  static double L2(BigInteger x) { if (x <= 0) return double.NegativeInfinity; int sh = Math.Max(0, (int)x.GetBitLength() - 60); return sh + Math.Log2((double)(x >> sh)); }
  static int Forced(int p, long k) { int a = 0; while (BigInteger.Pow(p, 2 * a + 1) <= k) a++; return a; }
  static BigInteger Pi(BigInteger N0, int[] S, int[] a, BigInteger D, long m) { BigInteger K = D * N0, mK = m * K, prod = 1; for (int i = 0; i < S.Length; i++) for (int n = a[i] + 1; ; n++) { var q = BigInteger.Pow(S[i], n * n); if (q > mK) break; prod *= m; if (prod > (BigInteger.One << 600)) return prod; } return prod; }
  static BigInteger LeastN0(int[] S, int[] a, BigInteger D, long m) { BigInteger N = 1; for (int it = 0; it < 10000; it++) { var P2 = Pi(N, S, a, D, m); if (P2 <= N) return N; N = P2; } return N; }
  static IEnumerable<string> ReadShared(string f) { using var sr = new StreamReader(new FileStream(f, FileMode.Open, FileAccess.Read, FileShare.ReadWrite)); string l; while ((l = sr.ReadLine()) != null) yield return l; }
  static void Main(string[] args) {
    var rxLine = new Regex(@"^S=\{([0-9,]+)\} delta=1/(\d+): u=(\d+)\s+D_S=(\d+)"); var rxR = new Regex(@"\| r=(\d+): (?:N=(\d+) rank=(\d+)|N>(\d+))");
    var stats = new Dictionary<string, List<(long k, double lu, double lN, double lU, int rank, bool rdivu, bool lower, double lNlow)>>();
    foreach (var f in args) foreach (var line in ReadShared(f)) {
      var m = rxLine.Match(line); if (!m.Success) continue; string S = m.Groups[1].Value; long k = long.Parse(m.Groups[2].Value); var u = BigInteger.Parse(m.Groups[3].Value); var D = BigInteger.Parse(m.Groups[4].Value);
      var Sa = S.Split(',').Select(int.Parse).ToArray(); var a = Sa.Select(p => Forced(p, k)).ToArray(); var U = D * LeastN0(Sa, a, D, k);
      foreach (Match rm in rxR.Matches(line)) { int r = int.Parse(rm.Groups[1].Value); string key = $"{{{S}}} r={r}"; if (!stats.ContainsKey(key)) stats[key] = new();
        bool low = rm.Groups[4].Success; BigInteger N = low ? BigInteger.Parse(rm.Groups[4].Value) : BigInteger.Parse(rm.Groups[2].Value); int rank = low ? 0 : int.Parse(rm.Groups[3].Value);
        stats[key].Add((k, L2(u), low ? 0 : L2(N), L2(U), rank, u % r == 0, low, low ? L2(N) : 0)); }
    }
    foreach (var kv in stats) {
      var l = kv.Value; var ok = l.Where(x => !x.lower).ToList(); int rdiv = l.Count(x => x.rdivu); var big = ok.Where(x => x.rdivu).ToList();
      Console.WriteLine($"{kv.Key}: n={l.Count} k={l.Min(x => x.k)}..{l.Max(x => x.k)}; r|u in {rdiv}; N found in {ok.Count}, only a lower bound in {l.Count(x => x.lower)}; N=u in {ok.Count(x => !x.rdivu)}");
      if (big.Count > 0) Console.WriteLine($"    among r|u: max log2(N/u) = {big.Max(x => x.lN - x.lu):F2}, mean {big.Average(x => x.lN - x.lu):F2}; max rank {big.Max(x => x.rank)}; N > U (exact counting bound) in {big.Count(x => x.lN > x.lU + 1e-9)}; max log2(N/U) = {big.Max(x => x.lN - x.lU):F2}");
      var lows = l.Where(x => x.lower).ToList(); if (lows.Count > 0) Console.WriteLine($"    lower-bound rows: N > bound with log2(bound/u) as large as {lows.Max(x => x.lNlow - x.lu):F1}, bound vs U: min log2(U) - log2(bound) = {lows.Min(x => x.lU - x.lNlow):F1}");
      foreach (var x in ok.Where(x => x.k >= 10).OrderByDescending(x => x.lN - x.lU).Take(2)) Console.WriteLine($"      closest to U (k>=10): k={x.k}: log2 u={x.lu:F1} log2 N={x.lN:F2} log2 U={x.lU:F2} log2(N/U)={x.lN - x.lU:F2} rank={x.rank} r|u={x.rdivu}");
      foreach (var x in big.OrderByDescending(x => x.lN - x.lu).Take(3)) Console.WriteLine($"      k={x.k}: log2 u={x.lu:F1} log2 N={x.lN:F1} log2 U={x.lU:F1} rank={x.rank}");
    }
  }
}
