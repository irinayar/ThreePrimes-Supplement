using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;

// 256-bit fixed-point check of the sharp comparison near m ~ 2^(n^2): for m = 2^(n^2) + off, the 14 largest primes <= m (a_p = 1), all subsets of sizes n-1..n+2,
// eta = log2 m (and optionally eta = log2 m + t for a few t). Computes Delta + M - L exactly enough (error ~ 2^-240) and compares with the family formula -(c*eta - Delta).
class P {
  const int PREC = 256;
  static readonly BigInteger F = BigInteger.One << PREC;
  static BigInteger ISqrt(BigInteger n) { if (n.IsZero) return 0; int bl = (int)n.GetBitLength(); BigInteger x = BigInteger.One << ((bl + 1) / 2); while (true) { BigInteger y = (x + n / x) >> 1; if (y >= x) return x; x = y; } }
  static BigInteger SqrtFP(BigInteger x) => ISqrt(x * F);
  static BigInteger Log2FP(BigInteger x) {
    int k = (int)x.GetBitLength() - 1; BigInteger r = (x << PREC) >> k; BigInteger res = (BigInteger)k << PREC;
    for (int i = 1; i <= PREC; i++) { r = (r * r) >> PREC; if (r >= (F << 1)) { r >>= 1; res |= BigInteger.One << (PREC - i); } }
    return res;
  }
  static bool IsPrime(BigInteger n) {
    if (n < 2) return false;
    foreach (int p in new[]{ 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53 }) { if (n % p == 0) return n == p; }
    BigInteger d = n - 1; int s = 0; while (d.IsEven) { d >>= 1; s++; }
    foreach (int a in new[]{ 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53 }) {
      BigInteger x = BigInteger.ModPow(a, d, n); if (x == 1 || x == n - 1) continue; bool comp = true;
      for (int r = 1; r < s; r++) { x = BigInteger.ModPow(x, 2, n); if (x == n - 1) { comp = false; break; } }
      if (comp) return false;
    }
    return true;
  }
  static double ToDouble(BigInteger fp) => (double)fp / (double)F;
  static BigInteger CeilFP(BigInteger y) { if (y <= 0) return 0; return (y + F - 1) / F; } // integer
  static void Main(string[] args) {
    int[] ns = args.Length > 0 ? args.Select(int.Parse).ToArray() : new[]{ 3, 4, 5, 6, 7, 8, 9 };
    foreach (int n0 in ns) {
      int W = n0 <= 6 ? 150 : (n0 == 7 ? 150 : 900);
      BigInteger center = BigInteger.One << (n0 * n0); var cache = new System.Collections.Concurrent.ConcurrentDictionary<BigInteger, bool>();
      double bestExc = -1e9; string bestArg = ""; double bestRatio = 0; long tested = 0, viol = 0; object lk = new object();
      double maxRatioDev = 0; string devArg = "";
      Parallel.For(-W, 1, off => {
        BigInteger m = center + off; var win = new List<BigInteger>();
        for (BigInteger q = m; win.Count < 14 && q > 2; q--) { bool pr = cache.GetOrAdd(q, IsPrime); if (pr) win.Add(q); }
        BigInteger eta = Log2FP(m); int n = win.Count; var lam = win.Select(Log2FP).ToArray(); var inv = lam.Select(l => (F * F) / SqrtFP(l)).ToArray();
        double lBest = -1e9; string lArg = ""; long lt = 0, lv = 0; double lDev = 0; string lDevArg = "";
        for (int mask = 1; mask < (1 << n); mask++) {
          int c = 0; BigInteger A = 0, Dl = 0; for (int i = 0; i < n; i++) if ((mask >> i & 1) == 1) { c++; A += inv[i]; Dl += lam[i]; }
          if (c < n0 - 1 || c > n0 + 2) continue;
          BigInteger e2 = (eta * eta) >> PREC; BigInteger A2 = (A * A) >> PREC; BigInteger aS = BigInteger.Max(F, A2);
          BigInteger Qt = ((e2 * A2) >> PREC) - 4 * (eta * c - Dl - eta); if (Qt < 0) Qt = 0;
          BigInteger ts = (((eta * A) >> PREC) + SqrtFP(Qt)) / 2; BigInteger t2 = (ts * ts) >> PREC;
          BigInteger y = t2 - eta - Dl; BigInteger M = CeilFP(y);
          BigInteger Lval = ((aS * e2 >> PREC) + (aS * eta >> PREC)); BigInteger L = (Lval + F - 1) / F;
          BigInteger exc = Dl + (M << PREC) - (L << PREC); double excD = ToDouble(exc); lt++; if (exc > 0) lv++;
          BigInteger slack = eta * c - Dl; // sum log2(m/p) (>= 0)
          if (excD > lBest) { lBest = excD; lArg = $"off={off} c={c} mask={mask} excess={excD:E6} slack={ToDouble(slack):E6} aS={ToDouble(aS):F6} M={M} L={L}"; }
          if (slack > 0 && excD < 0) { double ratio = excD / (-ToDouble(slack)); if (Math.Abs(ratio - 1) > lDev) { lDev = Math.Abs(ratio - 1); lDevArg = $"off={off} c={c} excess/(-slack)={ratio:F6}"; } }
        }
        lock (lk) { tested += lt; viol += lv; if (lBest > bestExc) { bestExc = lBest; bestArg = lArg; } if (lDev > maxRatioDev) { maxRatioDev = lDev; devArg = lDevArg; } }
      });
      Console.WriteLine($"n={n0}: offsets +-{W}, tested={tested} violations(excess>0)={viol}; max excess = {bestExc:E6} at {bestArg}");
    }
  }
}
