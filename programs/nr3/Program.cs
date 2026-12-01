// (1) H(delta)/D = least s at which gcd of the s of ball elements Ds (P_S<1/m) becomes 1, vs m^{c*}.
// (2) theta(T) = (E_2(T)-1) / (T/(2(2m)^c)) : the half-count criterion needs E_2 < T/(2m)^c.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Numerics;
var sets = new[] { new long[]{2,3}, new long[]{2,5}, new long[]{3,5} };
static long Gcd(long a, long b) { while (b != 0) { (a, b) = (b, a % b); } return a; }
var clock = Stopwatch.StartNew();
foreach (var S in sets)
{
    int done = 0, over = 0, fail = 0; double worst = -1e9; int worstM = 0; var thetas = new List<string>();
    int mLast = 1;
    for (int m = 2; m <= 60 && clock.Elapsed.TotalSeconds < 150 * (Array.IndexOf(sets, S) + 1) / 1.0; m++)
    {
        long D = 1; var amap = new Dictionary<long,int>();
        foreach (var p in S) { int a = 0; while (Math.Pow(p, 2 * a + 1) <= m) a++; amap[p] = a; for (int i = 0; i < a * a; i++) D *= p; }
        var qs = new List<long>();
        foreach (var p in S) for (int n = amap[p] + 1; ; n++) { var q = BigInteger.Pow(p, n * n); if (q > long.MaxValue / 4) break; qs.Add((long)q); }
        qs.Sort();
        int cstar = 0;
        for (int c = 0; c < 80; c++)
        {
            BigInteger lim = (BigInteger)m * D * BigInteger.Pow(m, c); int count = 0;
            foreach (var p in S) for (int n = amap[p] + 1; BigInteger.Pow(p, n * n) <= lim; n++) count++;
            if (count <= c) { cstar = c; break; }
        }
        bool Ball(long s)
        {
            long x = D * s;
            foreach (var q in qs)
            {
                long r = x % q; if (r > q - r) r = q - r;
                if ((Int128)r * m >= q) return false;
                if (q > (Int128)x * m) break;
            }
            return true;
        }
        long g = 0, H = -1, u = -1;
        for (long s = 1; s < 60_000_000; s++) if (Ball(s)) { if (u < 0) u = s; g = Gcd(g, s); if (g == 1) { H = s; break; } }
        if (H < 0) break;
        done++; mLast = m;
        double lg = Math.Log2(H), bound = cstar * Math.Log2(m);
        if (H > Math.Pow(m, cstar) * (1 + 1e-9)) { fail++; }
        if (m >= 10 && lg - bound > worst) { worst = lg - bound; worstM = m; }
        if (m <= 9)
        {
            var line = $"  m={m} theta:";
            foreach (int e in new[] { 16, 20, 23 })
            {
                long T = 1L << e; int c = 0; foreach (var q in qs) if (q < (Int128)m * D * T) c++;
                double E = 1;
                for (long s = 1; 2 * s < T; s++)
                {
                    long x = D * s; double w = 1 - 2.0 * s / T;
                    for (int i = 0; i < c; i++) { long q = qs[i]; long r = x % q; if (r > q - r) r = q - r; double fac = 1 - 2.0 * m * r / q; if (fac <= 0) { w = 0; break; } w *= fac; }
                    E += 2 * w;
                }
                double baseT = T / (2 * Math.Pow(2.0 * m, c));
                line += $" T=2^{e} c={c} base={baseT:G3} theta={(E - 1) / baseT:F2};";
            }
            thetas.Add(line);
        }
    }
    Console.WriteLine($"S={{{S[0]},{S[1]}}}: H computed for m=2..{mLast} ({done} values); H>D*m^c* in {fail} of them; max log2(H/(D m^c*)) for m>=10: {worst:F2} at m={worstM}");
    foreach (var t in thetas) Console.WriteLine(t);
}
Console.WriteLine($"{clock.Elapsed.TotalSeconds:F0} s");
