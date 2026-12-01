// Tests of the packing inequality floor(R/mu)*mu^(c+1) <= m^c/T, of the half-count criterion,
// and comparison of the heights at which the sufficient conditions for N_r first hold.
// delta = 1/m, x = D*s, norm(s) = max(s/T, m*P_S(Ds)) for 0<s<T.
using System;
using System.Collections.Generic;
using System.Numerics;

var sets = new[] { new long[]{2,3}, new long[]{2,5}, new long[]{3,5} };
int[] rs = { 2, 3, 5, 7, 11 };
const long SMAX = 40_000_000;
long checks = 0, bad = 0, halfHits = 0, halfBad = 0;
double worstSlack = 0;

foreach (var S in sets)
for (int m = 2; m <= 9; m++)
{
    // forced exponents and D
    long D = 1;
    var qs = new List<(long q, long p, int n)>();
    var amap = new Dictionary<long,int>();
    foreach (var p in S)
    {
        int a = 0;
        while (true) { double v = Math.Pow(p, 2 * a + 1); if (v > m) break; a++; }   // least a with p^-(2a+1) < 1/m
        amap[p] = a;
        long pp = 1; for (int i = 0; i < a * a; i++) pp *= p;
        D *= pp;
    }
    // all retained moduli up to a safe size
    foreach (var p in S)
        for (int n = amap[p] + 1; ; n++)
        {
            BigInteger q = BigInteger.Pow(p, n * n);
            if (q > (BigInteger)m * D * SMAX * 4) break;
            qs.Add(((long)q, p, n));
        }
    qs.Sort((x, y) => x.q.CompareTo(y.q));
    // f(s) = P_S(Ds): as double, scanned once; remember record data
    var f = new float[SMAX];
    for (long s = 1; s < SMAX; s++)
    {
        long x = D * s; double best = 0;
        foreach (var (q, _, _) in qs)
        {
            if (q > 2 * x) { double v = (double)x / q; if (v > best) best = v; break; }
            long r = x % q; if (r > q - r) r = q - r;
            double w = (double)r / q; if (w > best) best = w;
        }
        f[s] = (float)best;
    }
    // true N_r/D
    var sr = new Dictionary<int,long>();
    foreach (var r in rs)
    {
        if (D % r == 0 || Array.IndexOf(S, (long)r) >= 0) continue;
        long found = -1;
        for (long s = 1; s < SMAX; s++) if (s % r != 0 && f[s] * m < 1 - 1e-6) { found = s; break; }
        sr[r] = found;
    }
    var firstOld = new Dictionary<int,long>();   // (c+1) r /2 * eps^-c
    long firstNew2 = -1, firstSharp = -1, firstHalf = -1;
    long prevT = 1;
    for (double Td = 2; Td < SMAX; Td = Math.Max(Td + 1, Td * 1.04))
    {
        long T = (long)Td; if (T == prevT) continue; prevT = T;
        int c = 0; foreach (var (q, _, _) in qs) if (q < (BigInteger)m * D * T) c++;
        // mu = lambda_1, eps = min P
        double mu = m, eps = 1; long smu = 0;
        for (long s = 1; s < T; s++)
        {
            double fs = f[s]; if (fs < eps) eps = fs;
            double nrm = Math.Max((double)s / T, m * fs);
            if (nrm < mu) { mu = nrm; smu = s; }
        }
        // R for each r
        foreach (var r in rs)
        {
            if (!sr.ContainsKey(r)) continue;
            double R = 1.0;                       // truncated at 1
            for (long s = 1; s < T; s++)
            {
                if (s % r == 0) continue;
                double nrm = Math.Max((double)s / T, m * (double)f[s]);
                if (nrm < R) R = nrm;
            }
            // floor(R/mu) mu^(c+1) <= m^c / T   (R truncated at 1 is still a valid check)
            if (mu < 1 && R >= mu)
            {
                double k = Math.Floor(R / mu * (1 - 1e-6));
                if (k >= 1)
                {
                    double lhs = Math.Log(k) + (c + 1) * Math.Log(mu);
                    double rhs = c * Math.Log(m) - Math.Log(T);
                    checks++; if (lhs > rhs + 1e-5) bad++;
                    if (lhs - rhs > worstSlack || checks == 1) worstSlack = lhs - rhs;
                }
            }
            // old criterion
            double oldRhs = Math.Log(0.5 * (c + 1) * r) - c * Math.Log(eps);
            if (!firstOld.ContainsKey(r) && eps > 0 && Math.Log(T) > oldRhs) firstOld[r] = T;
        }
        if (firstNew2 < 0 && mu < 1 && Math.Log(T) >= Math.Log(2) + c * Math.Log(m / mu)) firstNew2 = T;
        if (firstSharp < 0 && mu < 1 && (c + 1) * Math.Log(mu) + Math.Log(Math.Floor(1 / mu)) > c * Math.Log(m) - Math.Log(T)) firstSharp = T;
        // E_2(T) = sum_{|s|<T/2} (1-2|s|/T) prod_{retained q} (1-2m||Ds/q||)_+
        double E = 1.0;
        for (long s = 1; 2 * s < T; s++)
        {
            if (f[s] * 2 * m >= 1 + 1e-6) continue;     // some factor vanishes
            double w = 1 - 2.0 * s / T;
            long x = D * s;
            foreach (var (q, _, _) in qs)
            {
                if (q >= (BigInteger)m * D * T) break;
                long r0 = x % q; if (r0 > q - r0) r0 = q - r0;
                double fac = 1 - 2.0 * m * r0 / q; if (fac <= 0) { w = 0; break; }
                w *= fac;
            }
            E += 2 * w;
        }
        bool half = E < T / Math.Pow(2.0 * m, c) * (1 - 1e-9);
        if (half)
        {
            halfHits++;
            if (firstHalf < 0) firstHalf = T;
            foreach (var kv in sr) if (kv.Value < 0 || kv.Value >= T) halfBad++;
        }
        if (firstHalf > 0 && firstNew2 > 0 && T > 4 * firstHalf) break;
    }
    // C53 height: m^{c*}
    int cstar = 0;
    for (int c = 0; c < 60; c++)
    {
        BigInteger lim = (BigInteger)m * D * BigInteger.Pow(m, c);
        int count = 0; foreach (var p in S) for (int n = amap[p] + 1; BigInteger.Pow(p, n * n) <= lim; n++) count++;
        if (count <= c) { cstar = c; break; }
    }
    long s1 = -1; for (long s = 1; s < SMAX; s++) if (f[s] * m < 1 - 1e-6) { s1 = s; break; }
    string Show(long t) => t < 0 ? "-" : Math.Log2(t).ToString("F1");
    var olds = new List<string>(); var nrs = new List<string>();
    foreach (var kv in sr) { olds.Add(kv.Key + ":" + (firstOld.TryGetValue(kv.Key, out var o) ? Show(o) : "-")); nrs.Add(kv.Key + ":" + Show(kv.Value)); }
    Console.WriteLine($"S={{{S[0]},{S[1]}}} m={m} log2 values of s=x/D: u={Show(s1)} N_r[{string.Join(" ", nrs)}] c*log2m={cstar * Math.Log2(m):F1} T_half={Show(firstHalf)} T_sharp={Show(firstSharp)} T_new2={Show(firstNew2)} T_old[{string.Join(" ", olds)}]");
}
Console.WriteLine($"packing inequality: {checks} checks, {bad} violations, max lhs-rhs (natural log) {worstSlack:F4}");
Console.WriteLine($"half-count criterion held at {halfHits} (S,m,T); violations of N_r < DT: {halfBad}");
