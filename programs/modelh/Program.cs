using System; using System.Collections.Generic; using System.IO; using System.Linq; using System.Text.RegularExpressions;
// independence model H at the exact points of the records: predicted log2 u (forced exponents of delta_{j-1}, m = ceil(1/delta_{j-1})) against the exact record
class P {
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
  static void Main(string[] args) {
    var rx = new Regex(@"^S=\{([0-9,]+)\} j=(\d+) u=\d+ bits=([0-9.]+) .*? \| at delta_\{j-1\}: ell=([0-9.]+) m=(\d+) .*? a_prev=\(([0-9,]+)\)");
    var rows = new List<(int j, double bits, double ell, double err)>(); int[] S = null;
    foreach (var f in args) foreach (var line in File.ReadLines(f)) {
      var mt = rx.Match(line); if (!mt.Success) continue; S = mt.Groups[1].Value.Split(',').Select(int.Parse).ToArray(); int j = int.Parse(mt.Groups[2].Value); double bits = double.Parse(mt.Groups[3].Value); double ell = double.Parse(mt.Groups[4].Value); long m = long.Parse(mt.Groups[5].Value);
      int[] a = mt.Groups[6].Value.Split(',').Select(int.Parse).ToArray(); double lD = 0; for (int i = 0; i < S.Length; i++) lD += (double)a[i] * a[i] * Math.Log2(S[i]);
      double lH = lD + Heur(S, a, lD, m); rows.Add((j, bits, ell, lH - bits));
    }
    Console.WriteLine($"records compared: {rows.Count}");
    void Stat(string name, IEnumerable<(int j, double bits, double ell, double err)> q) { var l = q.ToList(); if (l.Count == 0) return; double mean = l.Average(r => r.err); double rms = Math.Sqrt(l.Average(r => r.err * r.err)); double sd = Math.Sqrt(l.Average(r => (r.err - mean) * (r.err - mean))); Console.WriteLine($"{name}: n={l.Count} mean error {mean:+0.00;-0.00} bits, sd {sd:F2}, rms {rms:F2}, min {l.Min(r => r.err):F1}, max {l.Max(r => r.err):F1}; mean relative error {l.Average(r => r.err / r.bits) * 100:+0.0;-0.0} %"); }
    Stat("all", rows); Stat("ell >= 5", rows.Where(r => r.ell >= 5)); Stat("5 <= ell < 8", rows.Where(r => r.ell >= 5 && r.ell < 8)); Stat("8 <= ell < 11", rows.Where(r => r.ell >= 8 && r.ell < 11)); Stat("11 <= ell < 14", rows.Where(r => r.ell >= 11 && r.ell < 14)); Stat("ell >= 14", rows.Where(r => r.ell >= 14));
  }
}
