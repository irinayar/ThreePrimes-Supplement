use strict; use warnings;
# normalised ratio r = bits/(x_S ln2 l^2) at the points (ell_R, bits) of the record file; fits r = 1 - kappa/l  and  r = a - kappa/l  (least squares) for l >= lmin
my ($file, $x, $lmin) = @ARGV; my $ln2 = log(2); my (@l, @r);
open my $h, '<', $file or die; while (<$h>) { next unless / j=(\d+) .*? bits=([0-9.]+) .*? ell=([0-9.]+) /; my ($j, $b, $e) = ($1, $2, $3); next if $e < $lmin; push @l, $e; push @r, $b / ($x * $ln2 * $e * $e); } close $h;
my $n = @l;
# fit r = 1 - kappa/l : kappa = sum((1-r)/l) / sum(1/l^2)
my ($num, $den) = (0, 0); for my $i (0 .. $n - 1) { $num += (1 - $r[$i]) / $l[$i]; $den += 1 / $l[$i] ** 2; } my $kappa = $num / $den;
my $sse = 0; for my $i (0 .. $n - 1) { $sse += ($r[$i] - (1 - $kappa / $l[$i])) ** 2; }
# fit r = a - k/l (two parameters)
my ($s1, $sx, $sxx, $sy, $sxy) = ($n, 0, 0, 0, 0); for my $i (0 .. $n - 1) { my $u = 1 / $l[$i]; $sx += $u; $sxx += $u * $u; $sy += $r[$i]; $sxy += $u * $r[$i]; }
my $slope = ($n * $sxy - $sx * $sy) / ($n * $sxx - $sx * $sx); my $a = ($sy - $slope * $sx) / $n; my $sse2 = 0; for my $i (0 .. $n - 1) { $sse2 += ($r[$i] - ($a + $slope / $l[$i])) ** 2; }
printf "n=%d ell>=%.1f: ratio from %.3f (ell=%.2f) to %.3f (ell=%.2f);  fit 1-kappa/l: kappa=%.2f rms %.3f;  free fit a - k/l: a=%.3f k=%.2f rms %.3f\n", $n, $lmin, $r[0], $l[0], $r[-1], $l[-1], $kappa, sqrt($sse / $n), $a, -$slope, sqrt($sse2 / $n);
