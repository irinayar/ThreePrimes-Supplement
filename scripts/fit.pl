use strict; use warnings;
# least-squares fit  bits = a*l^2 + b*l + c  on the points (ell_R, bits) of the records j >= jmin, for one records file
my ($file, $lmin, $lmax) = @ARGV; my (@l, @y);
open my $h, '<', $file or die; while (<$h>) { next unless / j=(\d+) .*? bits=([0-9.]+) .*? ell=([0-9.]+) /; my ($b, $e) = ($2, $3); next if $e < $lmin || $e > $lmax; push @l, $e; push @y, $b; } close $h;
my $n = @l; die "too few points" if $n < 4;
sub solve3 { my @m = @_; for my $i (0 .. 2) { my $p = $i; for my $r ($i + 1 .. 2) { $p = $r if abs($m[$r][$i]) > abs($m[$p][$i]); } @m[$i, $p] = @m[$p, $i]; for my $r ($i + 1 .. 2) { my $f = $m[$r][$i] / $m[$i][$i]; $m[$r][$_] -= $f * $m[$i][$_] for $i .. 3; } } my @x; for (my $i = 2; $i >= 0; $i--) { my $s = $m[$i][3]; $s -= $m[$i][$_] * $x[$_] for $i + 1 .. 2; $x[$i] = $s / $m[$i][$i]; } return @x; }
my @S; for my $p (0 .. 4) { $S[$p] = 0; $S[$p] += $_ ** $p for @l; } my @T; for my $p (0 .. 2) { $T[$p] = 0; $T[$p] += $y[$_] * $l[$_] ** $p for 0 .. $n - 1; }
my @a = solve3([$S[4], $S[3], $S[2], $T[2]], [$S[3], $S[2], $S[1], $T[1]], [$S[2], $S[1], $S[0], $T[0]]);
my $sse = 0; for my $i (0 .. $n - 1) { my $f = $a[0] * $l[$i] ** 2 + $a[1] * $l[$i] + $a[2]; $sse += ($y[$i] - $f) ** 2; }
# also pure ratio statistics
my ($rmin, $rmax) = (1e9, 0); my $rl = 0; for my $i (0 .. $n - 1) { my $r = $y[$i] / $l[$i] ** 2; $rmin = $r if $r < $rmin; $rmax = $r if $r > $rmax; $rl = $r; }
printf "n=%d  ell in [%.2f,%.2f]  fit bits = %.4f l^2 + %.4f l + %.3f   rms %.2f bits   bits/l^2: min %.3f max %.3f last %.3f\n", $n, $l[0], $l[-1], $a[0], $a[1], $a[2], sqrt($sse / $n), $rmin, $rmax, $rl;
