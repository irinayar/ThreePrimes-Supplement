use strict; use warnings; use Math::BigInt;
# structure analysis of the records: perl struct.pl records_file
my $f = shift; my @rows;
open my $h, '<', $f or die; while (<$h>) {
  next unless / j=(\d+) u=(\d+) bits=([0-9.]+) delta_j=(\d+)\/(\d+) ell_j=([0-9.]+) \| at delta_\{j-1\}: ell=([0-9.]+) .*? arg=(\d+)\^(\d+) p=(\d+) n=(\d+) res=(-?\d+) v=\(([0-9,]+)\) a_prev=\(([0-9,]+)\) a_cur=\(([0-9,]+)\)/ or next;
  push @rows, { j=>$1, u=>$2, bits=>$3, dn=>$4, dd=>$5, ellL=>$6, ellR=>$7, q=>$8, n2=>$9, p=>$10, n=>$11, res=>$12, v=>[split /,/, $13], ap=>[split /,/, $14], ac=>[split /,/, $15] };
} close $h;
my $N = @rows; print "records with detail: $N\n";
# which prime and n relative to the forced exponent a_cur of the attaining prime
my %cnt; my %cntp; my $tot = 0; my @rr; my %vcmp;
for my $r (@rows) {
  my @S = (); { my %s; $s{$_}=1 for ($r->{p}); }
  my $pi = undef; # index of the prime among the primes of the file: determined by the order of v list and p value via order of first appearance
  $r->{raw} = Math::BigInt->new($r->{res})->babs;
}
# primes of the set: read from the first line
open my $h2, '<', $f or die; my $first = <$h2>; close $h2; $first =~ /S=\{([0-9,]+)\}/; my @P = split /,/, $1;
my %pidx; $pidx{$P[$_]} = $_ for 0 .. $#P;
my (%dn, %nn);
for my $r (@rows) {
  my $i = $pidx{$r->{p}}; my $ac = $r->{ac}[$i]; my $ap = $r->{ap}[$i]; my $v = $r->{v}[$i];
  my $dnn = $r->{n} - $ac; $dn{"p=$r->{p}: n - a_cur = $dnn"}++;
  my $dnp = $r->{n} - $ap; $nn{"p=$r->{p}: n - a_prev = $dnp"}++;
  $vcmp{ ($v == $ac*$ac ? "v_p(k) = a_cur^2" : ($v > $ac*$ac ? "v_p(k) > a_cur^2" : "v_p(k) < a_cur^2")) }++;
  # the reduced numerator r' = |res| / p^(v_p(res))
  my $x = $r->{raw}->copy; my $e = 0; my $pp = Math::BigInt->new($r->{p}); while (!$x->is_zero && $x->copy->bmod($pp)->is_zero) { $x->bdiv($pp); $e++; }
  $r->{rprime} = $x->bstr; $r->{e} = $e;
}
print "\nn - a_p(delta_j) for the attaining prime p (a_cur = forced exponent of delta_j):\n"; print "  $_: $dn{$_}\n" for sort keys %dn;
print "\nn - a_p(delta_{j-1}):\n"; print "  $_: $nn{$_}\n" for sort keys %nn;
print "\nv_p(k_j) vs a_p(delta_j)^2:\n"; print "  $_: $vcmp{$_}\n" for sort keys %vcmp;
my %rp; $rp{ length($_->{rprime}) > 3 ? "large" : $_->{rprime} }++ for @rows;
print "\nreduced numerator r' = |res|/p^(v_p(res)) (small values listed, 'large' if more than 3 digits):\n"; print "  r'=$_: $rp{$_}\n" for sort { ($a eq 'large' ? 1e9 : $a) <=> ($b eq 'large' ? 1e9 : $b) } keys %rp;
# exponent of the denominator of delta_j: delta_j = r'/p^(n^2 - e) ; compare with ell_j
my @sh; for my $r (@rows) { my $m = $r->{n2} - $r->{e}; push @sh, sprintf("j=%d p=%d q-exp=%d e=%d r'=%s den-exp=%d ell_j=%.3f", $r->{j}, $r->{p}, $r->{n2}, $r->{e}, $r->{rprime}, $m, $r->{ellL}); }
print "\nfirst 25 and last 15 records (j, p, exponent n^2 of q, e = v_p(res), r', denominator exponent of delta_j, ell_j):\n"; print "  $_\n" for @sh[0 .. 24]; print "  ...\n"; print "  $_\n" for @sh[($N > 15 ? $N - 15 : 0) .. $N - 1];
# plateau lengths in ell and clustering near integers
my @pl; for my $r (@rows) { push @pl, $r->{ellL} - $r->{ellR}; }
my ($mn, $mx, $sm) = (1e9, 0, 0); for (@pl) { $mn = $_ if $_ < $mn; $mx = $_ if $_ > $mx; $sm += $_; } printf "\nplateau length in ell: min %.4f max %.4f mean %.4f (n=%d)\n", $mn, $mx, $sm / @pl, scalar @pl;
my %frac; for my $r (@rows) { my $x = $r->{ellL}; my $fr = $x - int($x); my $b = int($fr * 10); $frac{$b}++; } print "fractional part of ell_j in tenths: ", join(" ", map { "$_:" . ($frac{$_} // 0) } 0 .. 9), "\n";
my %fr2; for my $r (@rows) { my $x = $r->{ellR}; my $d = abs($x - sprintf("%.0f", $x)); $fr2{ $d < 0.01 ? "ell_{j-1} within 0.01 of an integer" : ($d < 0.1 ? "within 0.1" : "other") }++; } print "ell_{j-1} near integers: ", join("; ", map { "$_ = $fr2{$_}" } sort keys %fr2), "\n";
# log-ratios
my ($lk, $ld) = (0, 0); my @lr; for my $i (1 .. $N - 1) { push @lr, $rows[$i]{bits} - $rows[$i-1]{bits}; } @lr = sort { $a <=> $b } @lr; printf "increments of log2 u between records: min %.2f median %.2f max %.2f\n", $lr[0], $lr[@lr/2], $lr[-1];
