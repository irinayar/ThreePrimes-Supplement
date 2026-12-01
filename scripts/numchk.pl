use strict;
use warnings;
# Exact check of numbers printed in ThreePrimes. All integers stay below 2^53.
sub gcd { my ($a,$b)=@_; ($a,$b)=($b,$a%$b) while $b; $a }
sub P {    # returns (num, den) of P_p(k), exact
  my ($p,$k)=@_; $k = abs $k;
  my ($bn,$bd)=(0,1);
  for (my $n=1;;$n++) {
    my $q = $p**($n*$n);
    my $r = $k % $q; $r = $q-$r if 2*$r > $q;
    ($bn,$bd)=($r,$q) if $r*$bd > $bn*$q;
    last if $q > 2*$k && $n > 1;
  }
  my $g = $bn ? gcd($bn,$bd) : $bd; return ($bn/$g,$bd/$g);
}
sub fr { my @x = @_; "$x[0]/$x[1]" }
sub show { my ($label,$k,$s2,$exp)=@_;
  my $got = join(' ', fr(P(2,$k-$s2)), fr(P(3,$k)), fr(P(5,$k)));
  printf "%s k=%d: %s %s\n", $label, $k, $got, ($got eq $exp ? 'OK' : "EXPECTED $exp");
}
show('k* (D=2/27)', 2027505, 1, join(' ', fr(P(2,2027504)), fr(P(3,2027505)), fr(P(5,2027505))));
my $max = 0; for (fr(P(2,2027504)), fr(P(3,2027505)), fr(P(5,2027505))) { my ($a,$b)=split '/'; $max = $a/$b if $a/$b > $max }
printf "D(k*)=%.12f 2/27=%.12f %s\n", $max, 2/27, abs($max-2/27)<1e-15 ? 'OK' : 'DIFF';
show('273840', 273840, 0, '731/4096 7/27 18/125');
show('56385', 56385, 1, '143/1024 296/2187 27/125');
show('-15', -15, 1, '1/32 5/27 3/125');
show('1970640', 1970640, 0, '3/32 260/2187 3/125');
my @r = (fr(P(2,138750)), fr(P(3,138750)), fr(P(5,138750))); print "138750: @r (largest should be 1/8)\n";
# least positive k with all norms < 1/8
my $least;
K: for (my $k=1; $k<=2000000; $k++) {
  for my $p (2,3,5) {
    for (my $n=1;;$n++) {
      my $q = $p**($n*$n);
      my $x = $k % $q; $x = $q-$x if 2*$x > $q;
      next K unless 8*$x < $q;
      last if $q > 8*$k;
    }
  }
  $least=$k; last;
}
print "least k, radius 1/8: ", (defined $least ? $least : 'none up to 2e6'), " (article 1970640)\n";
# N_23(1/32) for S={2,11777}: multipliers s of 512 in the ball up to 64129
my @s;
for my $s (1..64129) {
  my $x = 512*$s; my $ok = 1;
  my $r = $x % 11777; $r = 11777-$r if 2*$r > 11777; $ok = 0 unless 32*$r < 11777;
  if ($ok) { for (my $n=1;;$n++) { my $q = 2**($n*$n); my $y = $x % $q; $y=$q-$y if 2*$y>$q; unless (32*$y<$q) {$ok=0; last} last if $q > 32*$x; } }
  if ($ok) { for my $n (2) { my $q = 11777**($n*$n); $ok = 0 unless 32*$x < $q; } }
  push @s,$s if $ok;
}
print "ball multipliers: @s (article 253,897,1150,1794,2047,64129)\n";
# counting constants
my $l2=log(2); my $l3=log(3); my $l5=log(5);
my $A = 1/sqrt($l2)+1/sqrt($l3)+1/sqrt($l5); my $B = sqrt(1/$l2+1/$l3+1/$l5);
printf "A=%.5f B=%.5f t(1/5)=%.4f Alog90=%.3f\n", $A, $B, $A*log(5)-$B*log(2.5), $A*log(90);
my $al = sqrt($l2/$l3); my $be = sqrt($l2/$l5);
printf "benchmark threshold %.5f (article 0.1922...)\n", 0.5*exp(-2*$l2/($al+$be));
