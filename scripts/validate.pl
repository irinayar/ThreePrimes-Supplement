use strict; use warnings; use Math::BigInt;
# usage: perl validate.pl records_file existing_u_file [existing_u_file ...]
my $rec = shift @ARGV; my (@u, @num, @den);
open my $h, '<', $rec or die "open $rec"; while (<$h>) { if (/ j=(\d+) u=(\d+) .*?delta_j=(\d+)\/(\d+)/) { my $j = $1; $u[$j] = Math::BigInt->new($2); $num[$j] = Math::BigInt->new($3); $den[$j] = Math::BigInt->new($4); } } close $h;
my $J = $#u; print "records read: $J\n";
my ($ok, $bad, $beyond, $n) = (0, 0, 0, 0);
for my $f (@ARGV) { open my $g, '<', $f or die "open $f"; while (<$g>) {
  next unless /delta=1\/(\d+): u=(\d+)\s/; my ($k, $uu) = (Math::BigInt->new($1), Math::BigInt->new($2)); $n++;
  my $found = 0; for my $j (1 .. $J) { if ($num[$j] * $k < $den[$j]) { $found = $j; last; } }
  if (!$found) { $beyond++; next; }
  if ($u[$found]->bcmp($uu) == 0) { $ok++; } else { $bad++; print "MISMATCH k=$k record j=$found u_rec=$u[$found] u_file=$uu\n" if $bad <= 5; }
} close $g; }
print "existing rows: $n, matched: $ok, mismatched: $bad, beyond the record list: $beyond\n";
