use strict; use warnings; use Math::BigInt;
my $f = shift; my @c;
open my $h, '<', $f or die; while (<$h>) { next unless / j=(\d+) u=\d+ bits=([0-9.]+) delta_j=(\d+)\/(\d+) ell_j=([0-9.]+) .*? p=(\d+) n=(\d+) res=(-?\d+)/ or next; my ($j,$b,$dn,$dd,$ell,$p,$n,$res)=($1,$2,$3,$4,$5,$6,$7,$8); next unless $dn eq '1'; my $x = Math::BigInt->new($dd); my $e = 0; my $pp = Math::BigInt->new($p); while ($x->bcmp(1) > 0 && $x->copy->bmod($pp)->is_zero) { $x->bdiv($pp); $e++; } push @c, sprintf("j=%d p=%d delta=1/%s^%d ell=%.4f bits=%.1f", $j,$p,$p,$e,$ell,$b) if $x->bcmp(1)==0; } close $h;
print scalar(@c), " clean records (delta_j = 1/p^m):\n  ", join("\n  ", @c), "\n";
