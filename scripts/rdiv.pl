use strict; use warnings; use Math::BigInt;
my ($Sp,@files)=@ARGV; my %inS=map{$_=>1}split /,/,$Sp; my @U;
for my $f(@files){ open my $h,'<',$f or die; while(my $l=<$h>){ $l=~s/\r//; if($l=~/ j=\d+ u=(\d+) /){ push @U,$1 } } close $h }
my %seen; @U=grep{!$seen{$_}++}@U; my $n=@U; my @R=grep{!$inS{$_}}(2,3,5,7,11,13);
print "S={$Sp}: $n records; r | k_j counts: ";
for my $r(@R){ my $c=0; for my $u(@U){ my $b=Math::BigInt->new($u); $c++ if $b->copy->bmod($r)->is_zero } printf "r=%d: %d (%.2f vs 1/r=%.2f)  ",$r,$c,$c/$n,1/$r }
print "\n";
