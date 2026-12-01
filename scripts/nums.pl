use strict; use warnings;
# every number quoted in the records paragraphs, from the record files
my $dir = $ARGV[0];
my %F = ('2,3'=>'records_S2-3.txt','2,5'=>'records_S2-5.txt','3,5'=>'records_S3-5.txt','2,7'=>'records_S2-7.txt','3,7'=>'records_S3-7.txt','5,7'=>'records_S5-7.txt','2,3,5'=>'records_S2-3-5.txt');
for my $S ('2,3','2,5','3,5','2,7','3,7','5,7','2,3,5') {
  my @p = split /,/, $S; my ($g,$G)=(0,0); for (@p) { my $l=log($_)/log(2); $g+=$l**-0.5; $G+=1/$l; }
  my $xln = @p==2 ? (($g+sqrt($g*$g-$G))/2)**2 : 0; my $xs = $xln/log(2);
  my $c = 0.5; # lower constant of TVGJ is not recomputed here
  open my $h,'<',"$dir/$F{$S}" or die "open $F{$S}";
  my (%seen,@rows,$maxj,$lastbits,$lastellj); my $clean=0; my @cleanj; my $gaps=0; my $neg=0; my $n=0; my (@L,@R,@RA); my ($gapsum,$gapsum20,$n20)=(0,0,0); my ($vp,$vptot)=(0,0); my %diff;
  my ($lg,$ll,$lb,$lr,$lrat);
  while (my $line=<$h>) { $line =~ s/\r//; next unless $line =~ / j=(\d+) u=(\d+) bits=([\d.]+) delta_j=(\d+)\/(\d+) ell_j=([\d.]+)/; my ($j,$u,$bits,$num,$den,$ellj)=($1,$2,$3,$4,$5,$6);
    next if $seen{$j}++; $maxj=$j; $lastbits=$bits; $lastellj=$ellj;
    if ($num eq '1') { $clean++; push @cleanj, "$den:$ellj"; }
    if ($line =~ /at delta_\{j-1\}: ell=([\d.]+) .*? log2\(Dm\^c\*\)=([\d.]+)/) { my ($l,$B)=($1,$2); next if $l<=0; $n++; my $gap=$B-$bits; $gapsum+=$gap; $neg++ if $gap < -0.005; if ($j>=20) { $gapsum20+=$gap; $n20++ }
      if ($xln) { my $r=$bits/($xln*$l*$l); push @L,$l; push @R,$r; } push @RA, [$l, $bits/$B]; ($lg,$ll,$lb,$lrat)=($gap,$l,$bits,$bits/$B); $lr = $xln ? $bits/($xln*$l*$l) : 0; }
  }
  printf "S={%s} records=%d last log2u=%.1f last ell_j=%.2f x_S=%.3f x_S ln2=%.3f clean=%d\n", $S, $maxj, $lastbits, $lastellj, $xs, $xln, $clean;
  printf "  rows with bounds=%d negative gaps=%d mean gap=%.1f ; last row: ell=%.2f log2u=%.1f gap=%.1f ratio=%.3f r=%.3f\n", $n, $neg, $gapsum/$n, $ll, $lb, $lg, $lrat, $lr;
  my @t = grep { $_->[0] >= 10 } @RA; if (@t) { my ($s,$mn,$mx)=(0,9,0); for (@t) { $s+=$_->[1]; $mn=$_->[1] if $_->[1]<$mn; $mx=$_->[1] if $_->[1]>$mx } printf "  ratio ell>=10: mean %.3f range %.3f-%.3f rows %d\n", $s/@t, $mn, $mx, scalar @t; }
  if ($xln) { for my $lim (6,10) { my @i = grep { $L[$_] >= $lim } 0..$#L; my ($a,$b)=(0,0); for my $i (@i) { $a+=(1-$R[$i])/$L[$i]; $b+=1/$L[$i]**2 } my $k=$a/$b; my $ss=0; $ss+=($R[$_]-1+$k/$L[$_])**2 for @i;
      my ($N,$sx,$sy,$sxx,$sxy)=(scalar @i,0,0,0,0); for my $i (@i) { my $u=1/$L[$i]; $sx+=$u; $sy+=$R[$i]; $sxx+=$u*$u; $sxy+=$u*$R[$i] } my $sl=($N*$sxy-$sx*$sy)/($N*$sxx-$sx*$sx); my $ic=($sy-$sl*$sx)/$N;
      printf "  ell>=%d: kappa=%.2f rms=%.3f ; free a=%.3f (n=%d)\n", $lim, $k, sqrt($ss/$N), $ic, $N; } }
  print "  clean (den:ell_j): @cleanj\n";
}
