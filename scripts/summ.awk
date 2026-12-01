/ j=[0-9]+ / && /at delta/ {
  match($0,/ j=[0-9]+/); j=substr($0,RSTART+3,RLENGTH-3);
  match($0,/ bits=[0-9.]+/); b=substr($0,RSTART+6,RLENGTH-6)+0;
  match($0,/ ell=[0-9.]+/); eR=substr($0,RSTART+5,RLENGTH-5)+0;
  match($0,/log2\(Dm\^c\*\)=[0-9.]+/); c=substr($0,RSTART+12,RLENGTH-12)+0;
  match($0,/log2\(D2\^M\)=[0-9.]+/); d=substr($0,RSTART+11,RLENGTH-11)+0;
  match($0,/ L=[0-9]+/); L=substr($0,RSTART+3,RLENGTH-3)+0;
  n++; gc=c-b; gd=d-b; gl=L-b; sc+=gc; sd+=gd; sl+=gl; if(n==1||gc<minc)minc=gc; if(n==1||gc>maxc)maxc=gc; if(gd<mind||n==1)mind=gd; if(b/eR/eR>maxr||n==1)maxr=b/eR/eR; r=b/eR/eR; if(j>=10){m++; sr+=r;}
  if (gc<0) neg++;
  if (j>=20) {k++; skc+=gc;}
  last=sprintf("j=%d bits=%.2f ell_R=%.3f gap_cnt=%.2f gap_D2M=%.2f gap_L=%.2f ratio u/bound_cnt=%.3f", j,b,eR,gc,gd,gl,b/c);
}
END { printf "records with bounds: %d; negative gap_cnt: %d; gap_cnt min %.2f max %.2f mean %.2f; mean over j>=20 %.2f; mean gap_D2M %.2f; mean gap_L %.2f; mean u/ell^2 (j>=10) %.3f\nlast: %s\n", n,neg+0,minc,maxc,sc/n,skc/k,sd/n,sl/n,sr/m,last }
