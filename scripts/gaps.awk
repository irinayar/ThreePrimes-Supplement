/ j=[0-9]+ / && /at delta/ {
  match($0,/ j=[0-9]+/); j=substr($0,RSTART+3,RLENGTH-3)+0;
  match($0,/ bits=[0-9.]+/); b=substr($0,RSTART+6,RLENGTH-6)+0;
  match($0,/ ell=[0-9.]+/); eR=substr($0,RSTART+5,RLENGTH-5)+0;
  match($0,/log2\(Dm\^c\*\)=[0-9.]+/); c=substr($0,RSTART+12,RLENGTH-12)+0;
  match($0,/ m=[0-9]+/); m=substr($0,RSTART+3,RLENGTH-3);
  g=c-b; if (g<6 && j>=5) printf "  j=%d m=%s bits=%.2f log2bound=%.2f gap=%.2f ell_R=%.3f\n", j,m,b,c,g,eR;
}
