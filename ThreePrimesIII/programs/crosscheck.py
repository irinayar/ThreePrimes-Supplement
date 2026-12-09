# Claude, Tuesday 2026-12-08 (Phoenix): floating cross-check of the three bad blocks on a 61 x 61 grid of the box (run inline; saved here unchanged).
import math
from cf_window_stages import good_merged
def check(p,pp,D,LMAX=15,G=60):
    C=2*math.sqrt(math.log(p)*math.log(pp)); r=0.2; mo=2
    Lt,Ut=math.log((mo+r)/(1-r)),math.log((1-r)/r)
    mg=good_merged(Lt,Ut)
    ing=lambda z: any(a-1e-6<z<b+1e-6 for a,b in mg)
    lo,hi=1/(max(D)+1),1/min(D); bad=0; tot=0
    for d in D:
        for i in range(G+1):
            for j in range(G+1):
                x=lo+(hi-lo)*i/G; y=lo+(hi-lo)*j/G; tot+=1
                g=ing(C/(d+x+y)) or any(ing(C*(m+l*x)*abs(m-l*(d+y))/(d+x+y)) for l in range(1,LMAX+1) for m in range(l*(d+1)+1) if math.gcd(m,l)==1)
                bad+= not g
    return bad,tot
for p,pp,D in [(2,3,[16,17,18,19]),(2,5,[19,20,21,22]),(3,5,[24,25,26,27])]: print(p,pp,D,check(p,pp,D))
