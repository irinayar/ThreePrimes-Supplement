# Claude, Tuesday 2026-12-08 (Phoenix): exact threshold D0 of always-good partial quotients (run inline; saved here unchanged).
from fractions import Fraction as F
src=open('bad_shift_exact.py').read().replace('\nmain()\n','\n')
ns={}; exec(compile(src,'bse','exec'),ns)
EPS=F(1,10**6)
r=F(1,5); mo=2
Lt=ns['ln_iv']((mo+r)/(1-r))[1]+EPS; Ut=ns['ln_iv']((1-r)/r)[0]-EPS
k=1
while not (k>1 and F((k+1)**2,k*k)<=Ut/Lt): k+=1
T=Ut/(k*k); print('k0',k,'T',float(T))
for p,pp in [(2,3),(2,5),(3,5)]:
    lp,lpp=ns['ln_iv'](F(p)),ns['ln_iv'](F(pp))
    Clo,Chi=ns['sqrt_iv'](lp[0]*lpp[0],lp[1]*lpp[1]); Chi*=2
    D0=int(Chi/T)+1
    print(p,pp,'D0',D0,'Chi/D0',float(Chi/D0),'< T', Chi/D0<T)
