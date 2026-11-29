"use strict";
// Independent exact-integer verification of the third-prime counterexample.
function compute(){
  const D=512n, q=11777n, m=32n, r=23n, smax=64129n, xmax=D*smax;
  const distanceNumerator=(x,d)=>{const a=x%d;return a<d-a?a:d-a;};
  const allowed=(x,d)=>m*distanceNumerator(x,d)<d;
  function prime(n){if(n<2n)return false;for(let k=2n;k*k<=n;k++)if(n%k===0n)return false;return true;}
  if(!prime(q)||!prime(r)||q!==r*D+1n)throw Error("prime data");
  const residues=[];for(let a=0n;a<D;a++)if([2n,16n,512n].every(d=>allowed(a,d)))residues.push(Number(a));
  if(residues.length!==1||residues[0]!==0)throw Error("divisor");
  const moduli=[];for(const p of [2n,q])for(let n=1n;;n++){const d=p**(n*n);if(d>m*xmax)break;moduli.push(d);}
  const ball=[];for(let s=1n;s<=smax;s++)if(moduli.every(d=>allowed(D*s,d)))ball.push(Number(s));
  const first=ball.find(s=>BigInt(s)%r!==0n);
  const counts=[];for(let c=0n;c<=2n;c++){let count=0;for(const [p,a] of [[2n,3n],[q,0n]])for(let n=a+1n;p**(n*n)<=m*D*m**c;n++)count++;counts.push(count);}
  if(first!==64129||JSON.stringify(ball)!==JSON.stringify([253,897,1150,1794,2047,64129])||JSON.stringify(counts)!=="[1,2,2]")throw Error("unexpected enumeration");
  return {prime:Number(q),r:Number(r),delta:"1/32",divisor:Number(D),forcedResidues:residues,moduli:moduli.map(String),testedMultiples:Number(smax),ballMultipliers:ball,firstNondivisibleMultiplier:first,N23:String(D*BigInt(first)),countingCounts:counts,countingHeight:String(D*m**2n)};
}
console.log(JSON.stringify(compute(),null,2));
