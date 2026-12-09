// Node.js, no dependencies. Independent CF elimination certificate.
const B=10n**40n;
const ceil=(a,b)=>(a+b-1n)/b;
function ln(a,b){
 let zlo=(a-b)*B/(a+b),zhi=ceil((a-b)*B,a+b),l=zlo,h=zhi,sl=0n,sh=0n;
 for(let k=0;k<30000;k++){
 let d=BigInt(2*k+1);sl+=l/d;sh+=ceil(h,d);
 l=l*zlo/B*zlo/B;h=ceil(ceil(h*zhi,B)*zhi,B);
 if(h<=1000n)return [2n*sl,2n*sh+ceil(2n*h*B*B,d*(B*B-zhi*zhi))];
 }throw Error("log limit");
}
function sqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
let a=ln(2n,1n),b=ln(3n,1n),cl=2n*sqrt(a[0]*b[0]),ch=2n*(sqrt(a[1]*b[1])+1n);
let res=[];
for(let [m,r,d] of [[1,1,5],[1,3,20],[1,1,10],[3,1,20],[5,1,50],[13,1,100],[16,1,200]]){
 let L=ln(BigInt(m*d+r),BigInt(d-r))[1]+B/1000000n,U=ln(BigInt(d-r),BigInt(r))[0]-B/1000000n,iv=[];
 for(let k=1n;k<=5000n;k++){iv.push([ceil(L,k*k),U/(k*k)]);if(k>1n&&(k+1n)**2n*L<k*k*U){iv.push([0n,U/(k*k)]);break}}
 iv.sort((a,b)=>a[0]<b[0]?-1:1);let v=[];
 for(let [l,h] of iv){let p=v.at(-1);if(p&&l<=p[1]){if(h>p[1])p[1]=h}else v.push([l,h])}
 if(v[0][0]!==0n)throw Error("tail missing");
 let D=Number(ch/v[0][1]+1n),S=Array.from({length:D},(_,i)=>i+1),trace=[S.length],min=null;
 while(S.length>1){let l=0n,h=B;
 for(let i=0;i<100;i++)[l,h]=[B*B/(BigInt(Math.max(...S))*B+h),ceil(B*B,BigInt(Math.min(...S))*B+l)];
 let next=[];for(let d of S){let lo=cl*B/(BigInt(d)*B+2n*h),hi=ceil(ch*B,BigInt(d)*B+2n*l),p=v.find(([a,b])=>a<lo&&hi<b);
 if(!p)next.push(d);else{let s=lo-p[0]<p[1]-hi?lo-p[0]:p[1]-hi;if(min===null||s<min)min=s}}
 trace.push(next.length);if(next.length===S.length)break;S=next}
 if(S.length>1)throw Error("not certified");
 res.push({m,r:r+"/"+d,S,trace,slack:min===null?null:Number(min)/Number(B)});
}
console.log(JSON.stringify(res,null,2));
