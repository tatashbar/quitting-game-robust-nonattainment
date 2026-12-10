// Certificate on the cube: every table whose 56 free entries are within the payoff radius (default
// 7e-25) of the base table, as intervals, with the own rewards exactly zero; square of half-width 8e-17
// in the two unknowns; interval endpoints in 10^-60 Z, outward rounding. The normalized payoff table of
// game 201/9668 is typed in as raw. Usage: node certify_cube.js [payoff radius] [half-width]
// (node certify_cube.js 0.0000000000000000000000008 stops at a test that fails)
const B=10n**60n;
function down(a,b){if(b<0n)return down(-a,-b);let z=a/b;if(a<0n&&a%b!==0n)z--;return z;}
const up=(a,b)=>-down(-a,b);
function ilit(x){let l=String(x),inav=l[0]==="-";if(inav)l=l.slice(1);
let [p,q=""]=l.split(".");let n=BigInt(p+q),d=10n**BigInt(q.length);
if(inav)n=-n;return [down(n*B,d),up(n*B,d)];}
const ip=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const inav=x=>[-x[1],-x[0]];
const isub=(x,y)=>ip(x,inav(y));
function im(x,y){const u=x.flatMap(a=>y.map(b=>a*b));return [down(u.reduce((a,b)=>a<b?a:b),B),up(u.reduce((a,b)=>a>b?a:b),B)];}
function idiv(x,y){if(y[0]<=0n&&y[1]>=0n)throw Error("division crosses zero");
let a=x.flatMap(i=>y.map(j=>down(i*B,j))),b=x.flatMap(i=>y.map(j=>up(i*B,j)));return [a.reduce((a,b)=>a<b?a:b),b.reduce((a,b)=>a>b?a:b)];}
function isqrt(x){if(x<0n)throw Error("negative disc");if(x<2n)return x;let a=1n<<BigInt((x.toString(2).length+1)>>1);for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b;}}
function isqt(x){let l=isqrt(x[0]*B),h=isqrt(x[1]*B);return [l,h*h===x[1]*B?h:h+1n];}

const lit=x=>({v:ilit(x),g:[ilit(0),ilit(0)]}), vare=(lo,hi,j)=>({v:[ilit(lo)[0],ilit(hi)[1]],g:[ilit(j===0?1:0),ilit(j===1?1:0)]});
const plus=(a,b)=>({v:ip(a.v,b.v),g:a.g.map((x,i)=>ip(x,b.g[i]))});
const neg=a=>({v:inav(a.v),g:a.g.map(inav)}), sub=(a,b)=>plus(a,neg(b));
const mul=(a,b)=>({v:im(a.v,b.v),g:a.g.map((x,i)=>ip(im(x,b.v),im(a.v,b.g[i])))});
const div=(a,b)=>({v:idiv(a.v,b.v),g:a.g.map((x,i)=>idiv(isub(im(x,b.v),im(a.v,b.g[i])),im(b.v,b.v)))});
const sqt=(a)=>{const root=isqt(a.v);return {v:root,g:a.g.map(x=>idiv(x,im(ilit(2),root)))};};const m=(k,x)=>mul(lit(k),x),d=(x,k)=>div(x,lit(k)),sum=(...x)=>x.reduce(plus,lit(0)),prod=(...x)=>x.reduce(mul,lit(1)),
  O=lit(1),Z=lit(0), exactStrict=(description,x)=>{if(x.v[0]<=0n)throw Error(description+" not strict: "+JSON.stringify(flt(x)));},flt=x=>x.v.map(q=>Number(q)/Number(B));

const raw=[[0,-1,3,-1],[-2,0,3,1],[3,-1,4,-2],[3,-3,0,3],[2,1,-2,-1],[2,-2,-1,0],[2,3,-3,2],[2,4,-3,0],[-4,-3,3,1],[3,2,4,2],[3,-4,-4,3],[0,1,3,-4],[-3,2,-3,-3],[3,3,1,-4],[-2,-4,-2,0]];
const payoffRadius=process.argv[2]||"0.0000000000000000000000007";
const ep=ilit(payoffRadius)[1];
if(ep<0n||ep>=B)throw Error("invalid payoff radius");
const R=raw.map((row,k)=>row.map((v,j)=>{let x=lit(v);if(k+1 !== (1<<j))x.v=ip(x.v,[-ep,ep]);return x;}));
const get=(i,mask)=>R[mask-1][i], prob=z=>div(z,plus(O,z));
function Q_i(i,p){
 let Q=Z;
 for(let mask=0;mask<=15;mask++)if(!(mask&(1<<i))){
   let w=prod(...p.map((v,j)=> j===i ? O : (mask&(1<<j)) ? v : sub(O,v)));
   Q=plus(Q,mul(get(i,mask|(1<<i)),w));
 }
 return Q;
}
function advance(Y,p){
 const z=p.map(v=>div(v,sub(O,v))), D=prod(...z.map(v=>plus(O,v)));
 const W=[Z,Z,Z,Z];
 for(let mask=1;mask<=15;mask++){const w=prod(...z.filter((_,j)=>mask&(1<<j)));for(let i=0;i<4;i++)W[i]=plus(W[i],mul(get(i,mask),w));}
 return {X:Y.map((v,i)=>sub(mul(D,v),W[i])),D};
}
// Q_i=s1*p_j+s2*p_k+s12*p_j*p_k, with Q_i=0 at both opponents absent
function coeff(i,j,k){
 const x=get(i,(1<<i)|(1<<j)), y=get(i,(1<<i)|(1<<k));
 return [x,y,sub(sub(get(i,(1<<i)|(1<<j)|(1<<k)),x),y)];
}
const [c01,c03,c013]=coeff(0,1,3),[c10,c13,c103]=coeff(1,0,3),[c30,c31,c301]=coeff(3,0,1);
function next11(Y){
 const [x0,x1,,x3]=Y;
 const N0=sub(mul(x0,c31),mul(c01,x3)),N1=sum(mul(x0,c301),mul(c01,c30));
 const D0=sum(mul(c03,c31),mul(c013,x3)),D1=sub(mul(c03,c301),mul(c013,c30));
 const A=sum(mul(c10,D1),mul(c103,N1));
 const B=sum(mul(c10,D0),neg(mul(x1,D1)),mul(c13,N1),mul(c103,N0));
 const C=sub(mul(c13,N0),mul(x1,D0));
 exactStrict("quadratic branch B",B);
 const dis=sub(mul(B,B),m(4,mul(A,C)));
 exactStrict("{0,1,3} discriminant",dis);
 const s=div(m(-2,C),plus(B,sqt(dis)));
 const t=div(sub(x3,mul(c30,s)),sum(c31,mul(c301,s)));
 const u=div(sum(N0,mul(N1,s)),sum(D0,mul(D1,s)));
 return [s,t,Z,u];
}
const u0=sub(get(0,9),get(0,8)),u3=sub(get(3,9),get(3,1));
const rho=div(get(3,9),u3),sigma=div(get(0,9),u0);
for(let [k,v] of Object.entries({rho,sigma,rhoCap:sub(O,rho),sigmaCap:sub(O,sigma)}))exactStrict(k,v);
exactStrict("rho below 7/10",sub(lit("0.7"),rho));
exactStrict("sigma below 7/10",sub(lit("0.7"),sigma));
const f0=div(O,sub(O,rho)),f3=div(O,sub(O,sigma));
const coeffs=[1,2].map(i=>{
 const l=neg(mul(f0,get(i,1))),m=neg(mul(f3,get(i,8)));
 const n=div(sum(mul(rho,l),mul(sigma,m),neg(get(i,9))),sub(O,mul(rho,sigma)));
 return [l,m,n];
});
function reverseG(a,d){return mul(sum(O,mul(f0,a)),sum(O,mul(f3,d)));}
function affine(i,a,d){const [l,m,n]=coeffs[i-1];return sum(mul(l,a),mul(m,d),mul(n,mul(a,d)));}
function evaluate(b0,d0){
 const a0=lit("0.0019830864450165807");
 let p=[prob(a0),prob(b0),Z,prob(d0)], Y=[Q_i(0,p),Q_i(1,p),Z,Q_i(3,p)];
 let a=div(Y[3],u3),d=div(Y[0],u0),G=reverseG(a,d),H=div(sub(Y[1],affine(1,a,d)),G);
 exactStrict("{0,3} stretch odds0",a);exactStrict("{0,3} stretch odds3",d);
exactStrict("initial {0,3} stretch odds0 below 1/100",sub(lit("0.01"),a));
exactStrict("initial {0,3} stretch odds3 below 1/100",sub(lit("0.01"),d));
for(let j of [0,1,3])exactStrict("first {0,1,3} p above 1/1000: "+j,sub(p[j],lit("0.001")));
 Y[2]=affine(2,a,d);
 let lev=G, rows=[];
 for(let i=0;i<14;i++){
   for(let j of [0,1,3]){
    exactStrict("{0,1,3} positivity " + i + "/" + j,p[j]);exactStrict("{0,1,3} cap " + i +"/" + j,sub(O,p[j]));
   }
   rows.push({Y,p,lev});
   let out=advance(Y,p);Y=out.X;lev=mul(lev,out.D);
   if(i<13)p=next11(Y);
 }
 const [x0,x1,z,x3]=Y,C=div(neg(z),lev);
 const q=div(x3,get(3,4)),T=sub(O,q), s2=[Z,Z,q,Z];
 for(let i of [0,1,3])exactStrict("{2} inactive "+i,sub(Y[i],Q_i(i,s2)));
 const z0=div(sub(x0,mul(q,get(0,4))),T),z1=div(sub(x1,mul(q,get(1,4))),T);
 const r=div(z0,get(0,8)),A=mul(T,sub(O,r));
 const Hout=div(sub(z1,mul(r,get(1,8))),sub(O,r)),Cout=div(neg(mul(r,get(2,8))),sub(O,r));
 const survival=div(A,lev);
 for(let [k,v] of Object.entries({H,C,q,qCap:sub(O,q),r,rCap:sub(O,r),z0,z1,survival,Smax:sub(O,survival)}))exactStrict(k,v);
 exactStrict("extra: p of player 2 above 0.36",sub(q,lit("0.36")));
 exactStrict("extra: stretch mass above 0.38",sub(r,lit("0.38")));
 exactStrict("extra: stretch mass below 0.39",sub(lit("0.39"),r));
 exactStrict("extra: C below 1.89",sub(lit("1.89"),C));
 exactStrict("extra: C above 1.88",sub(C,lit("1.88")));
 exactStrict("extra: H below 0.001",sub(lit("0.001"),H));
 exactStrict("extra: H above 0.0006",sub(H,lit("0.0006")));
 for(let [i,t] of rows.entries())exactStrict("{0,1,3} inactive2 "+i,sub(sum(t.Y[2],mul(t.lev,C)),Q_i(2,t.p)));
 for(let k=0;k<24;k++){
   const pa=div(mul(rho,a),sum(O,a)),pd=div(mul(sigma,d),sum(O,d)),back=reverseG(pa,pd),p9=[prob(a),Z,Z,prob(d)];
   exactStrict("{0,3} stretch guard1 "+k,sub(sum(mul(back,H),affine(1,pa,pd)),Q_i(1,p9)));
   exactStrict("{0,3} stretch guard2 "+k,sub(sum(mul(back,C),affine(2,pa,pd)),Q_i(2,p9)));
   a=pa;d=pd;
 }
 const uabs=x=>({v:[0n,[x.v[1],-x.v[0]].reduce((a,b)=>a>b?a:b)],g:[ilit(0),ilit(0)]});
 for(let [i,V] of [H,C].entries()){
   const [l,mj,n]=coeffs[i];
   exactStrict("{0,3} stretch older than 24/inactive "+i,sub(V,sum(mul(uabs(l),a),mul(uabs(mj),d),mul(uabs(n),mul(a,d)),m(5,sum(a,d)))));
 }
 return {F:[sub(Hout,H),sub(Cout,C)],H:flt(H),C:flt(C),s2:flt(q),s3:flt(r),survival:flt(survival)};
}
const mid=["0.00322337295643428846997647576943424720928127537188910139","0.00305540586879786015527995453169184234722817669576676080"];
const radius=process.argv[3]||"0.00000000000000008";
const rad=ilit(radius)[1], dev=[-rad,rad], unit=ilit(1);
const vv=(j)=>({v:ip(ilit(mid[j]),dev),g:[ilit(j===0?1:0),ilit(j===1?1:0)]});
const box=evaluate(vv(0),vv(1)),center=evaluate(lit(mid[0]),lit(mid[1]));
const U=[["0.0002951563960888737431268012738436","0.0005067572286615839886540232545394"],
         ["0.0002579779693505140286242715802128","0.0004359084169776236381450747557748"]].map(r=>r.map(ilit));
const JJ=box.F.map(x=>x.g), det=isub(im(JJ[0][0],JJ[1][1]),im(JJ[0][1],JJ[1][0]));
const detU=isub(im(U[0][0],U[1][1]),im(U[0][1],U[1][0]));
if(detU[0]<=0n&&detU[1]>=0n)throw Error("preconditioner not invertible");
const matProduct=(a,b)=>a.map(row=>[0,1].map(j=>row.reduce((s,x,k)=>ip(s,im(x,b[k][j])),ilit(0))));
const Q=matProduct(U,JJ).map((r,i)=>r.map((x,j)=>isub(ilit(i===j?1:0),x)));
const change=U.map((row,i)=>ip(inav(row.reduce((s,x,j)=>ip(s,im(x,center.F[j].v)),ilit(0))),Q[i].reduce((s,x)=>ip(s,im(x,dev)),ilit(0))));
for(let c of change)if(c[0]<=-rad||c[1]>=rad)throw Error("Krawczyk box failure "+c);
const maxAbs=I=>[I[1],-I[0]].reduce((a,b)=>a>b?a:b);
const contraction=Q.map(row=>row.reduce((s,x)=>s+maxAbs(x),0n)).reduce((a,b)=>a>b?a:b);
if(contraction>=B)throw Error("contraction not strict");
const ff=x=>x.map(v=>Number(v)/Number(B));
delete box.F;
console.log(JSON.stringify({status:"PASS",Krawczyk:change.map(ff),J:JJ.map(r=>r.map(ff)),det:ff(det),contraction:Number(contraction)/Number(B),mid,radius,payoffRadius,...box},null,2));

