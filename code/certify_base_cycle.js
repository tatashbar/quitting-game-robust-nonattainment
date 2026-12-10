// Second implementation of certify_base_cycle.py, in JavaScript with BigInt: the same closing map and
// the same tests, interval endpoints in 10^-60 Z, square of half-width 1e-20, fixed decimal matrix U.
// The normalized payoff table of game 201/9668 is typed in as R. Usage: node certify_base_cycle.js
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
const R=[[0,-1,3,-1],[-2,0,3,1],[3,-1,4,-2],[3,-3,0,3],[2,1,-2,-1],[2,-2,-1,0],[2,3,-3,2],[2,4,-3,0],[-4,-3,3,1],[3,2,4,2],[3,-4,-4,3],[0,1,3,-4],[-3,2,-3,-3],[3,3,1,-4],[-2,-4,-2,0]];
function advance(Y,p){
const odds=p.map(q=>div(q,sub(O,q))), D=prod(...odds.map(q=>plus(O,q))), W=[Z,Z,Z,Z];
for(let j=1;j<=15;j++){
const weight=prod(...odds.filter((_,i)=>j&(1<<i)));for(let i=0;i<4;i++)W[i]=plus(W[i],m(R[j-1][i],weight));
}
const X=Y.map((x,i)=>sub(mul(D,x),W[i]));let Q=[Z,Z,Z,Z];for(let i=0;i<4;i++)for(let j=0;j<=15;j++)if(!(j&(1<<i))){
const pQ=prod(...p.filter((_,k)=>k!==i).map((_,k)=>{let j0=k>=i?k+1:k;return (j&(1<<j0))?p[j0]:sub(O,p[j0]);}));
Q[i]=plus(Q[i],m(R[(j|(1<<i))-1][i],pQ));}return {X,D,Q,W};
}
function own11(p){
const [s,b,,u]=p; return [sum(m(3,b),m(-4,prod(sub(O,b),u))),sum(neg(s),prod(sub(lit(2),m(5,s)),u)),Z,sum(s,m(2,b))];
}
function prob(z){return div(z,plus(O,z));}
function next11(X){let [x0,x1,,x3]=X;
const bb=sum(lit(14),m(11,x3),m(4,x1),m(-10,x0)),cc=sum(m(8,x1),m(-4,mul(x1,x3)),m(-6,x3),m(4,x0));
const rt=sqt(sum(mul(bb,bb),m(44,cc))),s=div(m(-2,cc),plus(bb,rt)), b=d(sub(x3,s),2), u=div(sum(m(3,b),neg(x0)),m(4,sub(O,b)));
return [s,b,Z,u];
}
function stage11out(Y,p){const stage=advance(Y,p),[s,b,,u]=p,[a,c,e]=[s,b,u].map(q=>div(q,sub(O,q)));
stage.X[0]=sum(m(5,c),m(-6,e));stage.X[1]=neg(mul(sum(lit(2),a),e));stage.X[3]=sum(m(2,a),c,m(5,mul(a,c)));return stage;}

function evaluate(bi,di,mandatory=true){
const ai=lit("0.0019830864450165807");
let p=[prob(ai),prob(bi),Z,prob(di)],Y=own11(p);
let alpha=d(Y[3],2),delta=d(neg(Y[0]),6),fac=prod(sum(O,m(2,alpha)),sum(O,m(3,delta)));
let H=div(sum(Y[1],m(-2,alpha),m(12,delta),m(6,mul(alpha,delta))),fac);
Y[2]=sum(m(9,delta),m(-6,alpha));let lev=fac,rows=[];
for(let i=0;i<14;i++){
 let P=stage11out(Y,p);rows.push({Y,p,P,lev});Y=P.X;lev=mul(lev,P.D);
 if(i<13)p=next11(Y);
}
let [x0,x1,x2base,x3]=Y;
let C=div(neg(x2base),lev),q=d(x3,3),T=sub(O,q);
let z0=div(sub(x0,m(3,q)),T),z1=div(sum(x1,m(3,q)),T),r=d(z0,2),A=mul(T,sub(O,r));
let Hout=div(sub(z1,m(4,r)),sub(O,r)),Cout=div(m(3,r),sub(O,r));
const survival=div(A,lev);
let ming=null, minactive=null;
const check=(k,x,active=false)=>{
 if(!mandatory)return;
 exactStrict(k,x);if(ming===null||x.v[0]<ming)ming=x.v[0];
 if(active&&(minactive===null||x.v[0]<minactive))minactive=x.v[0];
};
check("{0,3} stretch initial odds0",alpha);check("{0,3} stretch initial odds3",delta);
check("start1",H);check("start2",C);
for(let [idx,t] of rows.entries()){
 for(let j of [0,1,3]){check("{0,1,3} active "+idx+"/"+j,t.p[j],true);check("{0,1,3} cap "+idx+"/"+j,sub(O,t.p[j]));}
 // Only player 2 inactive at a date with support {0,1,3}. Its entering value includes the symbolic initial C.
 check("{0,1,3} inactive2 "+idx,sub(sum(t.Y[2],mul(t.lev,C)),t.P.Q[2]));
}
for(let [name,w] of Object.entries({q,qCap:sub(O,q),r,rCap:sub(O,r),A,z0,z1,Hout,Cout,survival,survivalCap:sub(O,survival)}))
 check(name,w);
check("{2} inactive0",sub(x0,m(2,q)));
check("{2} inactive1",sum(x1,m(2,q)));
check("{2} inactive3",sum(x3,m(4,q)));
check("{3} endpoint slack",sub(z1,m(4,r)));
let aa=alpha,dd=delta;
for(let k=0;k<24;k++){
 const G=prod(sum(O,m(2,aa)),sum(O,m(3,dd)));
 check("{0,3} stretch p0 "+k,aa,true);check("{0,3} stretch p3 "+k,dd,true);
 check("{0,3} stretch q1 "+k,sum(mul(G,H),m(2,aa),m(-10,dd),m(-5,mul(aa,dd))));
 check("{0,3} stretch q2 "+k,sum(mul(G,C),m(3,dd),neg(aa),m(6,mul(aa,dd))));
 aa=div(aa,m(2,sum(O,aa))); dd=div(m(2,dd),m(3,sum(O,dd)));
}
check("{0,3} stretch tail q1",sum(H,m(-10,dd),m(-5,mul(aa,dd))));
check("{0,3} stretch tail q2",sub(C,aa));
return {F:[sub(Hout,H),sub(Cout,C)],H:flt(H),C:flt(C),s2:flt(q),s3:flt(r),survival:flt(survival),
 x0:flt(x0),x1:flt(x1),x3:flt(x3),entry3: [flt(z0),flt(z1)],minActive013: Number(rows.flatMap(t=>[t.p[0].v[0],t.p[1].v[0],t.p[3].v[0]]).reduce((a,b)=>a<b?a:b))/Number(B)};
}
const mid=["0.00322337295643428846997647576943424720928127537188910139","0.00305540586879786015527995453169184234722817669576676080"];
const radius="0.00000000000000000001";
const rad=ilit(radius)[1], dev=[-rad,rad], unit=ilit(1);
const vv=(j)=>({v:ip(ilit(mid[j]),dev),g:[ilit(j===0?1:0),ilit(j===1?1:0)]});
const box=evaluate(vv(0),vv(1)),center=evaluate(lit(mid[0]),lit(mid[1]));
const U=[["0.0002951563960888737431268012738436","0.0005067572286615839886540232545394"],
         ["0.0002579779693505140286242715802128","0.0004359084169776236381450747557748"]].map(r=>r.map(ilit));
const JJ=box.F.map(x=>x.g), det=isub(im(JJ[0][0],JJ[1][1]),im(JJ[0][1],JJ[1][0]));
if(det[0]<=0n&&det[1]>=0n)throw Error("Jacobian interval determinant crosses zero");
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
console.log(JSON.stringify({status:"PASS",Krawczyk:change.map(ff),J:JJ.map(r=>r.map(ff)),det:ff(det),contraction:Number(contraction)/Number(B),mid,radius,...box},null,2));

