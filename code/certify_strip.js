// Certificate on the strip of Section 6: for each cell [(2n-1)1e-6,(2n+1)1e-6] of tau, the closing map of
// the second cycle has exactly one zero in a square centred at a stated point, and 205 strict inequalities
// hold, with the two entries of player 2 at their upper end. Interval endpoints in 10^-75 Z, outward
// rounding. The normalized payoff table of game 201/9668 is typed in as R0.
// Usage: node certify_strip.js .001 .001 400 .0000005 1000000 -400 160 > strip_cells.json
// (arguments: the two entries of player 2, default range, half-width, cell half-width in units 1e-12,
// first and last cell index)
const B=10n**75n;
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

let DEV=[ilit(0),ilit(0),ilit(0)];
const meet=(x,y)=>{const lo=x[0]>y[0]?x[0]:y[0],hi=x[1]<y[1]?x[1]:y[1];if(lo>hi)throw Error("empty intersect");return [lo,hi];};
const box=(c,v,g)=>({c,v:meet(v,g.reduce((a,gi,i)=>ip(a,im(gi,DEV[i])),c)),g});
const lit=x=>{const z=ilit(x);return {c:z,v:z,g:[ilit(0),ilit(0),ilit(0)]};};
const plus=(a,b)=>box(ip(a.c,b.c),ip(a.v,b.v),a.g.map((x,i)=>ip(x,b.g[i])));
const neg=a=>box(inav(a.c),inav(a.v),a.g.map(inav));
const sub=(a,b)=>plus(a,neg(b));
const mul=(a,b)=>box(im(a.c,b.c),im(a.v,b.v),a.g.map((x,i)=>ip(im(x,b.v),im(a.v,b.g[i]))));
const div=(a,b)=>box(idiv(a.c,b.c),idiv(a.v,b.v),a.g.map((x,i)=>idiv(isub(im(x,b.v),im(a.v,b.g[i])),im(b.v,b.v))));
const sqt=(a)=>{const root=isqt(a.v);return box(isqt(a.c),root,a.g.map(x=>idiv(x,im(ilit(2),root))));};
const m=(k,x)=>mul(lit(k),x),d=(x,k)=>div(x,lit(k)),sum=(...x)=>x.reduce(plus,lit(0)),prod=(...x)=>x.reduce(mul,lit(1)),
  O=lit(1),Z=lit(0), exactStrict=(description,x)=>{if(x.v[0]<=0n)throw Error(description+" not strict: "+JSON.stringify(flt(x)));},flt=x=>x.v.map(q=>Number(q)/Number(B));
const R0=[[0,-1,3,-1],[-2,0,3,1],[3,-1,4,-2],[3,-3,0,3],[2,1,-2,-1],[2,-2,-1,0],[2,3,-3,2],[2,4,-3,0],[-4,-3,3,1],[3,2,4,2],[3,-4,-4,3],[0,1,3,-4],[-3,2,-3,-3],[3,3,1,-4],[-2,-4,-2,0]];
function advance(Y,p,R){
const odds=p.map(q=>div(q,sub(O,q))), D=prod(...odds.map(q=>plus(O,q))), W=[Z,Z,Z,Z];
for(let j=1;j<=15;j++){
const weight=prod(...odds.filter((_,i)=>j&(1<<i)));for(let i=0;i<4;i++)W[i]=plus(W[i],mul(R[j-1][i],weight));
}
const X=Y.map((x,i)=>sub(mul(D,x),W[i]));let Q=[Z,Z,Z,Z];for(let i=0;i<4;i++)for(let j=0;j<=15;j++)if(!(j&(1<<i))){
const pQ=prod(...p.filter((_,k)=>k!==i).map((_,k)=>{let j0=k>=i?k+1:k;return (j&(1<<j0))?p[j0]:sub(O,p[j0]);}));
Q[i]=plus(Q[i],mul(R[(j|(1<<i))-1][i],pQ));}return {X,D,Q,W};
}
const prob=a=>div(a,plus(O,a));
const eqContains0=(description,x)=>{if(x.v[0]>0n||x.v[1]<0n)throw Error(description+" inconsistent "+JSON.stringify(flt(x)));};
const word="AABBAAAAAAAAAA";
function evaluate(u,w,delta,mandatory=true){
 const di=Array.isArray(delta)?box(ilit(delta[2]||0),[ilit(delta[0])[0],ilit(delta[1])[1]],[ilit(0),ilit(0),ilit(1)]):lit(delta),R=R0.map(row=>row.map(lit));
 R[2][1]=plus(R[2][1],di);    
 R[6][2]=plus(R[6][2],lit(process.argv[2] || "0.01"));
 R[14][2]=plus(R[14][2],lit(process.argv[3] || "0.01"));
 let a=lit("0.182407370108286"),c=div(sum(mul(sub(O,di),prob(u)),mul(di,a)),plus(lit(2),a)), b=d(sum(m(3,prob(w)),m(6,c)),5);
 const z3=sum(m(2,a),b,m(5,mul(a,b)));
 const x=m(5,w),y=mul(di,u),z=sum(prod(z3,plus(O,u),plus(O,w)),u,neg(w),m(2,mul(u,w)));
 const A=sum(O,d(neg(z),3),d(sub(z,x),2));
 const Hret=div(sum(y,m(3,z),m(-2,x)),A),Cret=div(d(m(3,sub(x,z)),2),A);
 const t3p=[prob(u),prob(w),Z,Z];
 let T=[m(3,t3p[1]),neg(mul(sub(O,di),t3p[0])),div(sum(m(3,u),m(3,w),m(4,mul(u,w))),prod(plus(O,u),plus(O,w))),z3];
 let guardMin=100,guardLabel="",checks=0;
 function ck(label,q){
   if(!mandatory)return;
   exactStrict(label,q);checks++;
   if(flt(q)[0]<guardMin){guardMin=flt(q)[0];guardLabel=label;}
 }
 function eg(label,q){if(mandatory)eqContains0(label,q);}
 const stage3=advance(T,t3p,R),t3out=[x,y,Z,z];
 [0,1,2,3].forEach(i=>eg("{0,1} value "+i,sub(stage3.X[i],t3out[i])));
 for(let i=0;i<2;i++)eg("{0,1} active "+i,sub(T[i],stage3.Q[i]));
 for(let i=2;i<4;i++)ck("{0,1} guard "+i,sub(T[i],stage3.Q[i]));
 const solo2p=[Z,Z,d(z,3),Z], solo2=advance(t3out,solo2p,R), d3p=d(solo2.X[0],2);
 const dif3surv=sub(O,d3p), actualRet=solo2.X.map((v,i)=>div(sub(v,mul(d3p,R[7][i])),dif3surv));
 eg("{2} active2",sub(t3out[2],solo2.Q[2]));
 eg("{2} end2",solo2.X[2]);eg("{2} end3",solo2.X[3]);
 for(let i of [0,1,3])ck("{2} guard "+i,sub(t3out[i],solo2.Q[i]));
 ck("{2} p2",solo2p[2]);ck("{2} p2 cap",sub(O,solo2p[2]));
 ck("{3} p3",d3p);ck("{3} p3 cap",dif3surv);
 ck("{3} entrant 0",solo2.X[0]);ck("{3} entrant 1",solo2.X[1]);
 ck("{3} exit1",actualRet[1]);ck("{3} exit2",actualRet[2]);
 [Z,Hret,Cret,Z].forEach((v,i)=>eg("{3} endpoint "+i,sub(v,actualRet[i])));
 let prodD=prod(stage3.D,solo2.D,div(O,dif3surv)),rows=[];
 for(let j=word.length-1;j>=0;j--){
  const [x0,y0,z0,w0]=T;let Y,p,G;
  if(word[j]==="A"){
   const bb=sum(lit(20),m(11,x0),m(-5,w0),m(-30,y0),m(6,di));
   const cc=sum(m(2,x0),m(-10,w0),m(-6,y0));
   const d0=sum(lit(10),m(5,x0),m(30,di));
   const discr=sub(mul(bb,bb),m(4,prod(d0,cc)));
   ck("{0,1,3} discriminant "+j,discr);
   const rt=sqt(discr);
   ck("{0,1,3} inverse denominator "+j,plus(bb,rt));
   a=div(m(-2,cc),plus(bb,rt));
   c=div(sub(mul(di,a),y0),plus(lit(2),a));b=d(plus(x0,m(6,c)),5);
   p=[prob(a),prob(b),Z,prob(c)];
   Y=[sum(m(3,p[1]),m(-4,prod(sub(O,p[1]),p[3]))),sum(neg(p[0]),prod(sub(lit(2),m(5,p[0])),p[3]),prod(di,p[0],sub(O,p[3]))),
    div(sum(z0,m(3,a),m(3,b),m(-3,c),m(4,mul(a,b)),m(3,mul(a,c)),m(4,mul(b,c)),m(-4,prod(a,b,c))),prod(plus(O,a),plus(O,b),plus(O,c))),sum(p[0],m(2,p[1]))];
   G=advance(Y,p,R);
   ck("{0,1,3} inactive2 "+j,sub(Y[2],G.Q[2]));
   for(let i of [0,1,3]){
    ck("{0,1,3} odds p "+j+"/"+i,p[i]);ck("{0,1,3} cap "+j+"/"+i,sub(O,p[i]));
    eg("{0,1,3} active "+j+"/"+i,sub(Y[i],G.Q[i]));
   }
  }else{
   a=d(w0,2);c=d(neg(x0),6);
   p=[prob(a),Z,Z,prob(c)];
   const K=prod(plus(O,a),plus(O,c));
   Y=[m(-4,p[3]),div(sum(y0,neg(a),m(4,c),m(-3,mul(a,c))),K),div(sum(z0,m(3,a),m(-3,c),m(3,mul(a,c))),K),p[0]];
   G=advance(Y,p,R);
   for(let i of [1,2])ck("{0,3} inactive "+j+"/"+i,sub(Y[i],G.Q[i]));
   for(let i of [0,3]){ck("{0,3} odds p "+j+"/"+i,p[i]);ck("{0,3} cap "+j+"/"+i,sub(O,p[i]));eg("{0,3} active "+j+"/"+i,sub(Y[i],G.Q[i]));}
  }
  for(let i=0;i<4;i++)eg("row match "+j+"/"+i,sub(G.X[i],T[i]));
  T=Y;prodD=mul(prodD,G.D);rows.push({j,mask:word[j]==="A"?11:9,p:p.map(flt)});
 }
 a=d(T[3],2);c=d(neg(T[0]),6);
 const K=prod(sum(O,m(2,a)),sum(O,m(3,c)));
 const H=div(sum(T[1],m(-2,a),m(12,c),m(6,mul(a,c))),K), C=div(sum(T[2],m(-9,c),m(6,a)),K);
 ck("H",H);ck("C",C);
 ck("latest {0,3} stretch a",a);ck("latest {0,3} stretch c",c);
 const tailCap=32;
 for(let j=0;j<tailCap;j++){
   const fac=prod(sum(O,m(2,a)),sum(O,m(3,c)));
   ck("{0,3} stretch q1 "+j,sum(mul(fac,H),mul(sub(lit(2),di),a),m(-10,c),m(-5,mul(a,c))));
   ck("{0,3} stretch q2 "+j,sum(mul(fac,C),m(3,c),neg(a),m(6,mul(a,c))));
   a=div(a,m(2,plus(O,a)));c=div(m(2,c),m(3,plus(O,c)));
 }
 ck("{0,3} stretch tail q1",sum(H,m(-10,c),m(-5,mul(a,c))));
 ck("{0,3} stretch tail q2",sub(C,a));
 const survival=div(O,mul(prodD,K));
 ck("cycle survival positive",survival);ck("cycle survival below one",sub(O,survival));
 return {F:[sub(Hret,H),sub(Cret,C)],survival:flt(survival),H:flt(H),C:flt(C),
  guardMin,guardLabel,checks,rows,sole2Prob:flt(solo2p[2]),diffuse3Prob:flt(d3p),terminal3: t3p.map(flt), A:flt(A)};
}
const cfgs=[
 {delta:"0",centers:["0.130073012497001041167864204033363156425091904034220663482","0.304812017479538436478936990028148382056976102920785089449"],
  U:[["0.047902511472689059040990051404","0.031995241285689648930433677674"],["0.051342641970415462549959641326","0.076834102023693005439436185768"]]},
 {delta:"0.00001",centers:["0.130072438518053493179569924380882428632271640026321662775","0.304811962658346513427784631908560535520246195959921018678"],
  U:[["0.047903922576904049118598043674","0.031996306327959834655747609448"],["0.051343303174783404111122450475","0.076834580364178966032015744906"]]},
 {delta:"-0.00001",centers:["0.130073586488579214523713164863523428416485636853982896870","0.304812072305964924689131594856740648468246294227427583637"],
  U:[["0.047901100293706375321923605150","0.031994176187296092461650618567"],["0.051341980543948349865565151728","0.076833623519554737451154395497"]]},
];
function verify(cfg){
 const {delta,centers,U}=cfg;const M=U.map(rr=>rr.map(ilit));
 const rad=ilit(process.argv[5]||"0.0000001")[1],deviation=[-rad,rad];
 const center=centers.map(lit);
 DEV=[deviation,deviation,isub([ilit(delta[0])[0],ilit(delta[1])[1]],ilit(delta[2]||0))];
 const varbox=center.map((v,j)=>box(v.c,ip(v.v,deviation),[ilit(j===0?1:0),ilit(j===1?1:0),ilit(0)]));
 const P=evaluate(...varbox,delta), O0=evaluate(...center,delta);
 const JJ=P.F.map(x=>x.g),det=isub(im(JJ[0][0],JJ[1][1]),im(JJ[0][1],JJ[1][0]));
 if(det[0]<=0n)throw Error("det not strictly positive");
 const Q=M.map((r,i)=>[0,1].map(j=>isub(ilit(i===j?1:0),r.reduce((s,x,k)=>ip(s,im(x,JJ[k][j])),ilit(0)))));
 const change=M.map((r,i)=>ip(inav(r.reduce((s,x,j)=>ip(s,im(x,O0.F[j].v)),ilit(0))),Q[i].reduce((s,x)=>ip(s,im(x,deviation)),ilit(0))));
 for(const u of change)if(u[0]<=-rad||u[1]>=rad)throw Error("Krawczyk box failure "+u);
 const maxAbs=I=>I[1]>-I[0]?I[1]:-I[0];
 for(const row of Q)if(row.reduce((s,x)=>s+maxAbs(x),0n)>=B)throw Error("contraction not strict");
 return {...P,F: P.F.map(flt),delta,word,centers,det:flt({v:det}),Krawczyk:change.map(v=>flt({v})),status:"PASS"};
}

// Centers are only numerical proposals. The final verification reads each
// center as an exact decimal and certifies the entire closed parameter cell.
function centersAt(tau){
 DEV=[ilit(0),ilit(0),ilit(0)];
 let center=cfgs[0].centers;
 for(let k=0;k<5;k++){
   const z=center.map((str,j)=>{const x=lit(str);return {...x,g:[ilit(j===0?1:0),ilit(j===1?1:0),ilit(0)]};});
   const f=evaluate(...z,tau,false).F;
   const mid=x=>Number(x[0]+x[1])/Number(2n*B);
   const [e,f1]=f.map(x=>mid(x.v)), [[a,b],[c,d]]=f.map(x=>x.g.slice(0,2).map(mid));
   const det=a*d-b*c;
   center=[Number(center[0])-(d*e-b*f1)/det,Number(center[1])-(-c*e+a*f1)/det].map(v=>v.toFixed(17));
 }
 return center;
}
function dec(i){const a=Math.abs(i).toString().padStart(13,'0');return (i<0?'-':'')+a.slice(0,-12)+'.'+a.slice(-12);}
const cells=Number(process.argv[4]||10),width=Number(process.argv[6]||1000000);
if(!Number.isSafeInteger(cells)||cells<0||!Number.isSafeInteger(width)||width<=0)
 throw new Error("integer cells and positive halfwidth in units 1e-12 required");
const output=[];
for(let i=Number(process.argv[7]||-cells);i<=Number(process.argv[8]||cells);i++){
 const mid=dec(2*i*width),delta=[dec((2*i-1)*width),dec((2*i+1)*width),mid];
 const centers=centersAt(mid);
 const r=verify({...cfgs[0],delta,centers});
 const {det,Krawczyk,guardMin,guardLabel,checks,survival,status}=r;
 output.push({delta,centers,det,Krawczyk,guardMin,guardLabel,checks,survival,status});
}
console.log(JSON.stringify({scope:'All closed cells pass exact interval checks, with the two entries of player 2 (at {0,1,2} and at {0,1,2,3}) at the upper ends given as arguments.', r2_at_012:process.argv[2]||'0.01',r2_at_0123:process.argv[3]||'0.01', cells:output},null,2));
