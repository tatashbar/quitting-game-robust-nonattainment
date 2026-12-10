// Second implementation of cover_increase_F.py, in JavaScript with BigInt fractions; the same cover
// and the same counts, and the same smallest exclusion margin. Usage: node cover_increase_F.js
const output=console.log;
function F(n,d=1n) { n=BigInt(n);d=BigInt(d); if(!d)throw Error("zero denom"); if(d<0n){n=-n;d=-d;}let a=n<0n?-n:n,b=d;while(b){[a,b]=[b,a%b]}return [n/a,d/a];}
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=(a)=>F(-a[0],a[1]), sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), div=(a,b)=>F(a[0]*b[1],a[1]*b[0]), le=(a,b)=>a[0]*b[1]<=b[0]*a[1], eq=(a,b)=>a[0]==b[0]&&a[1]==b[1];
const N=n=>F(n), show=a=>a[0]+(a[1]===1n?"":"/"+a[1]);
const pOdds=(p)=>div(p,sub(N(1),p)), fromOdds=z=>div(z,add(N(1),z));
const R=[null,[0,-1,3,-1],[-2,0,3,1],[3,-1,4,-2],[3,-3,0,3],[2,1,-2,-1],[2,-2,-1,0],[2,3,-3,2],[2,4,-3,0],[-4,-3,3,1],[3,2,4,2],[3,-4,-4,3],[0,1,3,-4],[-3,2,-3,-3],[3,3,1,-4],[-2,-4,-2,0]];
const assert=(ok,label)=>{if(!ok)throw Error(label)};
function stage(mask,p,X) {
  const q=[],g=[],h=[],y=[],r=[];
  for(let i=0;i<4;++i){
    let Q=N(0), B=N(0),surv=N(1), bit=1<<i,op=mask&~bit;
    for(let j=0;j<4;++j)if(j!==i)surv=mul(surv,sub(N(1),p[j]));
    for(let A=0;A<16;++A) if((A&op)===A){
      let mass=N(1);
      for(let j=0;j<4;++j)if(j!==i)mass=mul(mass,(A&(1<<j))?p[j]:sub(N(1),p[j]));
      Q=add(Q,mul(mass,N(R[A|bit][i])));
      if(A)B=add(B,mul(mass,N(R[A][i])));
    }
    const C=add(B,mul(surv,X[i])), Y=add(mul(p[i],Q),mul(sub(N(1),p[i]),C));
    q.push(Q);g.push(B);h.push(div(sub(Q,B),surv));y.push(Y);r.push(p[i][0]===0n?le(Q,C):eq(Q,C));
  } 
  return {q,g,h,y,r};
}

const sum=(...args)=>args.reduce(add,N(0)), scale=(c,x)=>mul(N(c),x);
const min=(a,b)=>le(a,b)?a:b, max=(a,b)=>le(a,b)?b:a;
const term=d=>div(scale(10,mul(d,sub(N(1),d))),add(N(1),d));
function expression(a,b,d) {
 const [u,v,w]=[a,b,d].map(fromOdds);
 return sum(a,scale(9,mul(a,u)),b,scale(19,mul(b,v)),term(d),scale(-12,mul(v,w)),scale(-20,mul(u,w)),scale(4,mul(a,d)),scale(25,mul(a,b)));
}
function actual(a,b,d) {
 const activeX=[sub(scale(5,b),scale(6,d)),neg(mul(add(N(2),a),d)),N(0),sum(scale(2,a),b,scale(5,mul(a,b)))];
 const p=[fromOdds(a),fromOdds(b),N(0),fromOdds(d)];
 let q=stage(11,p,activeX);
 return sum(...[0,1,3].map((i,j)=>scale([3,-4,5][j],sub(activeX[i],q.y[i]))));
}
for(let a=0;a<3;++a)for(let b=0;b<3;++b)for(let d=0;d<3;++d)
 assert(eq(actual(N(a),N(b),N(d)),expression(N(a),N(b),N(d))),"stage expansion");
const stack=[[[N(0),N(0),F(1,20)],[F(3,2),N(3),N(2)],0]];let accepted=0,excluded=0,maxDepth=0,minMargin=null;
while(stack.length){
 const [L,U,dep]=stack.pop(), [a,b,d]=L,[A,B,D]=U;maxDepth=Math.max(maxDepth,dep);
 if(!le(N(-4),sub(scale(5,B),scale(6,d)))||!le(sub(scale(5,b),scale(6,D)),N(3))||
    !le(mul(add(N(2),a),d),N(4))||!le(sum(scale(2,a),b,scale(5,mul(a,b))),N(3))) {++excluded;
  const mg=[sub(N(-4),sub(scale(5,B),scale(6,d))),sub(sub(scale(5,b),scale(6,D)),N(3)),
   sub(mul(add(N(2),a),d),N(4)),sub(sum(scale(2,a),b,scale(5,mul(a,b))),N(3))].reduce(max);
  minMargin=minMargin===null?mg:min(minMargin,mg);continue;}
 const lower=sum(a,scale(9,mul(a,fromOdds(a))),b,scale(19,mul(b,fromOdds(b))),min(term(d),term(D)),
  scale(-12,mul(fromOdds(B),fromOdds(D))),scale(-20,mul(fromOdds(A),fromOdds(D))),
  scale(4,mul(a,d)),scale(25,mul(a,b)),neg(div(sum(A,B,D),N(10))));
 if(!le(lower,N(0))) {++accepted;continue;}
 assert(dep<40,"interval certificate did not close");
 let k=0;for(let j=1;j<3;++j)if(!le(sub(U[j],L[j]),sub(U[k],L[k])))k=j;
 const M=div(sum(L[k],U[k]),N(2)),VL=L.slice(),VU=U.slice();VL[k]=M;VU[k]=M;
 stack.push([VL,U,dep+1],[L,VU,dep+1]);
}
assert(accepted===329&&excluded===94&&maxDepth===19,"certificate count");
assert(le(F(1,10),sub(N(1),scale(16,F(1,20))))&&le(F(1,10),sub(N(1),scale(12,F(1,20))))&&le(N(9),div(scale(10,sub(N(1),F(1,20))),add(N(1),F(1,20)))),"thin analytical branch");
output({accepted,excluded,maxDepth,smallestExclusionMargin:show(minMargin),thin:"PASS"});

