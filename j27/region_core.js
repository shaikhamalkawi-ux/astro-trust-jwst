/* ASTRO-TRUST exact finite-box companion. Integer arithmetic, no network.
 * Algorithm: J26 vertex attainment, J25 exact upper margin, J27 fixed-order stopping.
 * Inputs are finite rational/decimal strings; T=1e-10. */
(function(root){'use strict';
const abs=a=>a<0n?-a:a,max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,sort=a=>a.slice().sort((x,y)=>x<y?-1:x>y?1:0);
function gcd(a,b){a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a}
function frac(v){let s=String(v).trim();if(s.length>150)throw Error('Number too long');let a,b;if(/^[-+]?\d+\/\d+$/.test(s)){[a,b]=s.split('/').map(BigInt)}else if(/^[-+]?(?:\d+(?:\.\d*)?|\.\d+)$/.test(s)){let sign=s.startsWith('-')?-1n:1n;let [whole,part='']=s.replace(/^[-+]/,'').split('.');a=sign*BigInt((whole||'0')+part);b=10n**BigInt(part.length)}else throw Error('Use a finite decimal or fraction (no scientific notation)');if(b<=0n)throw Error('Denominator must be positive');let g=gcd(a,b);return [a/g,b/g]}
function format(n,d){let g=gcd(n,d);return d/g===1n?String(n/g):`${n/g}/${d/g}`}
function med2(a){let v=sort(a),n=v.length;return v[Math.floor((n-1)/2)]+v[Math.floor(n/2)]}
function q20(a){let v=sort(a),z=19*(v.length-1),k=Math.floor(z/20),w=z%20;return BigInt(20-w)*v[k]+BigInt(w)*v[Math.min(k+1,v.length-1)]}
function obj(a){let c=med2(a);return q20(a.map(x=>max(x,c-x)))}
function bound(a,b){let c=med2(b),v=b.map((x,i)=>max(x,c-a[i]));return [q20(v),c,v]}
function solve(l,u,limit=10000){let best=obj(l),witness=l.slice(),n=l.length,k=Math.floor(19*(n-1)/20),nodes=0;if(obj(u)>best){best=obj(u);witness=u.slice()}
 function visit(a,b){if(++nodes>limit)throw Error('NODE_CAP');let [ub,c,v]=bound(a,b);if(ub<=best)return null;
  let tail=v.map((_,i)=>i).sort((i,j)=>v[i]>v[j]?-1:v[i]<v[j]?1:j-i).slice(0,n-k);
  let crit=tail.filter(i=>a[i]<b[i]&&c-a[i]>b[i]);let x=b.slice();for(let i of crit)x[i]=a[i];let z=obj(x);if(z>best){best=z;witness=x}
  if(ub<=best)return null;if(!crit.length)throw Error('Unrealized bound');crit.sort((i,j)=>{let p=c-a[i]-b[i],q=c-a[j]-b[j];if(p!==q)return p>q?-1:1;p=b[i]-a[i];q=b[j]-a[j];return p!==q?(p>q?-1:1):i-j});let i=crit[0],hi=b.slice(),lo=a.slice();hi[i]=a[i];lo[i]=b[i];return [i,visit(a,hi),visit(lo,b)]}
 let proof=visit(l,u);return {max_num:best,root_bound_num:bound(l,u)[0],witness_bits:witness.map((v,i)=>v===l[i]?'0':'1').join(''),proof,nodes};}
// A separate checker recomputes every leaf bound and the attaining vertex.
function verify(l,u,p){function rank(v){let t=sort(v),i=Math.floor(19*(t.length-1)/20),r=19*(t.length-1)-20*i;return 20n*t[i]+BigInt(r)*(t[Math.min(i+1,t.length-1)]-t[i])}
 function center(v){let t=sort(v),h=Math.floor(t.length/2);return t.length%2?2n*t[h]:t[h-1]+t[h]}
 function ub(a,b){let c=center(b);return rank(b.map((v,i)=>v>c-a[i]?v:c-a[i]))}
 if(p.witness_bits.length!==l.length||!/^[01]+$/.test(p.witness_bits))throw Error('Invalid witness');let x=l.map((v,i)=>p.witness_bits[i]==='0'?v:u[i]),c=center(x);if(rank(x.map(v=>v>c-v?v:c-v))!==p.max_num||ub(l,u)!==p.root_bound_num)throw Error('Invalid root/witness');let count=0,leaves=0;
 function go(a,b,t){count++;if(t===null){if(ub(a,b)>p.max_num)throw Error('Unclosed leaf');leaves++;return}if(!Array.isArray(t)||t.length!==3||!Number.isInteger(t[0])||t[0]<0||t[0]>=a.length||a[t[0]]>=b[t[0]])throw Error('Invalid split');let i=t[0],hi=b.slice(),lo=a.slice();hi[i]=a[i];lo[i]=b[i];go(a,hi,t[1]);go(lo,b,t[2])}
 go(l,u,p.proof);if(count!==p.nodes||count!==2*leaves-1)throw Error('Invalid count');return true}
function upper(l,u,s){let n=l.length,sl=sort(l),su=sort(u),L=med2(l),U=med2(u);function q(c){let gap=n%2?0n:max(0n,max(2n*sl[n/2]-c,c-2n*su[n/2-1]));return q20(l.map((a,i)=>max(gap,max(0n,max(2n*a-c,c-2n*u[i])))))}let A=20n*U-q(U),B=20n*L+q(L);return {L,U,A,B,M:max(A-40n*s,40n*s-B)}}
function prepare(data){let n=data.intervals.length;if(n<1||n>300)throw Error('Use 1–300 control intervals');let all=[frac(data.source),...data.intervals.flatMap(x=>{if(!Array.isArray(x)||x.length!==2)throw Error('Expected lower,upper');return x.map(frac)})];let D=10n**10n;for(let [a,b] of all){D=D/gcd(D,b)*b;if(String(D).length>220)throw Error('Combined denominator too large')};let z=all.map(([a,b])=>a*(D/b)),s=z.shift(),l=[],u=[];for(let i=0;i<n;i++){let a=z[2*i],b=z[2*i+1];if(a>b)throw Error(`Reversed interval at row ${i+1}`);l.push(a);u.push(b)}return {s,l,u,D}}
function analyze(l,u,s,D,limit){let {L,U,A,B,M}=upper(l,u,s),al=u.map(x=>-x),au=l.map(x=>-x),t=D/10000000000n,rl=-bound(al,au)[0]-20n*t,rr=bound(l,u)[0]+20n*t,neg=M< -40n*t;
 let base=neg?'NOT_ABOVE':(20n*s<rl||20n*s>rr)?'ABOVE':'NOT_CERTIFIED';let out={n:l.length,median:[format(L,2n*D),format(U,2n*D)],exact_upper:format(M,40n*D),negative_region:[format(A+40n*t,40n*D),format(B-40n*t,40n*D)],relaxed_outer:[format(rl,20n*D),format(rr,20n*D)],exact_outer:null,search:'CAP_REACHED',baseline_label:l.length<30?'HOLD_INSUFFICIENT_SUPPORT':base,label:l.length<30?'HOLD_INSUFFICIENT_SUPPORT':base,proofs:null};
 let p,q;try{p=solve(l,u,limit);q=solve(al,au,limit)}catch(e){if(e.message==='NODE_CAP')return out;throw e}verify(l,u,p);verify(al,au,q);let left=-q.max_num,right=p.max_num;
 out.search='EXACT_VERIFIED';out.exact_outer=[format(left-20n*t,20n*D),format(right+20n*t,20n*D)];out.label=l.length<30?'HOLD_INSUFFICIENT_SUPPORT':neg?'NOT_ABOVE':20n*s<left-20n*t||20n*s>right+20n*t?'ABOVE':'NOT_CERTIFIED';out.minimum_margin_exterior=2n*s<=L?format(left-20n*s,20n*D):2n*s>=U?format(20n*s-right,20n*D):null;out.proofs={right:p,negated_left:q};out.nodes=p.nodes+q.nodes;return out}
function evaluate(data,limit=10000){let {l,u,s,D}=prepare(data);let result=analyze(l,u,s,D,limit);return {...result,scale:String(D),guard:'1/10000000000'}}
// Fixed row-order scalar disclosure demo. No claim of optimum over orders.
function replay(data,limit=10000){let {l,u,s,D}=prepare(data);let n=data.intervals.length;for(let r of data.reveals){let [,b]=frac(r.value),nd=D/gcd(D,b)*b;if(String(nd).length>220)throw Error('Combined denominator too large');let f=nd/D;l=l.map(x=>x*f);u=u.map(x=>x*f);s*=f;D=nd;}if(n<30)throw Error('Reveal demonstration requires 30 controls');let ids=new Set(),spent=0,base=null,enhanced=null,steps=[],cap=false;
 for(let r of data.reveals){if(!Number.isInteger(r.index)||r.index<0||r.index>=n||ids.has(r.index)||!Number.isSafeInteger(r.cost)||r.cost<0)throw Error('Invalid reveal row');ids.add(r.index);let [a,b]=frac(r.value);let v=a*(D/b);if(v<l[r.index]||v>u[r.index])throw Error('Reveal outside original interval')}
 for(let k=0;k<=data.reveals.length;k++){let x=analyze(l,u,s,D,limit);let a=x.baseline_label,b=x.label;if(x.search!=='EXACT_VERIFIED')cap=true;steps.push({prefix:k,cost:spent,baseline:a,enhanced:b,search:x.search});if(!base&&a!=='NOT_CERTIFIED')base={prefix:k,cost:spent,label:a};if(!enhanced&&b!=='NOT_CERTIFIED')enhanced={prefix:k,cost:spent,label:b};if(base&&enhanced)break;if(k<data.reveals.length){let r=data.reveals[k],[a,b]=frac(r.value);l[r.index]=u[r.index]=a*(D/b);spent+=r.cost}}
 return {baseline:base,enhanced,steps,cap,scope:'Fixed supplied order; costs are scalar values. No oracle used by decision function.'}}
const api={frac,format,prepare,solve,verify,upper,evaluate,replay};if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.AstroRegion=api;
})(typeof window!=='undefined'?window:globalThis);
