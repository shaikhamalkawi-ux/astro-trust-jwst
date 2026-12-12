// Run with node companion_test.js; uses the exact core embedded in the HTML.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const h=fs.readFileSync(__dirname+'/exact-companion.html','utf8');const m=h.match(/<script id="core">([\s\S]*?)<\/script>/);assert(m);const ctx={module:{exports:{}}};vm.createContext(ctx);vm.runInContext(m[1],ctx);const C=ctx.module.exports;const r=Array.from({length:30},(_,i)=>[String(i-15),String(i-15)]);assert.equal(C.evaluate(['0','0'],r,'0','0',null).certificate,'NOT_ABOVE');assert.equal(C.evaluate(['100','100'],r,'0','0',null).certificate,'NOT_CERTIFIED');assert.equal(C.evaluate(['0','0'],r,'0','0',{n:29,epsilon:'0.000001'}).effectiveSourceRadius,'29/250000');assert.equal(C.budget({contexts:['A','B','C'].map((name,i)=>({name,required:1,packets:[['p','q'],['unique'+i]]}))}).minimum,2);assert.throws(()=>C.evaluate(['0','0'],r,'-1','0',null));assert.throws(()=>C.evaluate(['2','1'],r,'0','0',null));console.log('PASS standalone companion smoke tests');

// Finite synthetic grid replay (not an independent proof of the endpoint theorem).
let checked=0,attained=0,seed=42;
const rand=()=>{seed=(1664525*seed+1013904223)>>>0;return seed%3};
function realized(s,x){const a=[...x].sort((a,b)=>a-b),n=a.length,m=n%2?a[(n-1)/2]:(a[n/2-1]+a[n/2])/2;const d=a.map(v=>Math.abs(v-m)).sort((a,b)=>a-b),k=19*(n-1),i=Math.floor(k/20),r=k%20;return Math.abs(s-m)-((20-r)*d[i]+r*d[Math.min(i+1,n-1)])/20}
for(let j=0;j<80;j++){const n=4+j%2,rows=Array.from({length:n},()=>{const l=rand()-1;return [l,l+rand()]});const s=[-1,2],u=C.upper(s.map(x=>BigInt(x)*C.SCALE),rows.map(r=>r.map(x=>BigInt(x)*C.SCALE)));let best=-Infinity;
function rec(x){if(x.length===n){for(const v of s){const z=realized(v,x);best=Math.max(best,z);assert(z<=Number(u)/Number(C.DEN)+1e-10);checked++}return}const [l,h]=rows[x.length];for(let v=l;v<=h;v+=.5)rec([...x,v])}rec([]);if(Math.abs(best-Number(u)/Number(C.DEN))<1e-10)attained++}
assert.equal(checked,25448);assert.equal(attained,80);console.log('PASS 80 synthetic grids / 25448 completions');
