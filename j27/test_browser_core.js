/* Exact cross-language fixture and mutation checks for the standalone core. */
const fs=require('fs'),assert=require('assert'),core=require('./region_core.js');
let data=JSON.parse(fs.readFileSync(process.argv[2]||'synthetic_fixtures.json','utf8'));
let boundaries=0;for(const item of data){let r=core.evaluate(item.input,100000);assert.equal(r.search,'EXACT_VERIFIED');for(let k of ['median','exact_upper','negative_region','relaxed_outer','exact_outer','label','baseline_label','minimum_margin_exterior'])assert.deepStrictEqual(r[k],item.expected[k],item.name+' '+k);boundaries+=2;}
const x=core.prepare(data.find(x=>x.input.intervals.length>=2).input);let p=core.solve(x.l,x.u,100000);core.verify(x.l,x.u,p);assert.throws(()=>core.verify(x.l,x.u,{...p,max_num:p.max_num+1n}));assert.throws(()=>core.evaluate({source:'0',intervals:[['2','1']]}));assert.throws(()=>core.evaluate({source:'NaN',intervals:[['0','1']]}));
if(process.argv[3]){let d=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));let r=core.replay(d.input,100000);assert.deepStrictEqual(r.baseline,d.expected.baseline);assert.deepStrictEqual(r.enhanced,d.expected.enhanced);assert.equal(r.cap,false);}
console.log(JSON.stringify({status:'PASS',boxes:data.length,verified_boundaries:boundaries,invalid_and_mutation_checks:3},null,2));
