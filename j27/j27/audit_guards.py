from pathlib import Path
import sys,copy,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from solve_outer_regions import solve
from verify_outer_regions import check_tree
from fractions import Fraction as F
P=Path(__file__).resolve().parent
# A real archived nontrivial prefix problem; use an intentionally tiny synthetic search budget.
from hashlib import sha256
cases={x['context']:x for x in json.loads((P/'FROZEN_PUBLIC_INPUTS.json').read_text())};secret=json.loads((P/'ORACLE_PRIVATE.json').read_text());proofs=json.loads((P/'EXACT_PREFIX_PROOFS.json').read_text())
p=next(x for x in proofs.values() if x['proof']['nodes']>1);c=cases[p['context']];D=p['scale'];l=[];u=[]
for i,(a,b) in zip(c['ids'],c['intervals']):
 if i in p['revealed']:a=b=secret[c['context']][str(i)]
 l.append(int(F(a)*D));u.append(int(F(b)*D))
if p['side']=='left':l,u=[-v for v in u],[-v for v in l]
try:solve(l,u,limit=1)
except ValueError as e:assert 'node cap' in str(e)
else:raise AssertionError('cap returned result')
# Corrupt a nontrivial proof's branch, witness, root, and node count; independent tree check must fail.
base=p['proof'];mutants=[]
for field in ['max_num','root_bound_num','nodes']:
 z=copy.deepcopy(base);z[field]+=1;mutants.append(z)
z=copy.deepcopy(base);z['proof']=None;mutants.append(z)
z=copy.deepcopy(base);z['witness_bits']='2'+z['witness_bits'][1:];mutants.append(z)
rejected=0
for z in mutants:
 try:check_tree(l,u,z)
 except ValueError:rejected+=1
 else:raise AssertionError('accepted corrupted tree')
qa={'status':'PASS','tiny_cap_fail_closed':True,'proof_mutations_rejected':rejected,'scope':'One real archived prefix with an artificial one-node limit; no claim about stress at default cap.'};(P/'GUARD_QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(qa)
