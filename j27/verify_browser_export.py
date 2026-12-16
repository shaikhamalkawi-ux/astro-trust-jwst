"""Verify a browser JSON export against the independent Python proof checker."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from run_box import evaluate
from verify_outer_regions import check_tree
x=json.loads(Path(sys.argv[1]).read_text())
assert x['schema']=='ASTRO-TRUST-exact-box-J27'
r=x['result'];data=x['input'];D=int(r['scale'])
assert D>0 and F(r['guard'])==F(1,10**10)
for a,b in data['intervals']:
 assert F(a)<=F(b) and (F(a)*D).denominator==(F(b)*D).denominator==1
assert (F(data['source'])*D).denominator==1
ind=evaluate(data)
for k in ['n','median','exact_upper','negative_region','relaxed_outer','baseline_label']:
 assert r[k]==ind[k],k
if r['search']=='EXACT_VERIFIED':
 assert ind['search']=='EXACT_VERIFIED'
 for k in ['exact_outer','minimum_margin_exterior','label']:
  assert r[k]==ind[k],k
 l=[int(F(a)*D) for a,b in data['intervals']];u=[int(F(b)*D) for a,b in data['intervals']]
 for k,a,b in [('right',l,u),('negated_left',[-v for v in u],[-v for v in l])]:
  p=r['proofs'][k].copy()
  for j in ['max_num','root_bound_num']:p[j]=int(p[j])
  check_tree(a,b,p)
  boundary=F(r['exact_outer'][1 if k=='right' else 0]);expected=(F(p['max_num'],20*D)+F(1,10**10))*(1 if k=='right' else -1)
  assert boundary==expected,k
 print('PASS_EXACT_VERIFIED')
else:
 assert r['search']=='CAP_REACHED' and r['exact_outer'] is None and r['proofs'] is None and r['label']==r['baseline_label']
 print('PASS_BASELINE_ONLY_CAP; no exact outer certificate')
