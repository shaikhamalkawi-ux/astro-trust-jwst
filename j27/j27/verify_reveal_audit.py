"""Independent verification of first stopping prefixes and exact proof trees.
Does not import the replay algorithm or the optimizer. The archived oracle is used only
for reconstructing observed prefixes and scoring full reference after the fact.
"""
from pathlib import Path
import json,csv,sys,hashlib,collections
from fractions import Fraction as F
from statistics import median
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify_outer_regions import check_tree
P=Path(__file__).resolve().parent; T=F(1,10**10)
def load(n):return json.loads((P/n).read_text())
def q(x):
 v=sorted(x);j,r=divmod(19*(len(v)-1),20);return v[j]+F(r,20)*(v[min(j+1,len(v)-1)]-v[j])
def g(x,s):
 m=median(x);return abs(s-m)-q([abs(t-m) for t in x])
def exact_upper(l,u,s):
 n=len(l);r=[]
 for m in (median(l),median(u)):
  gap=max(F(0),sorted(l)[n//2]-m,m-sorted(u)[n//2-1]) if n%2==0 else F(0)
  r.append(abs(s-m)-q([max(F(0),a-m,m-b,gap) for a,b in zip(l,u)]))
 return max(r)
def oriented(l,u,s):
 if s<median(l):return [-x for x in u],[-x for x in l],-s,'left'
 if s>median(u):return l,u,s,'right'
 return None
cases={c['context']:c for c in load('FROZEN_PUBLIC_INPUTS.json')}; oracle={k:{int(i):F(v) for i,v in x.items()} for k,x in load('ORACLE_PRIVATE.json').items()}; proofs=load('EXACT_PREFIX_PROOFS.json'); rows=list(csv.DictReader((P/'REVEAL_MATCHED.csv').open()));stats=collections.Counter();seen=set();proof_keys=set()
def box(c,seq,k):
 seen=set(seq[:k]);l=[];u=[]
 for i,(a,b) in zip(c['ids'],c['intervals']):
  a,b=F(a),F(b)
  if i in seen:
   v=oracle[c['context']][i];assert a<=v<=b;a=b=v
  l.append(a);u.append(b)
 return l,u,seen

def positive(l,u,s,c,ids,enhanced):
 o=oriented(l,u,s)
 if o is None:return False
 a,b,t,side=o;bound=q([max(y,2*median(b)-x) for x,y in zip(a,b)])
 if t-bound>T:return True
 if not enhanced:return False
 if any(g(x,t)<=T for x in (a,b)):return False
 key=hashlib.sha256((c['context']+'|'+','.join(map(str,sorted(ids)))).encode()).hexdigest();p=proofs[key];assert p['context']==c['context'] and p['revealed']==sorted(ids) and p['side']==side and p['scale']==2**150
 D=p['scale'];assert all((x*D).denominator==1 for x in a+b);check_tree([int(x*D) for x in a],[int(x*D) for x in b],p['proof']);result=t-F(p['proof']['max_num'],20*D)>T;assert (p['decision']=='A')==result;proof_keys.add(key);return result
for r in rows:
 c=cases[r['context']];seq=c['orders'][r['policy']];s=F(c['s']);cost=dict(zip(c['ids'],c['costs']));key=(r['context'],r['policy']);assert key not in seen;seen.add(key)
 full=[oracle[c['context']][i] for i in c['ids']];truth=g(full,s);assert abs(truth)>T and r['label']==('A' if truth>0 else 'N')
 assert set(seq)=={i for i,v in cost.items() if v>0} and len(seq)==len(set(seq))
 for method,enh in [('baseline',False),('enhanced',True)]:
  k=int(r[method+'_packets']);assert 0<=k<=len(seq);assert sum(cost[i] for i in seq[:k])==int(r[method+'_values'])
  l,u,ids=box(c,seq,k);assert all(a<=v<=b for a,b,v in zip(l,u,full))
  if r['label']=='N':assert exact_upper(l,u,s)<-T
  else:assert positive(l,u,s,c,ids,enh)
  if k:
   l,u,ids=box(c,seq,k-1)
   # Uniform strict certificates persist under nested boxes. Refuting the preceding prefix refutes every earlier one.
   if r['label']=='N':assert exact_upper(l,u,s)>=-T
   else:assert not positive(l,u,s,c,ids,enh)
   stats['preceding_prefixes_refuted']+=1
  stats['certified_stops']+=1
 assert int(r['baseline_packets'])==int(r['historical_packets']) and int(r['baseline_values'])==int(r['historical_values'])
 assert int(r['saved_values'])==int(r['baseline_values'])-int(r['enhanced_values'])>=0 and int(r['saved_packets'])==int(r['baseline_packets'])-int(r['enhanced_packets'])>=0
 stats['paths']+=1;stats['improved_paths']+=int(r['saved_values'])>0
assert len(seen)==93*19 and len(cases)==93
# Check all exact search proofs, not just those used at first stops.
for key,p in proofs.items():
 c=cases[p['context']];D=p['scale'];s=F(c['s']);l,u,ids=box(c,p['revealed'],len(p['revealed']));a,b,t,side=oriented(l,u,s);assert side==p['side']
 assert key==hashlib.sha256((p['context']+'|'+','.join(map(str,sorted(ids)))).encode()).hexdigest()
 check_tree([int(x*D) for x in a],[int(x*D) for x in b],p['proof']);assert (t-F(p['proof']['max_num'],20*D)>T)==(p['decision']=='A');stats['all_prefix_trees_verified']+=1
qa={'status':'PASS',**stats,'proofs_used_in_stop_checks':len(proof_keys),'full_reference_labels_correct':len(rows),'scope':'independent code path; no independent human or physical calibration'};(P/'REVEAL_VERIFIER_QA.json').write_text(json.dumps(qa,indent=2,sort_keys=True)+'\n');print(qa)
