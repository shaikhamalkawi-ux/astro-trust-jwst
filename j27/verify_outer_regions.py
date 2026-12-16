"""Independent proof-tree verifier. Does not import the optimizing code.
Verifies complete vertex partition, every leaf upper bound, and attaining witness.
Uses separate integer-rank arithmetic; rechecks declared scalar region fields.
"""
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
from statistics import median
from collections import Counter
import json,csv,sys,copy
F=Fraction;T=F(1,10**10)
def require(condition,message):
 if not condition:raise ValueError(message)
def weighted(v):
 ordered=sorted(v);j=(19*(len(v)-1))//20;r=19*(len(v)-1)-20*j
 return 20*ordered[j]+r*(ordered[min(j+1,len(v)-1)]-ordered[j])
def double_center(v):
 ordered=sorted(v);h=len(v)//2
 return 2*ordered[h] if len(v)%2 else ordered[h-1]+ordered[h]
def endpoint_obj(v):
 d=double_center(v)
 return weighted([max(x,d-x) for x in v])
def leaf_bound(lo,hi):
 d=double_center(hi)
 return weighted([max(b,d-a) for a,b in zip(lo,hi)])
def check_tree(lo,hi,c):
 bits=c['witness_bits'];require(len(bits)==len(lo) and set(bits)<={'0','1'},'witness bits')
 x=[a if t=='0' else b for a,b,t in zip(lo,hi,bits)]
 target=c['max_num'];require(type(target)==int and endpoint_obj(x)==target,'witness objective')
 require(leaf_bound(lo,hi)==c['root_bound_num'],'root bound')
 count=0;leaves=0
 def visit(a,b,node):
  nonlocal count,leaves
  count+=1
  if node is None:
   leaves+=1;require(leaf_bound(a,b)<=target,'unclosed leaf upper bound');return
  require(type(node)==list and len(node)==3 and type(node[0])==int,'invalid branch')
  i=node[0];require(0<=i<len(a) and a[i]<b[i],'invalid or repeated split')
  left_hi=b.copy();left_hi[i]=a[i];right_lo=a.copy();right_lo[i]=b[i]
  visit(a,left_hi,node[1]);visit(right_lo,b,node[2])
 visit(lo,hi,c['proof']);require(count==c['nodes'] and count==2*leaves-1,'tree accounting')
 return count,leaves

def main(inp,out):
 raw=inp.read_bytes();d=json.loads(raw);c=json.loads((out/'CERTIFICATES.json').read_text());require(c['input_sha256']==sha256(raw).hexdigest() and F(c['guard'])==T,'input lock')
 r={x['context']:x for x in csv.DictReader((out/'OUTER_REGIONS.csv').open())}; proofs={x['context']:x for x in c['cases']}; require(len(r)==len(proofs)==len(d['cases'])==333,'roster')
 stats=Counter();examples=[]
 for x in d['cases']:
  key=x['context'];p=proofs.pop(key);row=r.pop(key);D=p['scale'];l=[];u=[]
  for a,b in x['intervals']:
   a,b=F(a)*D,F(b)*D;require(a.denominator==b.denominator==1 and a<=b,'exact input scale');l.append(a.numerator);u.append(b.numerator)
  stats['control_intervals']+=len(l);nl=[-b for b in u];nu=[-a for a in l]
  for lo,hi,orientation in [(l,u,'right'),(nl,nu,'negated_left')]:
   n,leaves=check_tree(lo,hi,p[orientation]);stats['nodes']+=n;stats['leaves']+=leaves;stats['exact_boundaries']+=1
  L,U=F(double_center(l),2*D),F(double_center(u),2*D);left=-F(p['negated_left']['max_num'],20*D);right=F(p['right']['max_num'],20*D);oldleft=-F(p['negated_left']['root_bound_num'],20*D);oldright=F(p['right']['root_bound_num'],20*D);s=F(x['s'])
  for field,val in [('L',L),('U',U),('outer_left',left-T),('outer_right',right+T),('relaxed_outer_left',oldleft-T),('relaxed_outer_right',oldright+T),('width_reduction',(left-oldleft)+(oldright-right)),('width_reduction_fraction',((left-oldleft)+(oldright-right))/(oldright-oldleft+2*T))]:require(F(row[field])==val,'output '+field)
  require(oldleft<=left<=L<=U<=right<=oldright,'outer nesting')
  require((row['measured_uniform_above']=='True')==(s<left-T or s>right+T),'positive state');require((row['measured_uniform_not_above']=='True')==(F(x['old_upper'])<-T),'negative state')
  if s<=L or s>=U:require(F(row['exact_min_when_outside_median'])==(left-s if s<=L else s-right),'exact exterior lower margin')
  else:require(row['exact_min_when_outside_median']=='','interior lower margin not claimed')
  # Guard boundary and an interior hypothetical source in every strict improvement band.
  for t in [left-T,right+T,L,U]:require(not(t<left-T or t>right+T),'guard boundary')
  for a,b,side in [(oldleft-T,left-T,'left'),(right+T,oldright+T,'right')]:
   if a<b:
    t=(a+b)/2;require((t<left-T or t>right+T) and not(t<oldleft-T or t>oldright+T),'improved hypothetical source');stats['strict_improvement_bands']+=1
  if p['right']['proof'] is not None and not examples:examples=[(l,u,p['right'])]
  stats['contexts']+=1
 require(not r and not proofs,'orphan result')
 # Deliberate corruptions must fail; selected nontrivial proof.
 l,u,p=examples[0];mutants=[]
 m=copy.deepcopy(p);m['max_num']+=1;mutants.append(m)
 m=copy.deepcopy(p);m['proof']=None;mutants.append(m)
 m=copy.deepcopy(p);m['proof'][0]=len(l);mutants.append(m)
 m=copy.deepcopy(p);m['witness_bits']='2'+m['witness_bits'][1:];mutants.append(m)
 m=copy.deepcopy(p);m['root_bound_num']+=1;mutants.append(m)
 for bad in mutants:
  try:check_tree(l,u,bad)
  except ValueError:stats['corruptions_rejected']+=1
  else:raise ValueError('corrupted proof accepted')
 qa=dict(status='PASS_EXACT_VERTEX_CERTIFICATES',**dict(stats));(out/'VERIFIER_QA.json').write_text(json.dumps(qa,indent=2,sort_keys=True)+'\n');print(qa)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
