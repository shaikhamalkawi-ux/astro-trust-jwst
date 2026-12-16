"""Exact finite vertex branch-and-bound; all arithmetic after scaling is integer.
Outputs a covering binary proof tree and endpoint witness for each orientation.
"""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from collections import Counter,defaultdict
from statistics import median
from hashlib import sha256
import json,csv,sys
T=F(1,10**10)
NODE_LIMIT=100000

def need(ok,msg):
 if not ok:raise ValueError(msg)
def write(p,x):p.write_text(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n')
def med2(x):
 a=sorted(x);n=len(a);return a[(n-1)//2]+a[n//2]
def solve(l,u,limit=NODE_LIMIT):
 n=len(l);k,w=divmod(19*(n-1),20)
 def q20(v):
  a=sorted(v);return (20-w)*a[k]+w*a[min(k+1,n-1)]
 def obj(x):
  c=med2(x);return q20([max(t,c-t) for t in x])
 def bound(lo,hi):
  c=med2(hi);vals=[max(b,c-a) for a,b in zip(lo,hi)];return q20(vals),c,vals
 incumbent=obj(l);witness=list(l)
 if obj(u)>incumbent:incumbent,witness=obj(u),list(u)
 nodes=0
 def visit(lo,hi):
  nonlocal incumbent,witness,nodes
  nodes+=1
  need(nodes<=limit,'node cap: not certified')
  ub,c,vals=bound(lo,hi)
  if ub<=incumbent:return None
  tail=sorted(range(n),key=lambda i:(vals[i],i),reverse=True)[:n-k]
  critical=[i for i in tail if lo[i]<hi[i] and c-lo[i]>hi[i]]
  x=list(hi)
  for i in critical:x[i]=lo[i]
  v=obj(x)
  if v>incumbent:incumbent,witness=v,x
  if ub<=incumbent:return None
  need(bool(critical),'unrealized bound without branching coordinate')
  i=max(critical,key=lambda i:(c-lo[i]-hi[i],hi[i]-lo[i],-i))
  a=list(hi);a[i]=lo[i];b=list(lo);b[i]=hi[i]
  return [i,visit(lo,a),visit(b,hi)]
 proof=visit(l,u)
 return dict(max_num=incumbent,root_bound_num=bound(l,u)[0],witness_bits=''.join('0' if t==a else '1' for t,a in zip(witness,l)),proof=proof,nodes=nodes)

def q(v):
 v=sorted(v);k,w=divmod(19*(len(v)-1),20);return ((20-w)*v[k]+w*v[min(k+1,len(v)-1)])/20

def oldmax(l,u,s):
 L,U=median(l),median(u);n=len(l)
 def endpoint(c):
  g=max(F(0),sorted(l)[n//2]-c,c-sorted(u)[n//2-1]) if n%2==0 else F(0)
  return q([max(F(0),a-c,c-b,g) for a,b in zip(l,u)])
 ql,qu=endpoint(L),endpoint(U);A=U-qu;B=L+ql
 return max(A-s,s-B),A,B,L,U

def run(inp,out):
 out.mkdir(exist_ok=True,parents=True)
 d=json.loads(inp.read_text());certs=[];rows=[]
 for case in d['cases']:
  l,u=map(list,zip(*[(F(a),F(b)) for a,b in case['intervals']]));s=F(case['s']);D=lcm(*(x.denominator for x in l+u));li=[int(x*D) for x in l];ui=[int(x*D) for x in u]
  R=solve(li,ui);N=solve([-x for x in ui],[-x for x in li]);right=F(R['max_num'],20*D);left=-F(N['max_num'],20*D);oldright=F(R['root_bound_num'],20*D);oldleft=-F(N['root_bound_num'],20*D)
  M,A,B,L,U=oldmax(l,u,s);need(M==F(case['old_upper']),'J25 exact upper mismatch: '+case['context']);need(oldleft<=left<=L<=U<=right<=oldright,'nesting')
  # Uniform exceedance with guard iff s < left-T or s > right+T.
  up=s<left-T or s>right+T;old_up=s<oldleft-T or s>oldright+T;down=M<-T
  need(not(up and down),'contradictory certificate')
  certs.append(dict(context=case['context'],scale=D,right=R,negated_left=N))
  exact_min=(left-s if s<=L else s-right if s>=U else None)
  rows.append(dict(context=case['context'],cohort=case['cohort'],kind=case['kind'],n=len(l),original_state=case['original_state'],s=str(s),L=str(L),U=str(U),inner_left=str(A+T),inner_right=str(B-T),outer_left=str(left-T),outer_right=str(right+T),relaxed_outer_left=str(oldleft-T),relaxed_outer_right=str(oldright+T),left_improvement=str(left-oldleft),right_improvement=str(oldright-right),width_reduction=str((oldright-oldleft)-(right-left)),width_reduction_fraction=str(((oldright-oldleft)-(right-left))/(oldright-oldleft+2*T)),measured_uniform_above=up,old_measured_uniform_above=old_up,measured_uniform_not_above=down,exact_min_when_outside_median='' if exact_min is None else str(exact_min),left_nodes=N['nodes'],right_nodes=R['nodes']))
 write(out/'CERTIFICATES.json',dict(guard=str(T),input_sha256=sha256(inp.read_bytes()).hexdigest(),cases=certs))
 with (out/'OUTER_REGIONS.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 groups={}
 for name in sorted(set(r['cohort'] for r in rows)):
  rs=[r for r in rows if r['cohort']==name];red=[F(r['width_reduction_fraction']) for r in rs];groups[name]=dict(n=len(rs),left_tighter=sum(F(r['left_improvement'])>0 for r in rs),right_tighter=sum(F(r['right_improvement'])>0 for r in rs),any_tighter=sum(x>0 for x in red),median_width_reduction_percent=100*float(median(red)),max_width_reduction_percent=100*float(max(red)),uniform_above=sum(r['measured_uniform_above'] for r in rs),uniform_not_above=sum(r['measured_uniform_not_above'] for r in rs),outside_median=sum(bool(r['exact_min_when_outside_median']) for r in rs),nodes=sum(r['left_nodes']+r['right_nodes'] for r in rs))
 red=[F(r['width_reduction_fraction']) for r in rows];best=max(rows,key=lambda r:F(r['width_reduction_fraction']))
 summary=dict(contexts=len(rows),exact_boundary_optimizations=2*len(rows),natural_insufficient_hold=len(d['insufficient_control_holds']),node_cap_per_orientation=NODE_LIMIT,nodes=sum(r['left_nodes']+r['right_nodes'] for r in rows),max_nodes=max(max(r['left_nodes'],r['right_nodes']) for r in rows),all_any_tighter=sum(x>0 for x in red),all_left_tighter=sum(F(r['left_improvement'])>0 for r in rows),all_right_tighter=sum(F(r['right_improvement'])>0 for r in rows),all_median_width_reduction_percent=100*float(median(red)),all_max_width_reduction_percent=100*float(max(red)),all_uniform_above=sum(r['measured_uniform_above'] for r in rows),all_uniform_not_above=sum(r['measured_uniform_not_above'] for r in rows),all_outside_median=sum(bool(r['exact_min_when_outside_median']) for r in rows),groups=groups,max_improvement_context=best['context'],scope='Retrospective exact scalar-box outer region; no new RATE re-extraction, observational detections or state changes.')
 (out/'SUMMARY.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
