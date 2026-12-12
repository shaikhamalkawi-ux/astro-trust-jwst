"""Exact rational certificate for joint fixed-stencil support completion."""
import json, hashlib, itertools, math, zipfile, sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
P2_SHA='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
def build(p):
 assert hashlib.sha256(p.read_bytes()).hexdigest()==P2_SHA
 with zipfile.ZipFile(p) as z:
  assert z.testzip() is None
  for line in z.read('SHA256SUMS.txt').decode().splitlines():
   h,n=line.split(None,1); assert hashlib.sha256(z.read(n.strip())).hexdigest()==h
  P=json.loads(z.read('results/PACKETS.json')); S=json.loads(z.read('results/SUPPORT.json'))
 C=sorted((r['candidate_index'],r['variant']) for r in S); ci={k:j for j,k in enumerate(C)}; D=defaultdict(dict)
 for r in P:
  xy=r['control_x'],r['control_y'];j=ci[r['candidate_index'],r['variant']]; u=frozenset(r['missing_offsets_21x21']);assert len(u)==len(r['missing_offsets_21x21']) and all(0<=v<441 for v in u) and j not in D[xy];D[xy][j]=u
 X=sorted(D);assert all(abs(x-a)>20 or abs(y-b)>20 for (x,y),(a,b) in itertools.combinations(X,2))
 B=[sum(j in D[x] and not D[x][j] for x in X) for j in range(len(C))];expected={(s['candidate_index'],s['variant']):s['exact_controls'] for s in S};assert all(B[j]==expected[k] for j,k in enumerate(C));d=[max(0,30-b) for b in B]
 O=[]
 for h,x in enumerate(X):
  pats=sorted(set(u for u in D[x].values() if u),key=lambda u:(len(u),sorted(u)))
  unions={frozenset().union(*ss) for k in range(1,len(pats)+1) for ss in itertools.combinations(pats,k)}
  for u in sorted(unions,key=lambda u:(len(u),sorted(u))):O.append((h,u,tuple(sorted(j for j,v in D[x].items() if v and v<=u))))
 return C,D,X,B,d,O

def certify(data,selection,l):
 C,D,X,B,d,O=data; pen=[F(0) for x in X]
 assert len(l)==len(C) and all(a>=0 for a in l)
 for h,u,cov in O:pen[h]=max(pen[h],sum((l[j] for j in cov),F(0))-len(u))
 lb=sum((a*b for a,b in zip(l,d)),F(0))-sum(pen)
 assert all(x in D and u<=frozenset().union(*D[x].values()) for x,u in selection.items())
 actual=[sum(j in D[x] and D[x][j]<=selection.get(x,frozenset()) for x in X) for j in range(len(C))];assert min(actual)>=30
 px={(x+(o%21)-10,y+(o//21)-10) for (x,y),u in selection.items() for o in u};cost=sum(map(len,selection.values()));assert len(px)==cost
 return lb,cost,actual

def solve(p):
 data=build(p);C,D,X,B,d,O=data;n=len(O);m=len(C); k=len(X);ir=[];ic=[];iv=[]
 for t,(h,u,cov) in enumerate(O):
  ir.append(m+h);ic.append(t);iv.append(1)
  for j in cov:ir.append(j);ic.append(t);iv.append(-1)
 A=coo_matrix((iv,(ir,ic)),shape=(m+k,n)).tocsr();b=np.r_[-np.array(d),np.ones(k)];c=np.array([len(u) for h,u,cov in O],float)
 lp=linprog(c,A_ub=A,b_ub=b,bounds=(0,None),method='highs');assert lp.success; print('LP',lp.fun,flush=True)
 l=[max(F(0),F(float(-v)).limit_denominator(100000)) for v in lp.ineqlin.marginals[:m]]
 mip=milp(c,integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(A,-np.inf,b),options={'time_limit':60,'mip_rel_gap':0});print('MILP',mip.message,mip.fun,getattr(mip,'mip_dual_bound',None),flush=True);assert mip.x is not None
 chosen=[t for t,x in enumerate(mip.x) if x>0.5];selection={X[O[t][0]]:O[t][1] for t in chosen};assert len(selection)==len(chosen)
 lb,cost,actual=certify(data,selection,l); per=[{'candidate_index':key[0],'variant':key[1],'original_exact':B[j],'final_exact':actual[j],'individual_minimum':sum(sorted(len(v[j]) for v in D.values() if j in v)[:30]),'dual_lambda':str(l[j])} for j,key in enumerate(C)]
 return {'scope':'Hypothetical access to missing values under frozen packets, not physical recovery, observing cost or flux accuracy.','status':'EXACT_CERTIFIED' if math.ceil(lb)==cost else 'FEASIBLE_NOT_CERTIFIED','context_count':m,'center_count':k,'option_count':n,'sum_independent_minima':sum(r['individual_minimum'] for r in per),'feasible_joint_pixel_positions':cost,'rational_lower_bound':str(lb),'integer_lower_bound':math.ceil(lb),'lp_objective':lp.fun,'mip_status':int(mip.status),'mip_dual_bound':float(mip.mip_dual_bound),'pair_values_if_both_required':2*cost,'triplet_values_if_all_required':3*cost,'contexts':per,'selection':[{'x':x,'y':y,'missing_offsets_21x21':sorted(u)} for (x,y),u in sorted(selection.items())]}
if __name__=='__main__':
 p=Path(sys.argv[1]);out=solve(p);Path(sys.argv[2]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print({k:v for k,v in out.items() if k not in ['contexts','selection']})
