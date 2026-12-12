#!/usr/bin/env python3
"""Post-result diagnostic on frozen public PANORAMIC ledger: percentile vs complete-reference gate.
No new data, no parameter selection, no physical admission. Standard library only.
Usage: python sensitivity_q_k.py ASTRO_TRUST_J20_Public_Ledgers.zip new_output_dir
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import argparse, hashlib, io, json, statistics, zipfile, csv
p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
sha=lambda b:hashlib.sha256(b).hexdigest()
archive=a.archive.read_bytes();assert sha(archive)=='7b409aa2630fc0fb5807fb19b3f63ebc8f1944e13b2a6049052a72ff32026113'
def check(b):
 z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;assert len(z.namelist())==len(set(z.namelist()))
 for line in z.read('SHA256SUMS.txt').decode().splitlines():
  h,n=line.split(maxsplit=1);assert sha(z.read(n.lstrip('* ')))==h
 return z
z=check(archive);z18=check(z.read('J18_PUBLIC_INPUT.zip'));z17=check(z18.read('inherited/91ANAS_J17_ContrastError_Reproducibility.zip'));z4=check(z17.read('inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip'));z2=check(z4.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip'))
load=lambda n:json.loads(z2.read('results/'+n+'.json'))
pack,ctx,supp=map(load,['PACKETS','CONTEXTS','SUPPORT']);assert (len(pack),len(ctx),len(supp))==(5468,132,44)
key=lambda r:(r['candidate_index'],r['variant']); ck=lambda r:(*key(r),r['pair']); rows=defaultdict(list)
for r in pack:rows[key(r)].append(r)
B={key(r):r['exact_controls'] for r in supp};assert len(B)==44
for k,rr in rows.items():assert B[k]==sum(not r['missing_offsets_21x21'] for r in rr)
P=[F(37,40),F(19,20),F(39,40)]; K=[15,20,25,30,35,40];T=F(1,10**10); pair={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)}
def q95(x,p):
 a=sorted(x);t=p*(len(a)-1);i=int(t);w=t-i;return (1-w)*a[i]+w*a[min(i+1,len(a)-1)]
def med2(x):
 a=sorted(x);return (a[(len(a)-1)//2]+a[len(a)//2])/2
bounds=[];constructive_checks=0
for r in sorted(ctx,key=ck):
 i,j=pair[r['pair']];b=[[[F(x) for x in v] for v in x['branch_aperture_intervals']] for x in rows[key(r)]]; l=[v[j][0]-v[i][1] for v in b];u=[v[j][1]-v[i][0] for v in b];s=F(r['source_delta']);n=len(l);assert n==r['n_all_controls'] and B[key(r)]==r['n_exact_controls']
 L,U=med2(l),med2(u);h=n//2
 rec={'candidate_index':r['candidate_index'],'variant':r['variant'],'pair':r['pair'],'complete_controls':B[key(r)],'total_controls':n,'upper':{}}
 for p in P:
  assert n%2 or p>=F(h,n-1)
  v=[];w=[]
  for c in [L,U]:
   v.append(abs(s-c)-q95([max(F(0),x-c,c-y) for x,y in zip(l,u)],p))
   lo,hi=sorted(l),sorted(u);d1=lo[h]-c if n%2==0 else F(0);d2=c-hi[h-1] if n%2==0 else F(0)
   t=(c-max(F(0),d1) if d1>=d2 else c+max(F(0),d2));xx=[min(max(t,x),y) for x,y in zip(l,u)];assert med2(xx)==c and all(x<=z<=y for x,z,y in zip(l,xx,u))
   w.append(abs(s-c)-q95([abs(z-c) for z in xx],p));assert v[-1]==w[-1];constructive_checks+=1
  rec['upper'][str(p)]=str(max(v));
  if p==F(19,20): assert (max(v)<-T)==(r['state']=='CERTIFIED_NOT_ABOVE')
 bounds.append(rec)
# Verify exact baseline margins against independent stored prior J16 ledger.
prev={ck(r):F(r['exact']) for r in json.loads(z17.read('inherited/J16_BOUNDS.json'))};assert len(prev)==132
assert all(F(r['upper']['19/20'])==prev[ck(r)] for r in bounds)
summary=[]
for p in P:
 for k in K:
  cert=[r for r in bounds if F(r['upper'][str(p)])<-T]; eligible=[r for r in bounds if r['complete_controls']>=k]
  summary.append({'p':str(p),'min_complete_controls':k,'support_contexts_eligible':sum(n>=k for n in B.values()),'reporting_contexts_eligible':len(eligible),'uniform_negative_all':len(cert),'uniform_negative_with_complete_support':sum(r['complete_controls']>=k for r in cert),'uniform_negative_without_complete_support':sum(r['complete_controls']<k for r in cert),'not_certified_by_upper_bound':len(bounds)-len(cert)})
assert all(next(r for r in summary if r['p']=='19/20' and r['min_complete_controls']==30)[k]==v for k,v in {'uniform_negative_all':45,'uniform_negative_without_complete_support':45,'reporting_contexts_eligible':0}.items())
assert all(r['reporting_contexts_eligible']==3*r['support_contexts_eligible'] for r in summary)
a.output.mkdir(parents=True,exist_ok=False)
(a.output/'CONTEXT_UPPER_MARGINS.json').write_text(json.dumps(bounds,indent=2,sort_keys=True)+'\n');(a.output/'SUMMARY.json').write_text(json.dumps({'status':'PASS','contexts':132,'support_contexts':44,'quantiles':[str(p) for p in P],'gate_thresholds':K,'endpoint_attainment_checks':constructive_checks,'baseline_exact_margin_matches':132,'rows':summary,'scope':'Post-result Type-7 sensitivity on same frozen single-exposure all-control box; k changes completeness admission only; a failure of the upper test is not a certified opposing completion; no threshold selection, no external generalization.'},indent=2,sort_keys=True)+'\n')
with (a.output/'SENSITIVITY.csv').open('w',newline='') as f: wr=csv.DictWriter(f,fieldnames=list(summary[0]));wr.writeheader();wr.writerows(summary)
print(json.dumps(summary,indent=2))
