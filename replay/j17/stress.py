"""Exact sensitivity to bounded additive contrast errors; no physical error model."""
from fractions import Fraction as F
from collections import defaultdict, Counter
from pathlib import Path
import hashlib,io,json,zipfile,sys,statistics
P4=Path(sys.argv[1]); B=Path(sys.argv[2]); OUT=Path(sys.argv[3]); OUT.mkdir(parents=True,exist_ok=False)
assert hashlib.sha256(P4.read_bytes()).hexdigest()=='765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218'
with zipfile.ZipFile(P4) as z:p2=z.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip')
assert hashlib.sha256(p2).hexdigest()=='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
with zipfile.ZipFile(io.BytesIO(p2)) as z:
 P=json.loads(z.read('results/PACKETS.json')); R=json.loads(z.read('results/CONTEXTS.json')); W=json.loads(z.read('results/WITNESSES.json'))
T=F(1,10**10);names=['OFF','MEDIAN','AUTOPARAM'];k=lambda r:(r['candidate_index'],r['variant'],r['pair']);pp=defaultdict(list)
for p in P:pp[k(dict(p,pair=''))[:2]].append([[F(x) for x in a] for a in p['branch_aperture_intervals']])
prev={k(r):r for r in json.loads(B.read_text())};neg={k(w):w for w in W if w['label']=='NOT_ABOVE'}
assert len(prev)==len(R)==132 and len(neg)==132

def q95(d):
 x=sorted(d);j,r=divmod(19*(len(x)-1),20);return ((20-r)*x[j]+r*x[min(j+1,len(x)-1)])/20

def margin(s,x):
 m=statistics.median(x);return abs(s-m)-q95([abs(y-m) for y in x])

def upper(s,L,U,ec,es):
 # Construct both attaining vectors, rather than rely on formula alone.
 l=[a-ec for a in L];u=[b+ec for b in U];sl=sorted(l);su=sorted(u);n=len(l);h=n//2;choices=[]
 for c in [statistics.median(l),statistics.median(u)]:
  if n%2:p=c
  else:
   a=sl[h]-c;b=c-su[h-1];p=c-max(F(0),a) if a>=b else c+max(F(0),b)
  v=[max(a,min(p,b)) for a,b in zip(l,u)];assert statistics.median(v)==c
  ss=s+es if s>=c else s-es
  g=margin(ss,v);choices.append((g,ss,v))
 return max(choices,key=lambda a:a[0])

def rec(r):
 i,j=map(names.index,r['pair'].split('__TO__'));z=pp[k(r)[:2]];return F(r['source_delta']),[a[j][0]-a[i][1] for a in z],[a[j][1]-a[i][0] for a in z]

def root(s,l,u,g0,target,mode):
 # For control-only growth in [1,3]*e; combined [2,4]*e. Strict monotonicity follows from translating existing maximizer.
 a,b=(1,3) if mode=='control' else (2,4);slack=target-g0;lo=slack/b;hi=slack/a
 def ev(e):return upper(s,l,u,e,e if mode=='combined' else F(0))[0]
 gl,gh=ev(lo),ev(hi);assert gl<=target<=gh
 for it in range(25):
  if gl==target:return lo,it+2
  if gh==target:return hi,it+2
  z=lo+(hi-lo)*(target-gl)/(gh-gl)
  gz=ev(z)
  if gz==target:return z,it+3
  if gz<target:lo,gl=z,gz
  else:hi,gh=z,gz
  # guaranteed progress if interpolation lands near a kink
  z=(lo+hi)/2;gz=ev(z)
  if gz==target:return z,it+4
  if gz<target:lo,gl=z,gz
  else:hi,gh=z,gz
 raise RuntimeError('root not isolated exactly')

rows=[];base=[];count=0
for r in sorted(R,key=k):
 s,l,u=rec(r);g,_,_=upper(s,l,u,F(0),F(0));assert g==F(prev[k(r)]['exact'])
 w=neg[k(r)];v=list(map(F,w['contrasts_exact']));assert all(a<=x<=b for a,x,b in zip(l,v,u)) and margin(s,v)<-T
 base.append((r,s,l,u,g));count+=1
 if g>=-T:continue
 rr={'candidate_index':r['candidate_index'],'variant':r['variant'],'pair':r['pair'],'baseline_Gmax':str(g),'source_only_loss':str(-T-g)}
 for mode in ('control','combined'):
  for target,label in [(-T,'loss'),(T,'positive_boundary')]:
   e,n=root(s,l,u,g,target,mode);mg,ss,x=upper(s,l,u,e,e if mode=='combined' else F(0));assert mg==target
   rr[mode+'_'+label]={'radius':str(e),'G':str(mg),'source':str(ss),'controls':list(map(str,x)),'iterations_reported':n}
 rows.append(rr)
assert len(rows)==45
# Evaluate all contexts on a data-scaled common error grid (median baseline certificate slack); grid is diagnostic only.
ref=statistics.median([F(r['source_only_loss']) for r in rows]);grid=sorted(set([F(0)]+[ref*F(k,8) for k in range(1,9)]+[ref*2,ref*4]))
curve=[]
for e in grid:
 for mode in ('source','control','combined'):
  cnt=Counter()
  for r,s,l,u,g0 in base:
   ec=e if mode!='source' else F(0);es=e if mode!='control' else F(0)
   g=upper(s,l,u,ec,es)[0];assert g0+es+ec<=g<=g0+es+3*ec
   cnt['N' if g<-T else 'BOTH' if g>T else 'HOLD']+=1
  curve.append({'radius':str(e),'mode':mode,**{a:cnt[a] for a in ('N','BOTH','HOLD')}})
summary={'contexts':count,'baseline_N':len(rows),'grid_reference_median_source_slack':str(ref),'grid_points':len(grid),'grid_evaluations':len(grid)*3*len(base),'radius_equality_witnesses':len(rows)*4,'curves':curve,'radius_stats':{},'scope':'Post-result sensitivity only; bounded independent additive errors in scalar contrast units DN/s, not measured noise or recovery.'}
for mode in ('source_only','control','combined'):
 v=[F(r[mode+'_loss'] if mode=='source_only' else r[mode+'_loss']['radius']) for r in rows];summary['radius_stats'][mode]={'min':float(min(v)),'median':float(statistics.median(v)),'max':float(max(v))}
summary['combined_vs_generic_lower_bound']={'min_ratio':min(float(4*F(r['combined_loss']['radius'])/F(r['source_only_loss'])) for r in rows),'median_ratio':statistics.median(float(4*F(r['combined_loss']['radius'])/F(r['source_only_loss'])) for r in rows),'max_ratio':max(float(4*F(r['combined_loss']['radius'])/F(r['source_only_loss'])) for r in rows)}
for n,obj in [('RADII',rows),('SUMMARY',summary)]: (OUT/(n+'.json')).write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
print(json.dumps({k:v for k,v in summary.items() if k!='curves'},indent=2));print('curve',[(float(F(r['radius'])),r['mode'],r['N'],r['BOTH'],r['HOLD']) for r in curve])
