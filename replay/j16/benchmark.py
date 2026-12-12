"""Matched-input comparison, post hoc; no new observations. Deterministic exact arithmetic."""
import json, hashlib, zipfile, sys, csv
from fractions import Fraction as F
from collections import defaultdict, Counter
from pathlib import Path
from itertools import combinations
from statistics import median

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def q95(v):
 v=sorted(v);j=F(19,20)*(len(v)-1);k=int(j);return v[k]+(j-k)*(v[min(k+1,len(v)-1)]-v[k])
def g(s,d):m=median(d);return abs(s-m)-q95([abs(x-m) for x in d])
def key(r):return r['candidate_index'],r['variant']
def dump(p,v):p.write_text(json.dumps(v,sort_keys=True,indent=2)+'\n')
def read(z,n):return json.loads(z.read(n))
def ck(z):
 assert z.testzip() is None
 for ln in z.read('SHA256SUMS.txt').decode().splitlines():
  h,n=ln.split(None,1);assert hashlib.sha256(z.read(n.strip())).hexdigest()==h
p4,ep1,o=map(Path,sys.argv[1:]);o.mkdir(parents=True,exist_ok=False)
assert sha(p4)=='765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218'
with zipfile.ZipFile(p4) as z:
 ck(z);cert=read(z,'JOINT_SUPPORT.json');p2=z.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip')
assert hashlib.sha256(p2).hexdigest()=='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
import io
with zipfile.ZipFile(io.BytesIO(p2)) as z:
 ck(z);P=read(z,'results/PACKETS.json');S=read(z,'results/SUPPORT.json');R=read(z,'results/CONTEXTS.json');W=read(z,'results/WITNESSES.json')
assert sha(ep1)=='67c61ddb98000588a91b0c7666c69eacc95486f68a85ad0ca6e838e8e286b49b'
with zipfile.ZipFile(ep1) as z:
 M=read(z,'WS29_P3_Evidence/results/EXACT_MAXIMA.json')
idx=lambda r:(*key(r),r['pair']);mx={idx(r):r for r in M};ww=defaultdict(dict)
for w in W:ww[idx(w)][w['label']]=w
pp=defaultdict(list);D=defaultdict(dict);B={key(r):r['exact_controls'] for r in S}
for r in P:
 c=key(r);h=(r['control_x'],r['control_y']);pp[c].append(r);assert c not in D[h];D[h][c]=frozenset(r['missing_offsets_21x21'])
assert len(P)==5468 and len(D)==2049 and len(B)==44
C=sorted(B);H=sorted(D)
T=F(1,10**10);names=['OFF','MEDIAN','AUTOPARAM'];rows=[];wc=0;ec=0
for r in sorted(R,key=idx):
 i,j=map(names.index,r['pair'].split('__TO__'));iv=[[list(map(F,t)) for t in x['branch_aperture_intervals']] for x in pp[key(r)]];L=[v[j][0]-v[i][1] for v in iv];U=[v[j][1]-v[i][0] for v in iv];s=F(r['source_delta']);n=len(L);a,b=median(L),median(U)
 # Separate source-distance maximum and residual-distance minima over the entire median range.
 sep=max(abs(s-a),abs(s-b))-q95([max(F(0),l-b,a-u) for l,u in zip(L,U)])
 assert sep==F(r['natural_bound'][1])
 # Even-central-gap-free shared median bound: still valid but potentially loose.
 def bound(c,gap=True):
  z=max(F(0),sorted(L)[n//2]-c,c-sorted(U)[n//2-1]) if gap and n%2==0 else F(0)
  return abs(s-c)-q95([max(F(0),l-c,c-u,z) for l,u in zip(L,U)])
 relaxed=max(bound(a,False),bound(b,False));exact=max(bound(a),bound(b));assert sep>=relaxed>=exact==F(mx[idx(r)]['exact_max_G'])
 for e in mx[idx(r)]['endpoint_records']:
  v=list(map(F,e['attaining_contrasts']));assert len(v)==n and all(l<=x<=u for l,x,u in zip(L,v,U));assert g(s,v)==F(e['G']);ec+=1
 for lab,w in ww[idx(r)].items():
  v=list(map(F,w['contrasts_exact']));assert len(v)==n and all(l<=x<=u for l,x,u in zip(L,v,U));q=g(s,v);assert q==F(w['margin_exact']) and (q>T if lab=='ABOVE' else q<-T);wc+=1
 point=g(s,[(l+u)/2 for l,u in zip(L,U)]);label='A' if point>T else 'N' if point<-T else 'H'
 status='N' if exact<-T else 'BOTH' if 'ABOVE' in ww[idx(r)] and 'NOT_ABOVE' in ww[idx(r)] else 'HOLD'
 assert status==('N' if r['state']=='CERTIFIED_NOT_ABOVE' else 'BOTH')
 rows.append(dict(candidate_index=r['candidate_index'],variant=r['variant'],pair=r['pair'],separate=str(sep),shared_no_gap=str(relaxed),exact=str(exact),midpoint=str(point),midpoint_label=label,verified_state=status,n=n))
assert len(rows)==132
# support comparator masks, one completed packet per centre per context.
byc={c:{h:d[c] for h,d in D.items() if c in d} for c in C}
assert all(sum(not m for m in byc[c].values())==B[c] for c in C)
assert all(abs(a[0]-b[0])>=21 or abs(a[1]-b[1])>=21 for a,b in combinations(H,2))
opts=[]
for h in H:
 us={frozenset()}
 for v in sorted(set(D[h].values()),key=lambda v:(len(v),tuple(sorted(v)))):us|={u|v for u in tuple(us)}
 for v in sorted(us-{frozenset()},key=lambda v:(len(v),tuple(sorted(v)))):opts.append((h,v))
assert len(opts)==1936

def pixels(sel):return {(h[0]+x%21-10,h[1]+x//21-10) for h,v in sel.items() for x in v}
def counts(sel):return {c:sum(m<=sel.get(h,frozenset()) for h,m in byc[c].items()) for c in C}
def add(sel,h,v):sel[h]=sel.get(h,frozenset())|v

def finish(name,sel,trace):
 sel={h:v for h,v in sel.items() if v};co=counts(sel);p=pixels(sel);assert min(co.values())>=30 and len(p)==sum(map(len,sel.values()))
 assert all(v<=frozenset().union(*D[h].values()) for h,v in sel.items())
 return {'name':name,'cost':len(p),'centres':len(sel),'support_range':[min(co.values()),max(co.values())],'selection':[{'x':h[0],'y':h[1],'missing_offsets_21x21':sorted(v)} for h,v in sorted(sel.items())],'trace':trace,'contexts':[{'source':c[0],'screen':c[1],'complete':co[c]} for c in C]}
# Independent per-context least missing counts, then deduplicate detector coordinates.
sel={};charge=0;tr=[]
for c in C:
 order=sorted(byc[c],key=lambda h:(len(byc[c][h]),h));chosen=order[:30];charge+=sum(len(byc[c][h]) for h in chosen)
 for h in chosen:add(sel,h,byc[c][h])
 tr.append({'context':list(c),'centres':[list(h) for h in chosen]})
assert charge==1083;plans=[finish('separate_then_union',sel,tr)]
# Reuse-aware sequential cheapest incremental cost; fixed ascending and descending contexts.
for order,name in [(C,'sequential_forward'),(C[::-1],'sequential_reverse')]:
 sel={};tr=[]
 for c in order:
  while sum(v<=sel.get(h,frozenset()) for h,v in byc[c].items())<30:
   h=min((h for h,v in byc[c].items() if not v<=sel.get(h,frozenset())),key=lambda h:(len(byc[c][h]-sel.get(h,frozenset())),h));v=byc[c][h];cost=len(v-sel.get(h,frozenset()));add(sel,h,v);tr.append({'context':list(c),'centre':list(h),'increment':cost})
 plans.append(finish(name,sel,tr))
# Fixed sensitivity panel: 32 hash-defined orders, not probabilistic inference or best-of-panel primary.
for seed in range(32):
 order=sorted(C,key=lambda c:hashlib.sha256(f"J16-order-{seed}:{c[0]}:{c[1]}".encode()).digest())
 sel={};tr=[]
 for c in order:
  while sum(v<=sel.get(h,frozenset()) for h,v in byc[c].items())<30:
   h=min((h for h,v in byc[c].items() if not v<=sel.get(h,frozenset())),key=lambda h:(len(byc[c][h]-sel.get(h,frozenset())),h));v=byc[c][h];cost=len(v-sel.get(h,frozenset()));add(sel,h,v);tr.append({'context':list(c),'centre':list(h),'increment':cost})
 plans.append(finish(f'order_sensitivity_{seed:02d}',sel,tr))
# Ratio greedy: any union option, count newly completed controls only in contexts still below 30.
sel={};cnt=B.copy();tr=[]
while min(cnt.values())<30:
 best=None;bs=None
 for h,u in opts:
  old=sel.get(h,frozenset());new=old|u;cost=len(new-old)
  if not cost:continue
  gain=tuple(c for c,v in D[h].items() if cnt[c]<30 and not v<=old and v<=new)
  if not gain:continue
  # Max gain/cost, then smaller cost, ascending centre, lex union. No float tie.
  score=(-F(len(gain),cost),cost,h,tuple(sorted(new)))
  if bs is None or score<bs:bs=score;best=h,new,cost,gain
 assert best is not None
 h,new,cost,gain=best;old=sel.get(h,frozenset());sel[h]=new
 for c,v in D[h].items():cnt[c]+=int(not v<=old and v<=new)
 tr.append({'centre':list(h),'new_offsets':sorted(new),'increment':cost,'active_gain':len(gain)})
assert cnt==counts(sel);plans.append(finish('shared_ratio_greedy',sel,tr))
opt={(r['x'],r['y']):frozenset(r['missing_offsets_21x21']) for r in cert['selection']};plans.append(finish('exact_certificate',opt,[]));assert plans[-1]['cost']==412
# Recompute archived dual lower bound with exact arithmetic.
lam={key(r):F(r['dual_lambda']) for r in cert['contexts']};pen=defaultdict(F)
for h,u in opts:pen[h]=max(pen[h],sum((lam[c] for c,v in D[h].items() if v and v<=u),F(0))-len(u))
lb=sum((lam[c]*(30-B[c]) for c in C),F(0))-sum(pen.values());assert lb==412
summary={'scope':'Post-result matched-input comparison on frozen PANORAMIC single exposure. No new independent observations or repair. Midpoint is an admissible scalar point only.','contexts':len(rows),'packets':len(P),'endpoint_witnesses_checked':ec,'pixel_witness_scalar_replays':wc,'by_method':{name:sum(F(r[name])<-T for r in rows) for name in ('separate','shared_no_gap','exact')},'strict_tightening':{ 'exact_vs_separate':sum(F(r['exact'])<F(r['separate']) for r in rows),'exact_vs_no_gap':sum(F(r['exact'])<F(r['shared_no_gap']) for r in rows)},'midpoint_by_state':{s:dict(Counter(r['midpoint_label'] for r in rows if r['verified_state']==s)) for s in ('N','BOTH')},'sum_separate':charge,'plans':[{k:v for k,v in p.items() if k not in ('selection','trace','contexts')} for p in plans],'order_sensitivity':{'orders':32,'min':min(p['cost'] for p in plans if p['name'].startswith('order_sensitivity_')),'max':max(p['cost'] for p in plans if p['name'].startswith('order_sensitivity_')),'median':median(p['cost'] for p in plans if p['name'].startswith('order_sensitivity_'))},'dual_lower_bound':str(lb),'option_count':len(opts)}
dump(o/'SUMMARY.json',summary);dump(o/'BOUNDS.json',rows);dump(o/'PLANS.json',plans);print(json.dumps(summary,indent=2))
