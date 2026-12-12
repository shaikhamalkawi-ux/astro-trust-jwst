"""Independent replay of interval records and absolute-detector-coordinate plans.
No optimization or FITS remeasurement; inherits source admission and geometry.
"""
import sys, json, hashlib, zipfile, io, itertools, collections, copy
from pathlib import Path
from fractions import Fraction as Q
P4,EP1,R,O=map(Path,sys.argv[1:]);O.mkdir(parents=True,exist_ok=False)
load=lambda n:json.loads((R/n).read_text())
assert hashlib.sha256(P4.read_bytes()).hexdigest()=='765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218'
assert hashlib.sha256(EP1.read_bytes()).hexdigest()=='67c61ddb98000588a91b0c7666c69eacc95486f68a85ad0ca6e838e8e286b49b'
with zipfile.ZipFile(P4) as z: p2=z.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip');cert=json.loads(z.read('JOINT_SUPPORT.json'))
assert hashlib.sha256(p2).hexdigest()=='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
with zipfile.ZipFile(io.BytesIO(p2)) as z:
 P=json.loads(z.read('results/PACKETS.json'));C=json.loads(z.read('results/CONTEXTS.json'));W=json.loads(z.read('results/WITNESSES.json'))
with zipfile.ZipFile(EP1) as z: M=json.loads(z.read('WS29_P3_Evidence/results/EXACT_MAXIMA.json'))
def req(b):
 if not b:raise ValueError('verification failed')
def ckey(r):return r['candidate_index'],r['variant']
def key(r):return (*ckey(r),r['pair'])
def med(v):x=sorted(v);n=len(x);return (x[n//2]+x[(n-1)//2])/2
def p95(v):x=sorted(v);k,r=divmod(95*(len(x)-1),100);return ((100-r)*x[k]+r*x[min(k+1,len(x)-1)])/100
def G(s,v):c=med(v);return abs(s-c)-p95([abs(x-c) for x in v])
A=collections.defaultdict(list);pack=collections.defaultdict(dict);centres=collections.defaultdict(dict)
for p in P:
 h=(p['control_x'],p['control_y']);c=ckey(p);v=frozenset((h[0]+u%21-10,h[1]+u//21-10) for u in p['missing_offsets_21x21']);req(len(v)==len(p['missing_offsets_21x21']) and h not in pack[c]);pack[c][h]=v;centres[h][c]=v;A[c].append(p['branch_aperture_intervals'])
cs=sorted(pack);hs=sorted(centres);req(len(cs)==44 and len(hs)==2049)
# Independent absolute coordinate ownership ensures disjoint requested positions.
owner={}
for h in hs:
 for u in set().union(*centres[h].values()):req(u not in owner or owner[u]==h);owner[u]=h
bounds=load('BOUNDS.json');rec={key(r):r for r in bounds};req(len(rec)==len(bounds)==132);mm={key(r):r for r in M};ww=collections.defaultdict(list)
for w in W:ww[key(w)].append(w)
T=Q(1,10**10);counts=collections.Counter();nmargin=0
for r in C:
 k=key(r);q=rec[k];i,j={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)}[r['pair']];d=[(Q(a[j][0])-Q(a[i][1]),Q(a[j][1])-Q(a[i][0])) for a in A[ckey(r)]];s=Q(r['source_delta']);a,b=med([x for x,y in d]),med([y for x,y in d]);n=len(d)
 sep=max(abs(s-a),abs(s-b))-p95([max(0,x-b,a-y) for x,y in d]);req(sep==Q(q['separate']))
 def upper(t,with_gap):
  gamma=max(0,sorted(x for x,y in d)[n//2]-t,t-sorted(y for x,y in d)[(n-1)//2]) if n%2==0 and with_gap else 0
  return abs(s-t)-p95([max(0,x-t,t-y,gamma) for x,y in d])
 ex=max(upper(a,True),upper(b,True));rel=max(upper(a,False),upper(b,False));req(ex==Q(q['exact']) and rel==Q(q['shared_no_gap']) and ex<=rel<=sep)
 mid=G(s,[(x+y)/2 for x,y in d]);req(mid==Q(q['midpoint']));lab='A' if mid>T else 'N' if mid<-T else 'H';req(lab==q['midpoint_label'])
 for w in ww[k]:
  v=list(map(Q,w['contrasts_exact']));req(len(v)==len(d) and all(x<=z<=y for z,(x,y) in zip(v,d)) and G(s,v)==Q(w['margin_exact']));nmargin+=1
 for e in mm[k]['endpoint_records']:
  v=list(map(Q,e['attaining_contrasts']));req(len(v)==len(d) and all(x<=z<=y for z,(x,y) in zip(v,d)) and G(s,v)==Q(e['G']));nmargin+=1
 state='N' if ex<-T else 'BOTH' if {w['label'] for w in ww[k]}=={'ABOVE','NOT_ABOVE'} else 'HOLD';req(state==q['verified_state']);counts['state_'+state]+=1;counts['mid_'+state+'_'+lab]+=1
 for field,v in [('separate',sep),('no_gap',rel),('exact',ex)]:counts['cert_'+field]+=int(v<-T)
plans=load('PLANS.json');req(len(plans)==37 and len({p['name'] for p in plans})==37)
def absolute_plan(plan):
 seen=set();sel=set()
 for r in plan['selection']:
  h=(r['x'],r['y']);req(h not in seen and h in centres);seen.add(h);u=r['missing_offsets_21x21'];v={(h[0]+i%21-10,h[1]+i//21-10) for i in u};req(v and len(v)==len(u) and v<=set().union(*centres[h].values()) and not sel&v);sel|=v
 cc={c:sum(v<=sel for v in pack[c].values()) for c in cs};req(len(sel)==plan['cost'] and len(seen)==plan['centres'] and min(cc.values())>=30 and [min(cc.values()),max(cc.values())]==plan['support_range']);req(cc=={(r['source'],r['screen']):r['complete'] for r in plan['contexts']});return sel
# Reconstruct all deterministic separate/sequential policies using absolute sets and independent state.
for p in plans:
 final=absolute_plan(p);name=p['name'];x=set();tr=[]
 if name=='exact_certificate':
  req(final=={(r['x']+i%21-10,r['y']+i//21-10) for r in cert['selection'] for i in r['missing_offsets_21x21']} and len(final)==412);continue
 if name=='separate_then_union':
  for c in cs:
   hlist=sorted(pack[c],key=lambda h:(len(pack[c][h]),h))[:30];x.update(*[pack[c][h] for h in hlist]);tr.append({'context':list(c),'centres':[list(h) for h in hlist]})
 elif name=='shared_ratio_greedy':
  # Independent enumeration of all nonempty combinations of distinct masks at a centre.
  opt=[]
  for h in hs:
   v=sorted(set(centres[h].values())-{frozenset()},key=lambda u:sorted(u));unions={frozenset().union(*t) for k in range(1,len(v)+1) for t in itertools.combinations(v,k)};opt.extend((h,u) for u in unions)
  req(len(opt)==1936)
  cc={c:sum(not v for v in pack[c].values()) for c in cs}
  for step in p['trace']:
   h=tuple(step['centre']);new={(h[0]+i%21-10,h[1]+i//21-10) for i in step['new_offsets']};old={u for u in x if owner.get(u)==h};req(old<=new);cst=len(new-x);gain=sum(cc[c]<30 and not v<=x and v<=x|new for c,v in centres[h].items());req(cst==step['increment'] and gain==step['active_gain'] and cst>0 and gain>0)
   # Verify no option has a better score, using integer cross-products and exact tie key.
   scorekey=(cst,h,tuple(step['new_offsets']))
   for hh,u in opt:
    d=len(u-x)
    if not d:continue
    z=x|u;gg=sum(cc[c]<30 and not v<=x and v<=z for c,v in centres[hh].items())
    if gg:
     kk=(d,hh,tuple(sorted((v[1]-hh[1]+10)*21+v[0]-hh[0]+10 for v in z if owner.get(v)==hh)));req(gg*cst<=gain*d and (gg*cst<gain*d or scorekey<=kk))
   z=x|new
   for c,v in centres[h].items():cc[c]+=int(v<=z and not v<=x)
   x=z
  req(min(cc.values())>=30);req(x==final);continue
 else:
  if name=='sequential_forward':order=cs
  elif name=='sequential_reverse':order=cs[::-1]
  else:
   seed=int(name.rsplit('_',1)[-1]);req(0<=seed<32);order=sorted(cs,key=lambda c:hashlib.sha256(f'J16-order-{seed}:{c[0]}:{c[1]}'.encode()).digest())
  for c in order:
   while sum(v<=x for v in pack[c].values())<30:
    n,h=min((len(v-x),h) for h,v in pack[c].items() if v-x);x.update(pack[c][h]);tr.append({'context':list(c),'centre':list(h),'increment':n})
 req(x==final and tr==p['trace'])
# Mutations of delivered plan must fail the verifier.
mut=[]
for mode in ('cost','count','duplicate','outside'):
 p=copy.deepcopy(plans[-1]);
 if mode=='cost':p['cost']-=1
 if mode=='count':p['contexts'][0]['complete']+=1
 if mode=='duplicate':p['selection'].append(p['selection'][0])
 if mode=='outside':p['selection'][0]['missing_offsets_21x21'].append(9999)
 try:absolute_plan(p)
 except ValueError:mut.append(mode)
req(len(mut)==4)
report={'status':'PASS','contexts':len(C),'exact_margin_replays':nmargin,'absolute_coordinate_plans':len(plans),'all_plan_policies_replayed':36,'exact_plan_identity':1,'tamper_rejected':mut,'counts':dict(counts),'scope':'Independent arithmetic and absolute-coordinate algorithm replay on archived ledgers. Not new FITS extraction or independent human review.'}
(O/'VERIFY.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(report)
