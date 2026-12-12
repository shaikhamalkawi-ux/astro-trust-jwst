"""Independent exact replay: residual formula, explicit stored points, strict guard and grid.
The independent endpoint theorem is inherited, not a new proof of physical accuracy.
"""
import hashlib,io,json,sys,zipfile,copy
from fractions import Fraction as Q
from collections import defaultdict,Counter
from pathlib import Path
P4,B,R,O=map(Path,sys.argv[1:]); O.mkdir(parents=True,exist_ok=False)
assert hashlib.sha256(P4.read_bytes()).hexdigest()=='765bfd440168baa019f8a4d6756df4dfac81f9ff2fc2fc87e398d16f9617e218'
with zipfile.ZipFile(P4) as z: p2=z.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip')
assert hashlib.sha256(p2).hexdigest()=='aa0def618391183017daebda31ee435ce93b0bfeac757254e211d2495911851b'
with zipfile.ZipFile(io.BytesIO(p2)) as z:
 P=json.loads(z.read('results/PACKETS.json'));C=json.loads(z.read('results/CONTEXTS.json'));W=json.loads(z.read('results/WITNESSES.json'))
key=lambda r:(r['candidate_index'],r['variant'],r['pair']);A=defaultdict(list);ww=defaultdict(list)
for p in P:A[(p['candidate_index'],p['variant'])].append(p['branch_aperture_intervals'])
for w in W:ww[key(w)].append(w)
T=Q(1,10**10);idx={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)}
def req(x):
 if not x:raise ValueError('certificate rejected')
def med(v):
 v=sorted(v);return (v[(len(v)-1)//2]+v[len(v)//2])/2
def q95(v):
 v=sorted(v);i,b=divmod(95*(len(v)-1),100);return ((100-b)*v[i]+b*v[min(i+1,len(v)-1)])/100
def g(s,v):m=med(v);return abs(s-m)-q95([abs(x-m) for x in v])
def maxG(s,d,es,ec):
 l=sorted(a-ec for a,b in d);u=sorted(b+ec for a,b in d);n=len(d);return max(abs(s-c)+es-q95([max(0,a-ec-c,c-b-ec, (max(0,l[n//2]-c,c-u[n//2-1]) if not n%2 else 0)) for a,b in d]) for c in [med(l),med(u)])
D={};Wn=0;Wa=0
for r in C:
 i,j=idx[r['pair']];s=Q(r['source_delta']);d=[(Q(a[j][0])-Q(a[i][1]),Q(a[j][1])-Q(a[i][0])) for a in A[key(r)[:2]]];v=maxG(s,d,Q(0),Q(0));D[key(r)]=(s,d,v)
 for w in ww[key(r)]:
  x=list(map(Q,w['contrasts_exact']));req(len(x)==len(d) and all(a<=q<=b for (a,b),q in zip(d,x)));m=g(s,x);req(m==Q(w['margin_exact']));req(m<-T if w['label']=='NOT_ABOVE' else m>T)
  Wn+=int(w['label']=='NOT_ABOVE');Wa+=int(w['label']=='ABOVE')
 req(any(w['label']=='NOT_ABOVE' for w in ww[key(r)]));req((v<-T) or any(w['label']=='ABOVE' for w in ww[key(r)]))
req(Wn==132 and Wa==87)
for r in json.loads(B.read_text()):req(Q(r['exact'])==D[key(r)][2])
rows=json.loads((R/'RADII.json').read_text());summary=json.loads((R/'SUMMARY.json').read_text());req(len(rows)==45 and len({key(r) for r in rows})==45 and {key(r) for r in rows}=={k for k,(s,d,v) in D.items() if v<-T})

def verify_row(r):
 s,d,v=D[key(r)];slack=-T-v;req(Q(r['baseline_Gmax'])==v and Q(r['source_only_loss'])==slack and slack>0);total=0
 for mode,a,b in [('control',1,3),('combined',2,4)]:
  for label,target in [('loss',-T),('positive_boundary',T)]:
   w=r[mode+'_'+label];e=Q(w['radius']);es=e if mode=='combined' else Q(0);v2=Q(w['source']);x=list(map(Q,w['controls']));req(e>=0 and (target-v)/b<=e<=(target-v)/a);req(len(x)==len(d) and abs(v2-s)<=es and all(l-e<=p<=u+e for (l,u),p in zip(d,x)));req(g(v2,x)==Q(w['G'])==target==maxG(s,d,es,e));total+=len(x)
  req(Q(r[mode+'_loss']['radius'])<Q(r[mode+'_positive_boundary']['radius']))
 return total
nval=sum(map(verify_row,rows));req(all(Q(r['control_loss']['radius'])==Q(r['source_only_loss'])==2*Q(r['combined_loss']['radius']) for r in rows))
# all 132 grid values independently recomputed; verify generic bounds and exact classification.
grid=summary['curves'];evals=0;uniform_gain_equal=0
for r in grid:
 e=Q(r['radius']);ec=e if r['mode']!='source' else Q(0);es=e if r['mode']!='control' else Q(0);co=Counter()
 for s,d,v in D.values():
  q=maxG(s,d,es,ec);req(v+es+ec<=q<=v+es+3*ec);uniform_gain_equal+=int(q==v+es+ec);co['N' if q<-T else 'BOTH' if q>T else 'HOLD']+=1;evals+=1
 req(all(co[a]==r[a] for a in ('N','BOTH','HOLD')))
# Counterexample to universal equality of the observed minimum growth (control-only).
d=[(Q(i),Q(i)) for i in [-1,0,1]];v=maxG(Q(0),d,Q(0),Q(0));v2=maxG(Q(0),d,Q(0),Q(1,10));req(v2>v+Q(1,10))
mut=[]
for mode in ('radius','source','control','margin'):
 r=copy.deepcopy(rows[0]);w=r['combined_loss']
 if mode=='radius':w['radius']='0'
 elif mode=='source':w['source']=str(Q(w['source'])+100)
 elif mode=='control':w['controls'][0]=str(Q(w['controls'][0])+100)
 else:w['G']='0'
 try:verify_row(r)
 except ValueError:mut.append(mode)
req(len(mut)==4)
qa={'status':'PASS','original_negative_witnesses':Wn,'original_positive_witnesses':Wa,'radius_equality_witnesses':4*len(rows),'verified_control_coordinates':nval,'grid_evaluations':evals,'minimum_growth_equal_grid_evaluations':uniform_gain_equal,'all_45_radius_equalities':True,'counterexample':{'G0':str(v),'G_at_control_radius_0.1':str(v2)},'tamper_rejected':mut}
(O/'VERIFY.json').write_text(json.dumps(qa,sort_keys=True,indent=2)+'\n');print(qa)
