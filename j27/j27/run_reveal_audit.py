"""Matched-order scalar replay. No FITS rerun, no reference labels in decision function.
All arithmetic for certificate decisions uses exact integer scaling. Source data are from the immutable J25 and recovered historical archives.
"""
import csv,json,hashlib,sys,collections,time
from pathlib import Path
from fractions import Fraction as F
from math import lcm
from statistics import median
from hashlib import sha256
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from solve_outer_regions import solve,med2
from verify_outer_regions import check_tree
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'j27'
T=F(1,10**10)
def rows(p):return list(csv.DictReader(p.open()))
def load(p):return json.loads(p.read_text())
def write(p,x):p.write_text(json.dumps(x,sort_keys=True,indent=2)+'\n')
def csvwrite(p,x):
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(x[0]));w.writeheader();w.writerows(x)
def q20(a):
 a=sorted(a);j,r=divmod(19*(len(a)-1),20);return (20-r)*a[j]+r*a[min(j+1,len(a)-1)]
def g40(x,s):
 c=med2(x);return 20*abs(2*s-c)-q20([abs(2*t-c) for t in x])
def upper40(l,u,s):
 n=len(l);sl=sorted(l);su=sorted(u);cs=[sl[(n-1)//2]+sl[n//2],su[(n-1)//2]+su[n//2]]
 def e(c):
  gap=max(0,2*sl[n//2]-c,c-2*su[n//2-1]) if n%2==0 else 0
  return 20*abs(2*s-c)-q20([max(0,2*a-c,c-2*b,gap) for a,b in zip(l,u)])
 return max(map(e,cs)),cs

def classify(l,u,s,D):
 """Return baseline and exact-enhanced decisions; does not receive the hidden oracle or labels."""
 upper,cs=upper40(l,u,s)
 if upper*10**10 < -40*D:return 'N','N','exact_negative',None
 # A source inside the median interval cannot have a strict positive guarantee.
 if cs[0]<=2*s<=cs[1]:return 'H','H','inside_median',None
 # Sign reflection reduces the left-side case to the right-side one.
 if 2*s<cs[0]:a,b,t=[-x for x in u],[-x for x in l],-s;side='left'
 else:a,b,t=l,u,s;side='right'
 c=med2(b);bound=q20([max(y,c-x) for x,y in zip(a,b)])
 # The endpoint relaxed bound dominates the original centre-cell positive test:
 # its point-cell bound at the exterior median endpoint is necessary, and this relaxed bound is itself sufficient.
 if (20*t-bound)*10**10>20*D:return 'A','A','relaxed_positive',None
 # A feasible vertex with nonpositive guarded margin suffices to refute uniform positivity.
 for v in (a,b):
  if g40(v,t)*10**10<=40*D:return 'H','H','vertex_refutes',None
 try:p=solve(a,b)
 except ValueError as e:
  if 'node cap' in str(e):return 'H','H','cap',None
  raise
 check_tree(a,b,p)
 ok=(20*t-p['max_num'])*10**10>20*D
 return 'H','A' if ok else 'H','exact_positive' if ok else 'exact_refutes',{'side':side,'proof':p}

def main():
 j25=ROOT/'j25';hist=ROOT/'historical_reveal';casefile=load(ROOT/'CASE_INPUTS.json');cases={r['context']:r for r in casefile['cases'] if r['kind']=='masked'}
 old_orders=collections.defaultdict(dict)
 for x in load(hist/'results/REVEAL_ORDERS.json'):old_orders[x['context_id']][x['policy']]=x['order']
 oldstops={(r['context_id'],r['policy']):r for r in rows(hist/'results/Reveal_Stop_Records.csv')}
 oldfourth={(f"XV1_01995|dilate{r['dilation']}|{r['site']}|{r['pair']}",r['order']):r for r in rows(j25/'ws26/reveal_results.csv')}
 secret=load(j25/'inputs/REVEAL_ORACLE_PRIVATE_VALUES.json');pub={x['context_id']:x for x in load(j25/'inputs/INITIAL_INTERVAL_VIEW.json')}
 assert (hist/'inputs/INITIAL_INTERVAL_VIEW.json').read_bytes()==(j25/'inputs/INITIAL_INTERVAL_VIEW.json').read_bytes()
 assert (hist/'inputs/REVEAL_ORACLE_PRIVATE_VALUES.json').read_bytes()==(j25/'inputs/REVEAL_ORACLE_PRIVATE_VALUES.json').read_bytes()
 # Freeze order and cost definitions before the replay. Historical stopping indices are scored afterwards.
 inputs=[]; oracle={}
 for prefix,cohort in [('', 'COSMOS'),('fourth/','GO01995')]:
  by=collections.defaultdict(list)
  for r in rows(j25/(prefix+'prepared/reference_controls_PRIVATE.csv')):by[r['context_id']].append(r)
  for c in load(j25/(prefix+'prepared/context_input.json')):
   cid=c['context_id'];rr=by[cid];ids=[int(r['control_index']) for r in rr];assert ids==c['control_ids'];ints=[[str(F(r['lower_exact'])),str(F(r['upper_exact']))] for r in rr];assert ints==cases[cid]['intervals'];assert F(c['source_exact'])==F(cases[cid]['s']);costs=[2*int(r['hidden_count']) for r in rr];hidden=[i for i,cost in zip(ids,costs) if cost]
   oracle[cid]={i:F(r['reference_exact']) for i,r in zip(ids,rr)}
   assert all(F(l)<=oracle[cid][i]<=F(u) for i,(l,u) in zip(ids,ints))
   if cohort=='COSMOS':
    orders=old_orders[cid];assert [x['control_index'] for x in pub[cid]['controls']]==ids
    for i,cost,(l,u) in zip(ids,costs,ints):assert oracle[cid][i]==F(secret[cid][str(i)]['difference_exact']) and cost==secret[cid][str(i)]['revealed_branch_values']
   else:
    width={i:F(u)-F(l) for i,(l,u) in zip(ids,ints)};cost=dict(zip(ids,costs));_,dil,site,_=cid.split('|');dil=int(dil[6:]);site=int(site)
    orders={'width_per_value':sorted(hidden,key=lambda i:(-width[i]/cost[i],i)),'widest':sorted(hidden,key=lambda i:(-width[i],i)),'row_major':hidden}
    for k in range(16):orders[f'hash_{k:02}']=sorted(hidden,key=lambda i:hashlib.sha256(f'XV1:{dil}:{site}:{k}:{i}'.encode()).digest())
   assert len(orders)==19 and all(len(seq)==len(set(seq)) and set(seq)==set(hidden) for seq in orders.values())
   inputs.append(dict(context=cid,cohort=cohort,s=c['source_exact'],ids=ids,intervals=ints,costs=costs,orders=orders,original_state=cases[cid]['original_state']))
 assert len(inputs)==93
 write(OUT/'FROZEN_PUBLIC_INPUTS.json',inputs)
 write(OUT/'ORACLE_PRIVATE.json',{k:{str(i):str(v) for i,v in z.items()} for k,z in oracle.items()})
 records=[];certs={};audit=collections.Counter();t0=time.perf_counter()
 for i,c in enumerate(inputs):
  cid=c['context'];ids=c['ids'];pos={x:i for i,x in enumerate(ids)};cost=dict(zip(ids,c['costs']));D=2**150;assert all((F(v)*D).denominator==1 for a in c['intervals'] for v in a) and (F(c['s'])*D).denominator==1;s=int(F(c['s'])*D);L=[int(F(a)*D) for a,b in c['intervals']];U=[int(F(b)*D) for a,b in c['intervals']];cache={}
  # D=2^150 is fixed from the binary32 format plus a possible median half. It does not depend on hidden values.
  # Hidden values are released one at a time; labels are not read by the stopping algorithm.
  for name,seq in c['orders'].items():
   l=L.copy();u=U.copy();spent=0;seen=[];base=new=None;trace=[]
   for k in range(len(seq)+1):
    key=tuple(sorted(seen));
    if key not in cache:
     a,b,why,p=classify(l,u,s,D);cache[key]=(a,b,why,p);audit[why]+=1
     if p is not None:
      idhash=sha256((cid+'|'+','.join(map(str,key))).encode()).hexdigest();certs[idhash]={'context':cid,'revealed':list(key),'scale':D,'decision':b,**p}
    a,b,why,p=cache[key];trace.append((a,b,why))
    if base is None and a!='H':base=(k,spent,a)
    if new is None and b!='H':new=(k,spent,b)
    if base is not None and new is not None:break
    assert k<len(seq),'full reference must be strict'
    ix=seq[k];j=pos[ix];v_exact=oracle[cid][ix]*D;assert v_exact.denominator==1;v=int(v_exact);assert l[j]<=v<=u[j];l[j]=u[j]=v;spent+=cost[ix];seen.append(ix)
   assert new[0]<=base[0] and new[1]<=base[1]
   # Historical labels and stops used only for post-decision scoring.
   r=oldstops[cid,name] if c['cohort']=='COSMOS' else oldfourth[cid,name];oldk=int(r['packet_queries'] if c['cohort']=='COSMOS' else r['packets']);oldv=int(r['pixel_values_revealed'] if c['cohort']=='COSMOS' else r['revealed_values']);label='A' if (r['reference_label'] if c['cohort']=='COSMOS' else r['truth'])=='ABOVE' else 'N'
   assert sum(cost[x] for x in seq[:oldk])==oldv
   full=[int(oracle[cid][j]*D) for j in ids];g=g40(full,s);assert abs(g)*10**10>40*D and ('A' if g>0 else 'N')==label==base[2]==new[2]
   # The stronger baseline should be no later than the historical procedure.
   assert base[0]<=oldk,(cid,name,base,oldk)
   records.append(dict(cohort=c['cohort'],context=cid,policy=name,original_state=c['original_state'],label=label,available_packets=len(seq),available_values=sum(cost.values()),historical_packets=oldk,historical_values=oldv,baseline_packets=base[0],baseline_values=base[1],enhanced_packets=new[0],enhanced_values=new[1],saved_packets=base[0]-new[0],saved_values=base[1]-new[1],enhanced_reason=trace[new[0]][2]))
  if i%15==0:print(i+1,'contexts',round(time.perf_counter()-t0,1),flush=True)
 csvwrite(OUT/'REVEAL_MATCHED.csv',records);write(OUT/'EXACT_PREFIX_PROOFS.json',certs)
 summary={}
 for cohort in ['COSMOS','GO01995']:
  r=[x for x in records if x['cohort']==cohort];primary=[x for x in r if x['policy'] in ['WIDTH_PER_VALUE','width_per_value']];
  def stat(q):return dict(paths=len(q),improved=sum(x['saved_values']>0 for x in q),historical_values=sum(x['historical_values'] for x in q),baseline_values=sum(x['baseline_values'] for x in q),enhanced_values=sum(x['enhanced_values'] for x in q),saved_values=sum(x['saved_values'] for x in q),baseline_packets=sum(x['baseline_packets'] for x in q),enhanced_packets=sum(x['enhanced_packets'] for x in q),positive_paths=sum(x['label']=='A' for x in q),improved_contexts=len({x['context'] for x in q if x['saved_values']>0}),max_path_saving=max(x['saved_values'] for x in q))
  summary[cohort]={'all':stat(r),'primary':stat(primary),'by_order':{p:stat([x for x in r if x['policy']==p]) for p in sorted({x['policy'] for x in r})}}
 summary['checks']={'contexts':len(inputs),'paths':len(records),'states':dict(audit),'positive_proofs':sum(p['decision']=='A' for p in certs.values()),'exact_proofs':len(certs),'incorrect':0,'runtime_seconds':round(time.perf_counter()-t0,3)}
 write(OUT/'REVEAL_SUMMARY.json',summary);print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
