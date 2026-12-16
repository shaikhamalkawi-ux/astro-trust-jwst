"""Scope extension on the archived 144 natural GO01995 boxes; distinct from 333 J26 boxes and masked challenge."""
from pathlib import Path
import sys,json,csv,collections,time
from fractions import Fraction as F
from math import lcm
from statistics import median
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from solve_outer_regions import solve,oldmax
from verify_outer_regions import check_tree
P=Path(__file__).resolve().parent;R=P.parent/'j25/ws26';T=F(1,10**10)
def key(r):return (int(r['site']),int(r['dilation']),r['pair'])
ctx={key(r):r for r in csv.DictReader((R/'natural_results.csv').open())};c={key(r):r for r in json.loads((R/'exact_certificates.json').read_text())};w=collections.defaultdict(dict)
for r in json.loads((R/'pixel_witnesses.json').read_text()):w[key(r)][r['sign']]=r
rows=[];proofs=[];n=0; t=time.perf_counter()
for x in json.loads((R/'interval_inputs.json').read_text()):
 k=key(x);r=ctx[k];l=list(map(F,x['L']));u=list(map(F,x['U']));s=F(x['s']);assert len(l)==len(u)==int(r['controls'])>=30 and all(a<=b for a,b in zip(l,u));M,_,_,L,U=oldmax(l,u,s)
 # Bound existing class against exact scalar certificates/witnesses; stored pixel fills are not remeasured.
 if r['outcome']=='NOT_ABOVE':assert M==F(c[k]['exact_max']) and M<-T
 else:
  assert r['outcome']=='AMBIGUOUS' and M>T and set(w[k])=={'ABOVE','NOT_ABOVE'}
  for sign,z in w[k].items():
   v=list(map(F,z['control_values']));assert len(v)==len(l) and all(a<=d<=b for a,d,b in zip(l,v,u));m=median(v);d=sorted(abs(a-m) for a in v);j,q=divmod(19*(len(d)-1),20);G=abs(s-m)-(d[j]+F(q,20)*(d[min(j+1,len(d)-1)]-d[j]));assert G==F(z['margin']) and (G>T if sign=='ABOVE' else G<-T)
 D=lcm(*(a.denominator for a in l+u));a=[int(x*D) for x in l];b=[int(x*D) for x in u];p=solve(a,b);q=solve([-v for v in b],[-v for v in a]);check_tree(a,b,p);check_tree([-v for v in b],[-v for v in a],q);left=-F(q['max_num'],20*D);right=F(p['max_num'],20*D);oldleft=-F(q['root_bound_num'],20*D);oldright=F(p['root_bound_num'],20*D);assert oldleft<=left<=L<=U<=right<=oldright; assert not(s<left-T or s>right+T);width=(left-oldleft)+(oldright-right);frac=width/(oldright-oldleft+2*T)
 rows.append(dict(site=k[0],dilation=k[1],pair=k[2],controls=len(l),old_state=r['outcome'],upper=str(M),outer_left=str(left-T),outer_right=str(right+T),relaxed_left=str(oldleft-T),relaxed_right=str(oldright+T),reduction_fraction=str(frac),left_nodes=q['nodes'],right_nodes=p['nodes']));proofs.append(dict(site=k[0],dilation=k[1],pair=k[2],scale=D,right=p,negated_left=q));n+=1
with (P/'FOURTH_NATURAL.csv').open('w',newline='') as f:ww=csv.DictWriter(f,fieldnames=list(rows[0]));ww.writeheader();ww.writerows(rows)
(P/'FOURTH_NATURAL_PROOFS.json').write_text(json.dumps(proofs,separators=(',',':'))+'\n');r=[F(x['reduction_fraction']) for x in rows];summary=dict(contexts=n,controls=sum(x['controls'] for x in rows),boundaries=2*n,old_classes=dict(collections.Counter(x['old_state'] for x in rows)),nodes=sum(x['left_nodes']+x['right_nodes'] for x in rows),tighter=sum(x>0 for x in r),median_reduction_percent=100*float(median(r)),max_reduction_percent=100*float(max(r)),new_measured_uniform_above=0,runtime_seconds=round(time.perf_counter()-t,3));(P/'FOURTH_NATURAL_QA.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary)
