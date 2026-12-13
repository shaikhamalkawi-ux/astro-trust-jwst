"""Independent exact verifier from actual RATE arrays, stored selection and grid, and packet records.
Does not import the producer, endpoint constructor, search code or interval construction code.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import json,sys,math,itertools
import numpy as np
R=Path(__file__).resolve().parent;sys.path.insert(0,str(R/'locked_source/kit/code'))
from fits_reader import read_hdus
C=[(i,j) for i in range(-10,11) for j in range(-10,11) if i*i+j*j<=9]
S=[(i,j) for i in range(-10,11) for j in range(-10,11) if 49<=i*i+j*j<=100]
T=F(1,10**10);PAIRS={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)}
def require(x,m):
 if not x:raise ValueError(m)
def frac(x):return F(*float(x).as_integer_ratio())
def median(v):
 z=sorted(v);return (z[(len(z)-1)//2]+z[len(z)//2])/2
def quantile(v):
 z=sorted(v);h=F(19,20)*(len(z)-1);k=int(h);return z[k]*(1-h+k)+z[min(k+1,len(z)-1)]*(h-k)
def metric(s,v):
 m=median(v);return abs(s-m)-quantile([abs(x-m) for x in v])
def verify_arrays(A,Q,folder):
 root=Path(folder);read=lambda n:json.loads((root/'exact'/(n+'.json')).read_text());old=lambda n:json.loads((root/'original_measurement'/(n+'.json')).read_text());require(len(A)==3 and len(Q)==3 and len(C)==29 and len(S)==172 and all(v.shape==(2048,2048) for v in [*A,*Q]),'geometry');require(all(np.array_equal(Q[0],q) for q in Q[1:]),'DQ equality');valid=np.logical_and.reduce([(q==0)&np.isfinite(v) for v,q in zip(A,Q)]);src=old('SOURCE_ADMISSION');grid=old('BACKGROUND_GRID');original=old('CONTEXTS');supp=read('SUPPORT');pack=read('PACKETS');ctx=read('CONTEXTS');wit=read('WITNESSES');key=lambda r:(r['candidate_index'],r['variant']);ck=lambda r:(*key(r),r['pair']);
 require(len({ck(r) for r in ctx})==len(ctx)==len(original) and set(map(ck,ctx))==set(map(ck,original)),'context denominator');SMap={key(r):r for r in supp};require(len(SMap)==len(supp),'support uniqueness');P=defaultdict(list);W=defaultdict(list)
 for p in pack:P[key(p)].append(p)
 for w in wit:W[ck(w)].append(w)
 original_map={ck(r):r for r in original};ctxmap={ck(r):r for r in ctx};scount=0;bindings=0;ends=0;wcount=0;pixel_checks=0;states=Counter()
 def observed(y,x,stencil):return [(dy,dx) for dy,dx in stencil if valid[y+dy,x+dx]]
 def vals(v,y,x,pts):return [frac(v[y+dy,x+dx]) for dy,dx in pts]
 for srow in src:
  i,y,x=srow['candidate_index'],srow['y'],srow['x'];sky=observed(y,x,S);ad=len(sky)>=129 and len(observed(y,x,C))==29;require(ad==srow['admitted'],'source admission');
  if not ad:continue
  ss=[sum(vals(v,y,x,C),F(0))-29*median(vals(v,y,x,sky)) for v in A]
  for variant in ('dilate5','dilate10'):
   k=(i,variant);s=SMap[k];rows=P[k];expected=[(r['y'],r['x']) for r in grid if r['measurement_pass'] and r['y']//256==y//256 and r['x']//512==x//512 and (variant=='dilate5' or r['screen10'])];require(expected==[(r['control_y'],r['control_x']) for r in rows],'control roster');require(s['source_sky']==len(sky) and s['source_sky_offsets_21x21']==[(dy+10)*21+dx+10 for dy,dx in sky],'source stencil');require(all((yy-y)**2+(xx-x)**2>400 for yy,xx in expected) and all((yy-vy)**2+(xx-vx)**2>400 for j,(yy,xx) in enumerate(expected) for vy,vx in expected[:j]),'disjoint packets');prepared=[];B=[];nex=0
   for p,(yy,xx) in zip(rows,expected):
    present=observed(yy,xx,sky);missing=[(dy+10)*21+dx+10 for dy,dx in sky if (dy,dx) not in set(present)];require(p['missing_offsets_21x21']==missing and len(observed(yy,xx,C))==29 and len(observed(yy,xx,S))>=129,'packet stencil');n=len(missing);nex+=n==0;bb=[];pp=[]
    for v in A:
     z=vals(v,yy,xx,present);c=sum(vals(v,yy,xx,C),F(0));pp.append((c,z,n));N=len(sky);finite=(N-1)//2-n>=0 and N//2<len(z)
     # Compute exact extrema by filling the missing entries at observed extrema and sorting.
     if finite:lo=c-29*median(z+[max(z)]*n);hi=c-29*median(z+[min(z)]*n);bb.append((lo,hi))
     else:bb.append(None)
    require([None if b is None else list(map(str,b)) for b in bb]==p['branch_aperture_intervals'],'aperture bounds');B.append(bb);prepared.append(pp);pixel_checks+=3
   require(s['exact_controls']==nex and s['admitted_controls']==len(rows),'support count');scount+=1
   for pair,(ia,ib) in PAIRS.items():
    q=ctxmap[(*k,pair)];o=original_map[(*k,pair)];delta=ss[ib]-ss[ia];require(F(q['source_delta'])==F(o['source_delta'])==delta and q['n_all_controls']==len(rows) and q['n_exact_controls']==nex and q['complete_reference_eligible']==(nex>=30),'source and count binding');rr=[None if b[ia] is None or b[ib] is None else (b[ib][0]-b[ia][1],b[ib][1]-b[ia][0]) for b in B];bindings+=len(rr)
    if len(rows)<30 or any(v is None for v in rr):require(q['state']=='HOLD_INSUFFICIENT_OR_UNBOUNDED' and q['upper_exact'] is None and not W[(*k,pair)],'HOLD required');states[q['state']]+=1;continue
    l,u=zip(*rr);ml,mu=median(l),median(u);endpoint=[abs(delta-m)-quantile([max(F(0),p-m,m-r) for p,r in rr]) for m in (ml,mu)];M=max(endpoint);require(M==F(q['upper_exact']) and list(map(str,endpoint))==q['endpoint_margins'] and [str(ml),str(mu)]==q['endpoint_centers'],'exact upper');ends+=2
    lower=max(F(0),delta-mu,ml-delta)-quantile([max(abs(p-mu),abs(r-ml)) for p,r in rr]);upper=max(abs(delta-ml),abs(delta-mu))-quantile([max(F(0),p-mu,ml-r) for p,r in rr]);require(q['outer_bound']==o['natural_bound']==list(map(str,(lower,upper))),'conservative outer');got={}
    for w in W[(*k,pair)]:
     require(w['kind'] not in got,'duplicate witness');f={j:(F(a),F(b)) for j,a,b in w['fills_control_index_A_B']};require(len(f)==len(w['fills_control_index_A_B']) and set(f)=={j for j,p in enumerate(prepared) if p[ia][2]},'missing fill keys');v=[]
     for j,p in enumerate(prepared):
      c1,z1,n=p[ia];c2,z2,n2=p[ib];require(n==n2,'missing-count mismatch');
      if n:
       a,b=f[j];require(min(z1)<=a<=max(z1) and min(z2)<=b<=max(z2),'fill outside observed extrema');m1=median(z1+[a]*n);m2=median(z2+[b]*n)
      else:m1=median(z1);m2=median(z2)
      v.append(c2-c1+29*(m1-m2));require(rr[j][0]<=v[-1]<=rr[j][1],'witness interval')
     m=metric(delta,v);require(list(map(str,v))==w['contrasts_exact'] and F(w['margin_exact'])==m,'witness recomputation');got[w['kind']]=m;wcount+=1
    require(got.get('ATTAINING_UPPER')==M and set(got)<= {'ATTAINING_UPPER','NEGATIVE_COMPLETION'},'attainment');
    if M<-T:require(q['state']=='CERTIFIED_NOT_ABOVE' and 'NEGATIVE_COMPLETION' not in got,'negative label')
    elif q['state']=='OPPOSING_COMPLETIONS':require(M>T and got.get('NEGATIVE_COMPLETION',F(0))<-T,'opposing witnesses')
    elif q['state']=='CERTIFIED_ABOVE_SUFFICIENT':require(lower>T and M>T and 'NEGATIVE_COMPLETION' not in got,'positive sufficient bound')
    else:require(q['state']=='HOLD_NOT_CERTIFIED_BY_UPPER' and 'NEGATIVE_COMPLETION' not in got,'unresolved label')
    states[q['state']]+=1
 summary=read('SUMMARY');require(scount==len(supp) and wcount==len(wit) and dict(states)==summary['states'] and sum(states.values())==len(ctx),'summary/witness coverage');result={'status':'PASS_INDEPENDENT_EXACT_ARITHMETIC_ON_RATE_ARRAYS','contexts':len(ctx),'support_contexts':scount,'aperture_intervals_rechecked':pixel_checks,'contrast_bindings':bindings,'endpoint_checks':ends,'witness_vectors':wcount,'states':dict(states),'scope':'Independent arithmetic/packet verification on same stored RATEs and archived selection/screen ledgers. Not independent pipeline processing, physical validity, or human review.'};(root/'INDEPENDENT_QA.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');return result

def run(paths,out):
 A=[];Q=[]
 for p in paths:
  h={v.header.get('EXTNAME','PRIMARY'):v for v in read_hdus(p)};A.append(h['SCI'].data);Q.append(h['DQ'].data)
 return verify_arrays(A,Q,out)
