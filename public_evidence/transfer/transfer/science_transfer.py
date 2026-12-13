"""Prospective application of the archived measurement selector and exact Q95 upper theorem.
New outer wrapper only: no field selection, tuning, or physical calibration.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import sys,json,math
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R/'locked_source/kit/code'));sys.path.insert(0,str(R/'locked_source/p2'))
import numpy as np
import analyze as a
import diagnose as d
from run_paired_background import CORE,SKY,PAIRS
from rational_two_sided import med,q95,TOL
from fits_reader import read_hdus
import triplet_guard as g

def exact_upper(s,l,u):
    g.need(len(l)==len(u) and len(l)>=30 and all(x<=y for x,y in zip(l,u)),'finite admitted scalar box required')
    n=len(l);h=n//2;low,high=sorted(l),sorted(u);candidates=[]
    for c in (med(l),med(u)):
        if n%2:t=c
        else:
            g.need(F(19,20)>=F(h,n-1),'Q95 shortcut condition')
            d1=low[h]-c;d2=c-high[h-1];t=c-max(F(0),d1) if d1>=d2 else c+max(F(0),d2)
        w=[max(x,min(y,t)) for x,y in zip(l,u)]
        m=abs(s-c)-q95([max(F(0),x-c,c-y) for x,y in zip(l,u)])
        g.need(med(w)==c and d.G(w,s)==m,'attaining endpoint mismatch')
        candidates.append((m,c,w))
    best=max(range(2),key=lambda i:candidates[i][0]);return candidates,best

def packet_records(arrays,dqs,original,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    load=lambda n:json.loads((Path(original)/(n+'.json')).read_text())
    source=load('SOURCE_ADMISSION');grid=load('BACKGROUND_GRID');old=load('CONTEXTS');oldmap={(r['candidate_index'],r['variant'],r['pair']):r for r in old}
    g.need(len(oldmap)==len(old),'duplicate context')
    valid=np.logical_and.reduce([np.isfinite(a0)&(q==0) for a0,q in zip(arrays,dqs)])
    def cut(y,x):return valid[y-10:y+11,x-10:x+11]
    def sci(y,x):return [np.asarray(v[y-10:y+11,x-10:x+11],float) for v in arrays]
    support=[];packets=[];contexts=[];witnesses=[];checks=0
    for v in source:
        if not v['admitted']:continue
        i,y,x=v['candidate_index'],v['y'],v['x'];mask=cut(y,x)&SKY;n=int(mask.sum());ss=[a.net(z,mask) for z in sci(y,x)]
        g.need(n==v['sky_count'] and n>=129 and cut(y,x)[CORE].all(),'source admission')
        for variant in ('dilate5','dilate10'):
            loc=[r for r in grid if r['measurement_pass'] and r['y']//256==y//256 and r['x']//512==x//512 and (variant=='dilate5' or r['screen10'])]
            centers=[(r['y'],r['x']) for r in loc];g.need(len(set(centers))==len(centers),'duplicate controls')
            # Pairwise disks must be disjoint within this context; no cross-context independence.
            disjoint=all((yy-y)**2+(xx-x)**2>400 for yy,xx in centers) and all((yy-vy)**2+(xx-vx)**2>400 for j,(yy,xx) in enumerate(centers) for vy,vx in centers[:j]);g.need(disjoint,'overlapping packet footprints')
            P=[];B=[];exact=0
            for yy,xx in centers:
                m=mask&cut(yy,xx);missing=np.flatnonzero((mask&~m).ravel()).tolist();exact+=not missing;cs=sci(yy,xx);bb=[a.aperture_bounds(z,m,n) for z in cs];P.append([d.prep(z,m,n) for z in cs] if all(b is not None for b in bb) else None);B.append(bb)
                packets.append({'candidate_index':i,'variant':variant,'control_y':yy,'control_x':xx,'missing_offsets_21x21':missing,'branch_aperture_intervals':[None if b is None else list(map(str,b)) for b in bb]})
            support.append({'candidate_index':i,'variant':variant,'source_sky':n,'source_sky_offsets_21x21':np.flatnonzero(mask.ravel()).tolist(),'admitted_controls':len(loc),'exact_controls':exact,'disjoint_within_context':disjoint})
            for ia,ib in PAIRS:
                pair=a.pairname(ia,ib);key=(i,variant,pair);o=oldmap[key];s=ss[ib]-ss[ia];g.need(F(o['source_delta'])==s and o['n_all_controls']==len(loc) and o['n_exact_controls']==exact,'original context mismatch')
                rows=[a.diff(b[ia],b[ib]) for b in B];outer=a.bounds(s,rows);g.need((list(map(str,outer)) if outer else None)==o['natural_bound'],'outer parity');r={'candidate_index':i,'variant':variant,'pair':pair,'source_delta':str(s),'n_all_controls':len(loc),'n_exact_controls':exact,'complete_reference_eligible':exact>=30,'outer_bound':o['natural_bound'],'state':'HOLD_INSUFFICIENT_OR_UNBOUNDED','upper_exact':None}
                if len(rows)>=30 and all(b is not None for b in rows):
                    l,u=map(list,zip(*rows));ends,j=exact_upper(s,l,u);m,c,w=ends[j];checks+=2;r.update(upper_exact=str(m),endpoint_margins=[str(t[0]) for t in ends],endpoint_centers=[str(t[1]) for t in ends],state='HOLD_NOT_CERTIFIED_BY_UPPER')
                    def add_witness(kind,vector,margin):
                        fills=[]
                        for k,(p,val) in enumerate(zip(P,vector)):
                            g.need(p is not None and l[k]<=val<=u[k],'witness interval');z=d.lift(p[ia],p[ib],val)
                            if z is not None:fills.append([k,*z])
                        witnesses.append({'candidate_index':i,'variant':variant,'pair':pair,'kind':kind,'margin_exact':str(margin),'contrasts_exact':list(map(str,vector)),'fills_control_index_A_B':fills})
                    add_witness('ATTAINING_UPPER',w,m)
                    if m<-TOL:r['state']='CERTIFIED_NOT_ABOVE'
                    elif m>TOL:
                        found,nprop=d.propose(l,u,s);r['finite_proposal_count']=nprop
                        if 'NOT_ABOVE' in found:
                            _,negative,nm=found['NOT_ABOVE'];add_witness('NEGATIVE_COMPLETION',negative,nm);r['state']='OPPOSING_COMPLETIONS'
                        elif outer is not None and outer[0]>TOL:r['state']='CERTIFIED_ABOVE_SUFFICIENT'
                contexts.append(r)
    g.need(len(contexts)==len(oldmap) and {(r['candidate_index'],r['variant'],r['pair']) for r in contexts}==set(oldmap),'missing context')
    for n,x in [('SUPPORT',support),('PACKETS',packets),('CONTEXTS',contexts),('WITNESSES',witnesses)]:g.dump(out/(n+'.json'),x)
    # Same-context complete-reference challenge is reported separately; median fill of missing sky
    # with the median of retained sky leaves that median unchanged (no separate new method claim).
    def pointlabel(v):return None if v is None else 'ABOVE' if F(v)>TOL else 'NOT_ABOVE' if F(v)<-TOL else 'BOUNDARY'
    comparison=[{'candidate_index':o['candidate_index'],'variant':o['variant'],'pair':o['pair'],'reference_label':pointlabel(o['complete_G']),'observed_median_fill_label':pointlabel(o['observed_only_G']),'conservative_hidden_status':o['hidden_status'],'challenge_status':o['challenge_status']} for o in old if o['complete_G'] is not None]
    g.dump(out/'COMPLETE_REFERENCE_CHALLENGE.json',comparison)
    summary={'status':'REQUIRES_INDEPENDENT_VERIFICATION','sources_selected':len(source),'sources_admitted':sum(v['admitted'] for v in source),'contexts':len(contexts),'support_contexts':len(support),'packets':len(packets),'complete_reference_contexts':sum(r['complete_reference_eligible'] for r in contexts),'states':dict(Counter(r['state'] for r in contexts)),'states_without_complete_reference':dict(Counter(r['state'] for r in contexts if not r['complete_reference_eligible'])),'endpoint_attainment_checks':checks,'witness_vectors':len(witnesses),'scope':'One exposure; dependent contexts. Sharp upper on independent finite boxes. Hypothetical packet fills, not physically realizable jointly across contexts. Failed negative search is HOLD, no physical validation.'}
    g.dump(out/'SUMMARY.json',summary);return summary

def run(paths,out):
    arrays=[];dqs=[]
    for p in paths:
        h={q.header.get('EXTNAME','PRIMARY'):q for q in read_hdus(p)};g.need(h['SCI'].header.get('BUNIT')=='DN/s','units');arrays.append(h['SCI'].data);dqs.append(h['DQ'].data)
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    a.analyze_arrays(arrays,dqs,out/'original_measurement');summary=packet_records(arrays,dqs,out/'original_measurement',out/'exact');return summary
