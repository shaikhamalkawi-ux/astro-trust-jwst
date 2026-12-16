"""Extract exact fixed-box inputs from the hash-locked J25 numerical evidence.
No new FITS access; no changes to frozen control rosters or masks.
"""
from pathlib import Path
from zipfile import ZipFile
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import csv,io,json,sys
LOCK='273bafe15922cf936e4fd6f4eda0985816aec49890b7d5e622c924f98cda02dd'
REVIEW='5d5dc41220c5a2f8f124aab7e9d9dddea4b766c2474c2c107bf9a8087a87fbca'
def need(ok,msg):
 if not ok:raise ValueError(msg)
def zz(b):
 z=ZipFile(io.BytesIO(b));need(z.testzip() is None,'CRC');need(len(set(z.namelist()))==len(z.namelist()),'duplicate path');return z
def js(z,n):return json.loads(z.read(n))
def rows(z,n):return list(csv.DictReader(io.StringIO(z.read(n).decode())))
def write(p,x):p.write_text(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n')
def main(src,out):
 blob=src.read_bytes();need(sha256(blob).hexdigest()==LOCK,'J25 evidence archive SHA');e=zz(blob)
 for line in e.read('SHA256SUMS.txt').decode().splitlines():
  h,n=line.split(maxsplit=1);need(sha256(e.read(n.lstrip('*'))).hexdigest()==h,'manifest '+n)
 j24=zz(e.read('91ANAS_J24_Numerical_Supplement_PRIVATE.zip'));blob=j24.read('inputs/Review_Evidence.zip');need(sha256(blob).hexdigest()==REVIEW,'J24 review evidence SHA');a=zz(blob)
 pub=zz(a.read('public_evidence/ASTRO_TRUST_J20_Public_Ledgers.zip'));j18=zz(pub.read('J18_PUBLIC_INPUT.zip'));j17=zz(j18.read('inherited/91ANAS_J17_ContrastError_Reproducibility.zip'));p4=zz(j17.read('inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip'));p2=zz(p4.read('91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip'))
 pairs={'OFF__TO__MEDIAN':(0,1),'OFF__TO__AUTOPARAM':(0,2),'MEDIAN__TO__AUTOPARAM':(1,2)}
 old={(r['program'],int(r['candidate_index']),r['variant'],r['pair']):r for r in rows(j24,'results/source_regions.csv')}
 result=[];holds=[]
 for prog,slot in [('02514',None),('07583','PRIMARY_1'),('07763','PRIMARY_2'),('09258','SECONDARY_DETECTOR')]:
  def read(n):return js(p2,'results/'+n+'.json') if slot is None else js(a,'transfer/ledgers/'+slot+'/exact/'+n+'.json')
  B=defaultdict(list)
  for p in read('PACKETS'):B[p['candidate_index'],p['variant']].append(p)
  for r in read('CONTEXTS'):
   key=(prog,r['candidate_index'],r['variant'],r['pair']);cid='|'.join(map(str,key)); b=B[r['candidate_index'],r['variant']];need(len(b)==r['n_all_controls'],'count '+cid)
   if len(b)<30:
    need(r['state']=='HOLD_INSUFFICIENT_OR_UNBOUNDED','hold');holds.append(dict(context=cid,cohort=prog,n=len(b),state=r['state']));continue
   i,j=pairs[r['pair']];ints=[]
   for p in b:
    al,au=map(F,p['branch_aperture_intervals'][i]);bl,bu=map(F,p['branch_aperture_intervals'][j]);ints.append([str(bl-au),str(bu-al)])
   prior=old.pop(key);need(F(prior['s'])==F(r['source_delta']) and int(prior['n_all_controls'])==len(ints),'J24 binding '+cid)
   result.append(dict(context=cid,cohort=prog,kind='natural',s=str(F(r['source_delta'])),intervals=ints,original_state=r['state'],old_upper=prior['measured_upper'],old_region_class=prior['region_class']))
 need(not old,'unmatched J24 cases')
 for prefix,prog in [('','COSMOS_01727_masked'),('fourth/','GO01995_masked')]:
  C=defaultdict(list)
  for r in rows(e,prefix+'compared/comparison_controls_PRIVATE.csv'):C[r['context_id']].append(r)
  S={r['context_id']:r for r in js(e,prefix+'prepared/context_input.json')}
  for r in rows(e,prefix+'compared/comparison_contexts.csv'):
   cid=r['context_id'];b=C.pop(cid);s=S.pop(cid);need(len(b)==int(r['n_controls'])==s['count'],'J25 count '+cid);need([int(p['control_index']) for p in b]==s['control_ids'],'control identity '+cid)
   result.append(dict(context=cid,cohort=prog,kind='masked',s=str(F(s['source_exact'])),intervals=[[str(F(p['lower_exact'])),str(F(p['upper_exact']))] for p in b],original_state=r['certificate'],old_upper=r['exact_upper_margin'],reference_label=r['reference_label']))
  need(not C and not S,'orphan masked context')
 need(len(result)==333 and len(holds)==216 and len(set(r['context'] for r in result))==333,'roster')
 need(all(len(r['intervals'])>=30 and all(F(a)<=F(b) for a,b in r['intervals']) for r in result),'finite admitted boxes')
 write(out,dict(source_J25_SHA256=LOCK,natural_review_SHA256=REVIEW,scope='Exact scalar intervals; no new FITS or masking. GO01995 masked original HOLD labels retained. Natural insufficient-control cases excluded from box calculation.',cases=result,insufficient_control_holds=holds))
 print('Extracted',len(result),'finite cases;',len(holds),'natural HOLDs')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
