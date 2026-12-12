import json,sys
from pathlib import Path
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
p=Path(sys.argv[1]);o=Path(sys.argv[2]);s=json.loads((p/'SUMMARY.json').read_text());d={x['name']:x['cost'] for x in s['plans']};plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'pdf.fonttype':42})
fig,ax=plt.subplots(2,1,figsize=(7.0,5.35),gridspec_kw={'height_ratios':[1,1.65]});fig.subplots_adjust(left=.29,right=.93,top=.93,bottom=.13,hspace=.72)
a=ax[0];a.set_title('(a) A point decision is not a guarantee',loc='left',weight='medium');a.barh([1],45,color='#397e69',height=.48);a.barh([1],87,left=45,color='#b9c2cb',height=.48);a.barh([0],45,color='#397e69',height=.48);a.barh([0],56,left=45,color='#cc9744',height=.48);a.barh([0],31,left=101,color='#477ba8',height=.48)
for yy,x,w,lab in [(1,0,45,'45'),(1,45,87,'87 both labels'),(0,0,45,'45'),(0,45,56,'56 N*'),(0,101,31,'31 A*')]:a.text(x+w/2,yy,lab,ha='center',va='center',fontsize=8.5,color='white' if x==0 or (yy==0 and x==101) else '#17212b')
a.set_yticks([1,0],['Certified outcome','Midpoint contrast']);a.set_xlim(0,132);a.set_xlabel('Dependent reporting contexts');a.spines[['top','right','left']].set_visible(False);a.tick_params(axis='y',length=0);a.text(0,-.6,'* A/N are point labels in contexts with verified opposing completions.',transform=a.transAxes,fontsize=8)
a=ax[1];a.set_title('(b) Compare unique requested positions',loc='left',weight='medium');names=['Separate, then union','Sequential (forward)','Sequential (reverse)','Shared ratio greedy','Exact optimum'];keys=['separate_then_union','sequential_forward','sequential_reverse','shared_ratio_greedy','exact_certificate'];vs=[d[k] for k in keys];ys=list(range(5));a.barh(ys,vs,color=['#9ba6b2','#9ba6b2','#9ba6b2','#9ba6b2','#397e69'],height=.58);a.invert_yaxis();a.set_yticks(ys,names);a.set_xlim(0,500);a.axvline(412,ls='--',c='#397e69',lw=1.1);a.text(407,-.47,'Certified lower bound',color='#397e69',fontsize=8,ha='right',va='center');
for y,v in zip(ys,vs):a.text(v+5,y,str(v),va='center',fontsize=9)
a.spines[['top','right','left']].set_visible(False);a.tick_params(axis='y',length=0);a.set_xlabel('Unique additional detector positions');a.grid(axis='x',alpha=.12);a.set_axisbelow(True);fig.text(.29,.025,'All five plans meet the 30-control gate in all 44 contexts.',fontsize=7.7)
fig.savefig(o,metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
