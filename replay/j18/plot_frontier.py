"""Replacement two-panel figure: retained J17 curves plus exact source/control budget."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.8,'pdf.fonttype':42})
loss=[F(r['loss_budget']) for r in rows if r['loss_budget'] is not None]
assert len(loss)==45
fig,(a,b)=plt.subplots(1,2,figsize=(7.0,3.05),gridspec_kw={'width_ratios':[1.18,1]});fig.subplots_adjust(left=.085,right=.98,bottom=.20,top=.87,wspace=.32)
for label,radii,col,ls in [('Source or controls only',loss,'#477ba8','-'),('Equal joint radii (exact)',[x/2 for x in loss],'#397e69','-'),('Equal joint (norm bound)',[x/4 for x in loss],'#929aa3','--')]:
    x=sorted(set([F(0),*radii,F(33,1000)]));y=[sum(r>e for r in radii) for e in x];a.step([float(e)*1000 for e in x],y,where='post',color=col,ls=ls,lw=1.5,label=label)
a.set_xlim(0,33);a.set_ylim(0,47);a.set_yticks([0,10,20,30,40,45]);a.set_xlabel(r'Error radius ($10^{-3}$ DN/s)');a.set_ylabel('Certificates retained');a.legend(loc='upper right',fontsize=7.1,frameon=False,handlelength=1.5,labelspacing=.35);a.set_title('(a) All 45 certificates',loc='left',fontsize=10,pad=7);a.grid(axis='y',alpha=.17)
r=next(r for r in rows if (r['candidate_index'],r['variant'],r['pair'])==(8,'dilate5','OFF__TO__MEDIAN'));budget=1000*float(F(r['loss_budget']));assert 11.89<budget<11.91
b.fill([0,budget,0],[0,0,budget],color='#397e69',alpha=.15,linewidth=0);b.plot([0,budget],[budget,0],color='#397e69',lw=1.5,ls='--');b.plot([0,14],[0,14],color='#b6b6b6',lw=.8,ls=':')
b.scatter([5],[5],marker='o',color='#397e69',s=26,zorder=4);b.scatter([6],[6],marker='x',color='#aa5b3c',s=36,zorder=4)
b.annotate('(5, 5)',(5,5),xytext=(2.5,5.9),fontsize=8,arrowprops=dict(arrowstyle='-',color='#666666',lw=.6));b.annotate('(6, 6)',(6,6),xytext=(7,8.0),fontsize=8,arrowprops=dict(arrowstyle='-',color='#666666',lw=.6));b.text(1.0,1.0,'Strict certificate\nretained',color='#245e4d',fontsize=8.1);b.text(8.2,11.1,'Not retained',ha='center',color='#555555',fontsize=8.1);b.text(8.8,3.2,r'$e_s+e_c=b_8$',rotation=-43,color='#245e4d',fontsize=8)
b.set_xlim(0,13);b.set_ylim(0,13);b.set_xticks([0,3,6,9,12]);b.set_yticks([0,3,6,9,12]);b.set_xlabel(r'Source error $e_s$ ($10^{-3}$ DN/s)');b.set_ylabel(r'Control error $e_c$ ($10^{-3}$ DN/s)');b.set_title('(b) Source 8: error budget',loc='left',fontsize=10,pad=7);b.set_aspect('equal',adjustable='box');
for ax in (a,b):ax.spines[['top','right']].set_visible(False)
fig.savefig(out,metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
