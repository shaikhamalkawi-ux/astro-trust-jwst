from pathlib import Path
from fractions import Fraction as F
import csv
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype']=42
import matplotlib.pyplot as plt
import numpy as np
rows=list(csv.DictReader(open('results/OUTER_REGIONS.csv')))
r=max(rows,key=lambda r:F(r['width_reduction_fraction']))
f=lambda k:float(F(r[k]));a,b=f('outer_left'),f('outer_right');a0,b0=f('relaxed_outer_left'),f('relaxed_outer_right');x=f('s');i,j=f('inner_left'),f('inner_right');h=(a+a0)/2
fig,ax=plt.subplots(figsize=(8.1,3.05));ax.axvspan(a0,a,color='#e69f00',alpha=.17);ax.axvspan(b,b0,color='#e69f00',alpha=.17)
for y,p,q,c in [(2,a0,b0,'#687c8a'),(1,a,b,'#0072b2'),(0,i,j,'#009e73')]:
 ax.plot([p,q],[y,y],lw=7,color=c,solid_capstyle='butt');ax.scatter([p,q],[y,y],s=35,facecolors='white' if y==0 else c,edgecolors=c,linewidths=1.5,zorder=3)
ax.axvline(x,color='#222222',ls='--',lw=1.2);ax.scatter([x],[.5],color='#222222',s=45,marker='D',zorder=5);ax.text(x,.6,'Measured source',ha='center',va='bottom',fontsize=8.5)
ax.scatter([h],[1.5],color='#d55e00',s=45,marker='^',zorder=4);ax.text(h,1.63,'Hypothetical source',ha='center',va='bottom',fontsize=8.5,color='#964b00')
ax.set_yticks([0,1,2],['Uniform non-exceedance\n(open inner interval)','Exact possible $G\\leq T$\n(closed outer band)','Shared-centre relaxation\n(closed outer band)']);ax.set_ylim(-.5,2.6);ax.set_xlabel('Source contrast (DN/s)');ax.set_xlim(a0-.55,b0+.45);ax.grid(axis='x',alpha=.18);ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0);ax.set_title('One archived NRCB1 control box: tighter positive-certificate boundary',fontsize=11,loc='left');ax.text(.995,.02,'Shaded: newly certifiable hypothetical contrasts',transform=ax.transAxes,ha='right',fontsize=8,color='#964b00');fig.tight_layout();fig.savefig('manuscript/figures/exact_outer_region.pdf',bbox_inches='tight');plt.close(fig)
