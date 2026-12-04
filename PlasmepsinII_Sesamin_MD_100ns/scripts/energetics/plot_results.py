from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import figentra as fg
from matplotlib.ticker import MultipleLocator, MaxNLocator
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'binding_energies.csv'); r=pd.read_csv(p/'residue_decomposition_summary.csv');r=r[r.resname!='LIG'].sort_values('total').head(12).iloc[::-1]
fg.apply_style()
fig=plt.figure(figsize=(9.6,6.8)); gs=fig.add_gridspec(2,2,height_ratios=[1,1.25],hspace=.45,wspace=.42)
a=fig.add_subplot(gs[0,:]); b=fig.add_subplot(gs[1,0]); c=fig.add_subplot(gs[1,1]); colors={'PB':'#B52235','GB':'#164A84'}
for method in ['PB','GB']:
 x=d[d.method==method]; a.plot(x.time_ns,x.total,'o-',ms=4,lw=1.5,color=colors[method],label='MM-'+method+'SA')
a.axhline(0,color='0.5',lw=.7);a.set_xlim(-2,102);a.xaxis.set_major_locator(MultipleLocator(20));a.legend(frameon=False,ncol=2,loc='upper right'); fg.style_axes(a,xlabel='Time [ns]',ylabel='Binding energy [kcal/mol]')
terms=['vdw','electrostatic','polar_solvation','nonpolar_solvation','total']; labels=['vdW','Electrostatic','Polar','Nonpolar','Total']; pos=np.arange(len(terms));
for i,method in enumerate(['PB','GB']):
 x=d[d.method==method];b.bar(pos+(i-.5)*.35,x[terms].mean(),width=.34,yerr=x[terms].std(ddof=1),error_kw={'lw':.75,'capsize':2},color=colors[method],label='MM-'+method+'SA')
b.axhline(0,color='0.5',lw=.7);b.set_xticks(pos,labels,rotation=30,ha='right');fg.style_axes(b,ylabel='Energy [kcal/mol]');b.yaxis.set_major_locator(MaxNLocator(6))
labels=[f'{q.resname}{q.resid}' for q in r.itertuples()];c.barh(np.arange(len(r)),r.total,xerr=r.total_sd,color='#164A84',height=.7,error_kw={'lw':.65,'capsize':2});c.set_yticks(np.arange(len(r)),labels);c.axvline(0,color='0.5',lw=.7);fg.style_axes(c,xlabel='MM-GBSA contribution [kcal/mol]');c.xaxis.set_major_locator(MaxNLocator(5))
for ax,letter in zip([a,b,c],'ABC'): ax.text(-.09 if ax is not a else -.045,1.06,letter,transform=ax.transAxes,weight='bold',fontsize=14,ha='left',va='bottom')
fig.subplots_adjust(left=.12,right=.98,bottom=.13,top=.95);fg.save_figure(fig,'Binding_energetics',output_dir=p,formats=['png','svg'],dpi=600);fig.savefig(p/'preview.png',dpi=160,bbox_inches='tight');plt.close(fig)
