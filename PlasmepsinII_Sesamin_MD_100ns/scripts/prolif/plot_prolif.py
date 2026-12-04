from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import figentra as fg
from matplotlib.colors import ListedColormap
ROOT=Path('/content/drive/MyDrive/MDA') if Path('/content/drive/MyDrive/MDA').exists() else Path('/mnt/data/MDA_100ns')
OUT=ROOT/'analysis_reproduced'/'prolif'
d=pd.read_csv(OUT/'interaction_summary.csv'); occ=pd.read_csv(OUT/'interaction_occupancy.csv'); z=np.load(OUT/'fingerprints.npz'); bits=z['bits']; times=z['times']; res=z['residues']; kinds=z['interactions'];
fg.apply_style(); fig,axs=plt.subplots(3,1,figsize=(183/25.4,235/25.4),layout='constrained',gridspec_kw={'height_ratios':[1,1.5,1.5]}); a,b,c=axs
names={'Hydrophobic':'Hydrophobic','HBAcceptor':'H-bond acceptor','HBDonor':'H-bond donor','PiStacking':'π–π stacking','CationPi':'Cation–π','PiCation':'π–cation','Anionic':'Anionic','Cationic':'Cationic','VdWContact':'vdW contact'}
active=d[d.occupancy_percent>0].sort_values('occupancy_percent'); a.barh([names[x] for x in active.interaction],active.occupancy_percent,color='#245486');a.set_xlim(0,115);a.set_xticks([0,20,40,60,80,100]);fg.style_axes(a,xlabel='Frames with interaction (%)',ylabel='Interaction type');
for i,v in enumerate(active.occupancy_percent):a.text(v+1.5,i,f'{v:.1f}',va='center',fontsize=9)
# Top residues by any interaction; include all observed interaction classes.
ro=pd.read_csv(OUT/'residue_occupancy.csv').head(15).residue.tolist(); act=active.interaction.tolist()[::-1]; mat=np.array([[bits[:,list(res).index(r),list(kinds).index(k)].mean()*100 for k in act] for r in ro]); im=b.imshow(mat,aspect='auto',vmin=0,vmax=100,cmap='Blues',interpolation='nearest'); b.set_xticks(range(len(act)),[names[k] for k in act],rotation=20,ha='right');b.set_yticks(range(len(ro)),ro);fg.style_axes(b,xlabel='Interaction type',ylabel='Residue'); cb=fig.colorbar(im,ax=b,pad=.02);cb.set_label('Occupancy (%)',fontweight='bold');
for i in range(len(ro)):
 for j in range(len(act)):
  if mat[i,j]>=1:b.text(j,i,f'{mat[i,j]:.0f}',ha='center',va='center',fontsize=7,color='white' if mat[i,j]>55 else 'black')
# Temporal barcode of most occupied residue-type features.
sel=occ.head(14); m=np.array([bits[:,list(res).index(r.residue),list(kinds).index(r.interaction)] for r in sel.itertuples()]);c.imshow(m,aspect='auto',interpolation='nearest',extent=[-.05,100.05,len(m)-.5,-.5],cmap=ListedColormap(['white','#245486']),vmin=0,vmax=1,rasterized=True); c.set_xlim(0,100); c.set_yticks(range(len(m)),[f'{r.residue} · {names[r.interaction]}' for r in sel.itertuples()]);fg.style_axes(c,xlabel='Time (ns)',ylabel='Interaction fingerprint');
for ax,letter in zip(axs,'ABC'):
 ax.set_title(letter,loc='left',fontweight='bold',fontsize=14);ax.tick_params(labelsize=8);ax.xaxis.label.set_size(10);ax.yaxis.label.set_size(10)
fg.save_figure(fig,'ProLIF_interaction_fingerprints',output_dir=OUT,formats=['png','svg'],dpi=600,close=False);fig.savefig(OUT/'preview.png',dpi=145,facecolor='white');plt.close(fig)
print('Figentra',fg.__version__);print(d.to_string(index=False));print('Export complete')
