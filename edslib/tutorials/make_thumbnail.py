#!/usr/bin/env python3
"""Draw the teaching-gallery thumbnail from the calculated scan (not a fitted model)."""
import argparse
import json
from pathlib import Path
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path,default=HERE/'tutorial-thumbnail.png')
args=parser.parse_args()
data=json.loads((HERE/'eds_sapt_reference.json').read_text())
fig,axes=plt.subplots(1,2,figsize=(8.4,4.62),sharex=True,sharey=True)
for ax,system,title in zip(axes,('water_dimer','ho2_water'),('Water dimer','HO₂···H₂O')):
    rows=sorted((r for r in data['rows'] if r['system']==system),key=lambda r:r['R_angstrom'])
    for method,key,label,colour in [('eds','EDS MP2 TOTAL ENERGY','EDS / MP2','#2864a5'),('sapt','SAPT TOTAL ENERGY','SAPT0','#c84c45')]:
        ax.plot([r['R_angstrom'] for r in rows],[r[method][key]*627.5094740631 for r in rows],
                'o-',color=colour,label=label,lw=2.2,ms=4)
    ax.axhline(0,color='#9facba',lw=.8)
    ax.set(title=title,xlabel='O···O distance / Å',ylim=(-8.8,7.8))
    ax.grid(alpha=.18)
    ax.spines[['top','right']].set_visible(False)
    ax.legend(fontsize=10,frameon=False)
fig.suptitle('EDS and SAPT distance scans',fontsize=18,fontweight='medium',y=.97)
fig.supylabel('Interaction energy / kcal mol⁻¹',fontsize=11,x=.02)
fig.tight_layout(rect=(.03,0,1,.94))
fig.savefig(args.output,dpi=100,facecolor='white')
print(args.output)
