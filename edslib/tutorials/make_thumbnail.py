#!/usr/bin/env python3
"""Teaching-card image from the calculated benzene stacking reference scan."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent

def main():
    eds=json.loads((HERE/'stacking_reference.json').read_text())
    dft=json.loads((HERE/'stacking_dft_reference.json').read_text())
    rows=sorted(eds['rows'],key=lambda r:r['R_angstrom'])
    response=sorted(dft['rows'],key=lambda r:r['R_angstrom'])
    x=[r['R_angstrom'] for r in rows]
    fig,ax=plt.subplots(figsize=(8.4,4.62),dpi=100)
    for key,label,colour in [('EDS MP2 TOTAL ENERGY','CP-MP2','#2864a5'),('EDS SCS-MP2 TOTAL ENERGY','CP-SCS-MP2','#2d8a65')]:
        ax.plot(x,[r['eds'][key]*627.5094740631 for r in rows],'o-',label=label,color=colour,ms=4)
    ax.plot([r['R_angstrom'] for r in response],[r['total_energy']*627.5094740631 for r in response],'x--',label='SAPT(DFT), response',color='#c84c45',ms=5)
    benchmark=eds['benchmark']
    ax.plot(benchmark['R_angstrom'],benchmark['reference_kcal_mol'],'D',color='black',label='CCSD(T)/CBS reference point',ms=5)
    ax.set(xlim=(3.0,4.8),ylim=(-5,2),xlabel='Interplane distance R / Å',ylabel='Interaction energy / kcal mol⁻¹',title='Benzene stacking: MP2, SCS-MP2 and response SAPT(DFT)')
    ax.axhline(0,color='.7',lw=.8);ax.grid(alpha=.16);ax.legend(fontsize=9,frameon=False)
    ax.spines[['top','right']].set_visible(False)
    fig.tight_layout();fig.savefig(HERE/'tutorial-thumbnail.png',dpi=100)
    plt.close(fig)

if __name__=='__main__':main()
