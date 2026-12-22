#!/usr/bin/env python3
"""Plot the MP2/SCS totals from one edslib CLI JSON file.

The optional reference must refer to the same geometry. For the supplied
benzene_pd.psi4mol, S22B CCSD(T)/CBS gives -2.654 kcal/mol.
"""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result', type=Path, help='edslib JSON output')
    parser.add_argument('--reference', type=float, help='reference energy in kcal/mol, at the same geometry')
    parser.add_argument('--output', type=Path, default=Path('benzene-scs.svg'))
    args = parser.parse_args()
    data = json.loads(args.result.read_text())
    e = data['components_hartree']
    values = [e[key] * 627.5094740631 for key in ('DE(MP2)', 'DE(MP2)SCS')]
    fig, ax = plt.subplots(figsize=(5.4, 3.8))
    ax.bar(['CP-MP2', 'CP-SCS-MP2'], values, width=.55, color=['#b85c50', '#438977'])
    ax.axhline(0, color='.6', linewidth=.8)
    if args.reference is not None:
        ax.axhline(args.reference, color='#253845', linestyle='--', linewidth=1.3,
                   label=f'Reference: {args.reference:.3f} kcal/mol')
        ax.legend(frameon=False, loc='lower right', fontsize=9)
    extent = max(abs(v) for v in values + [args.reference or 0])
    for i, value in enumerate(values):
        ax.text(i, value - .035 * extent, f'{value:.4f}', ha='center', va='top')
    ax.set(title='Parallel-displaced benzene: one geometry', ylabel='Interaction energy / kcal mol⁻¹',
           ylim=(min(0, *values, args.reference or 0) - .25 * extent, max(0, *values) + .1 * extent))
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(args.output, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    main()
