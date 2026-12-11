#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# flowsheetBreakdownFigure.py
# 8-row x 1-column grid. Each flowsheet occupies two consecutive rows:
#   CapEx stacked horizontal bar (own x-axis)
#   OpEx  stacked horizontal bar (own x-axis)
# A SINGLE per-flowsheet legend hovers to the right, vertically centered
# between that flowsheet's CapEx and OpEx rows (one legend per flowsheet,
# listing the union of its units). Absolute $/ton E-GROW; CVD-safe, globally
# consistent unit colors. FS2 values are PRELIMINARY placeholders.
# ---------------------------------------------------------------------------

import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Patch

# ---------------------------------------------------------------------------
# 1. DATA  (absolute $/ton; edit these dictionaries directly)
# ---------------------------------------------------------------------------
fs4CapEx = {'Prep Tank': 0.0190, 'Electrolyzer': 0.6563, 'Receive Tank': 0.0145, 'Storage Tank': 0.3131}
fs4OpEx  = {'Prep Tank': 2.4632, 'Electrolyzer': 2.0767, 'Receive Tank': 1.0744}

fs5CapEx = {'Prep Tank': 0.0192, 'Electrolyzer': 0.6624, 'Sparger': 0.0099, 'Storage Tank': 0.3143}
fs5OpEx  = {'Prep Tank': 2.4862, 'Electrolyzer': 2.0960, 'Sparger': 0.3153}

flowsheets = [
    ('FS4',  fs4CapEx, fs4OpEx),
    ('FS5',  fs5CapEx, fs5OpEx),
    # ('FS2', fs2CapEx, fs2OpEx),
    # ('FS3',  fs3CapEx, fs3OpEx),
]

# ---------------------------------------------------------------------------
# 2. STYLE
# ---------------------------------------------------------------------------
mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.linewidth': 0.6,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

# Global CVD-safe (Okabe-Ito) color per unit, so a unit is one color everywhere.
unitColors = {
    'Prep Tank':     '#0072B2',
    'Electrolyzer':  '#E69F00',
    'Centrifuge':    '#009E73',
    'Dryer':         '#D55E00',
    'Receive Tank':  '#CC79A7',
    'GO Membrane':   '#56B4E9',
    'NF':            '#F0E442',
    'GPM':           '#000000',
    'Sparger':       '#009E73',
    'Storage Tank':  '#999999',
}
def colorFor(unit):
    return unitColors.get(unit, '#BAB0AC')

# ---------------------------------------------------------------------------
# 3. FIGURE  (4 rows x 1 col; tight landscape)
# ---------------------------------------------------------------------------
nRows = 2 * len(flowsheets)
hspace = 1.10

fig = plt.figure(figsize=(8.0, 3.6))
gs = fig.add_gridspec(nRows, 1, hspace=hspace,
                      left=0.06, right=0.78, top=0.92, bottom=0.16)

barHeight = 0.50

def drawBar(ax, breakdown, xMax, title):
    left = 0.0
    for unit, val in breakdown.items():
        ax.barh(0, val, height=barHeight, left=left,
                color=colorFor(unit), edgecolor='white', linewidth=0.5)
        left += val
    ax.set_xlim(0, xMax)
    ax.set_ylim(-0.4, 0.4)
    ax.set_yticks([])
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.tick_params(axis='x', labelsize=11, length=2)
    ax.grid(axis='x', linestyle=':', linewidth=0.4, color='#cccccc')
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=2)

rowIdx = 0
for name, cap, op in flowsheets:
    capTot = sum(cap.values())
    opTot = sum(op.values())

    axCap = fig.add_subplot(gs[rowIdx, 0]); rowIdx += 1
    axOp = fig.add_subplot(gs[rowIdx, 0]); rowIdx += 1

    drawBar(axCap, cap, capTot * 1.10, f'{name}  CapEx  (${capTot:.1f}/ton)')
    drawBar(axOp,  op,  opTot * 1.10, f'{name}  OpEx  (${opTot:.1f}/ton)')

    units = list(cap)
    for u in op:
        if u not in units:
            units.append(u)
    handles = [Patch(facecolor=colorFor(u), edgecolor='white', label=u)
               for u in units]

    # Vertically center between CapEx and OpEx rows using -hspace / 2
    axCap.legend(handles=handles, loc='center left',
                 bbox_to_anchor=(1.02, -hspace / 2), fontsize=11, frameon=False,
                 handlelength=1.0, handleheight=1.0, labelspacing=0.2,
                 borderpad=0.0)

fig.text(0.42, 0.03, 'Cost of manufacturing  ($ / ton E-GROW)',
         ha='center', fontsize=11)

# Save BEFORE plt.show() so the figure state isn't cleared
fig.savefig('flowsheetResultsFS4FS5.pdf', format='pdf', bbox_inches='tight', pad_inches=0.05)
plt.show()

