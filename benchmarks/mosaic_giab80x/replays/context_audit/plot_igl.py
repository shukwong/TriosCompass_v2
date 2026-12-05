"""Plot read depth and fragment allele fractions for the maternal IGL interval."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

here = Path(__file__).resolve().parent
with (here/'reads/bam_depth.tsv').open() as f:
    depth = [r for r in csv.DictReader(f, delimiter='\t')
             if r['window'].startswith('IGL') and r['scale']=='10kb']
with (here/'igl_transmission_proxies.tsv').open() as f:
    snvs = list(csv.DictReader(f, delimiter='\t'))

fig, (ax, bx) = plt.subplots(2, 1, sharex=True, figsize=(8, 4.7), constrained_layout=True)
positions = [(int(r['bed_start'])+int(r['bed_end']))/2e6 for r in depth]
for role, label, color in [('child','HG002 child','#22825a'),('father','HG003 father','#3963ad'),
                           ('mother','HG004 mother','#aa4729')]:
    ax.plot(positions, [float(r[role+'_median']) for r in depth], color=color,
            label=label, lw=1.5, alpha=.92)
ax.set_ylabel('Median read depth\nper 10 kb')
ax.set_ylim(bottom=0)
ax.legend(loc='upper right', ncol=3, fontsize=8, frameon=False)
bx.scatter([int(r['pos'])/1e6 for r in snvs], [int(r['mother_alt'])/int(r['mother_dp']) for r in snvs],
           s=12, color='#aa4729', alpha=.6, linewidths=0)
bx.set_ylabel('HG004 ALT fraction\nat child-het, father-ref sites')
bx.set_xlabel('GRCh38 chromosome 22 position (Mb)')
bx.set_ylim(-.04,1.04)
for panel in (ax,bx):
    panel.axvspan(22.38,22.89,color='#595245',alpha=.09,zorder=0)
    panel.spines[['right','top']].set_visible(False)
    panel.set_xlim(22.28,22.99)
fig.savefig(here/'igl_depth.png',dpi=160)
