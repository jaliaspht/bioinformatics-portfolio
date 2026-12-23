"""Draw docs/pipeline_flow.png. Rerun after changing the pipeline steps."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

H = 0.66
EDGE = "#33415c"
REF, SAMPLE, ONCE = "#eef2f7", "#e8f4ea", "#fdf1e3"

# name: (x centre, y centre, width, label, fill)
boxes = {
    "gtf":      (1.6, 9.0, 2.6, "Ensembl 116 GTF\nMANE v1.5", REF),
    "gnomad":   (4.6, 9.0, 2.6, "gnomAD v4.1\nexomes + genomes", REF),
    "clinvar":  (7.6, 9.0, 2.6, "ClinVar VCF\n+ submission_summary", REF),
    "bundle":   (4.6, 7.6, 8.6, "Reference bundle, cut to the 84 SF genes (±5 kb)\n"
                                "regions BED · masked GRCh38 FASTA · gnomAD · ClinVar", REF),
    "sheet":    (1.6, 5.6, 2.6, "Samplesheet\nsample, VCF, sex", SAMPLE),
    "prep":     (4.6, 5.6, 2.6, "PREP_SAMPLE_VCF\nbcftools 1.25", SAMPLE),
    "vep":      (4.6, 4.2, 2.6, "VEP 116.3\nGTF mode, MANE Select", SAMPLE),
    "verdict":  (7.6, 2.8, 2.6, "CLINVAR_VERDICT\ncondition check per SCV", ONCE),
    "classify": (4.6, 2.8, 2.6, "CLASSIFY\nper-gene ACMG rules + QC", SAMPLE),
    "report":   (4.6, 1.4, 2.6, "REPORT\nPDF + HTML per sample", SAMPLE),
}


def top(n):    x, y, w, *_ = boxes[n]; return (x, y + H / 2)
def bottom(n): x, y, w, *_ = boxes[n]; return (x, y - H / 2)
def left(n):   x, y, w, *_ = boxes[n]; return (x - w / 2, y)
def right(n):  x, y, w, *_ = boxes[n]; return (x + w / 2, y)


arrows = [
    (bottom("gtf"), (1.6, 7.6 + H / 2)),
    (bottom("gnomad"), top("bundle")),
    (bottom("clinvar"), (7.6, 7.6 + H / 2)),
    ((4.6, 7.6 - H / 2), top("prep")),
    ((7.6, 7.6 - H / 2), top("verdict")),
    (right("sheet"), left("prep")),
    (bottom("prep"), top("vep")),
    (bottom("vep"), top("classify")),
    (left("verdict"), right("classify")),
    (bottom("classify"), top("report")),
]

fig, ax = plt.subplots(figsize=(9.5, 9.0), dpi=150)
ax.set_xlim(0, 9.2)
ax.set_ylim(0.8, 9.9)
ax.axis("off")

for x, y, w, label, fill in boxes.values():
    ax.add_patch(FancyBboxPatch((x - w / 2, y - H / 2), w, H, boxstyle="round,pad=0.04",
                                fc=fill, ec=EDGE, lw=1.2))
    ax.text(x, y, label, ha="center", va="center", fontsize=9.5)

for start, end in arrows:
    ax.annotate("", xy=end, xytext=start,
                arrowprops=dict(arrowstyle="-|>", color=EDGE, lw=1.3, shrinkA=3, shrinkB=3))

ax.text(0.3, 9.7, "Built once per ClinVar release (--build_references)", fontsize=10,
        color="#5a6680", weight="bold")
ax.plot([0.2, 9.0], [6.65, 6.65], ls=(0, (4, 3)), color="#b8c0cc", lw=1)
ax.text(0.3, 6.35, "Each run", fontsize=10, color="#2f6b3a", weight="bold")

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pipeline_flow.png")
fig.savefig(out, bbox_inches="tight", facecolor="white")
print(out)
