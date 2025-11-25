#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
import subprocess
from pathlib import Path
from scipy.stats import gaussian_kde

# ============================================================
# CONFIGURATION
# ============================================================
VAF_THRESHOLD = 0.05
FONT_SIZE = 16
XFONT = 14

colors = {
    "DRAGEN HS 500x": "#ffcc99",
    "DRAGEN 500x": "#ffcc99",
    "DRAGEN": "#f1b16d",
    "MosaicForecast": "#b5dca9",
    "DeepSomatic 500x": "#d62728",   # bright red
    "DeepSomatic": "#ff6666",        # slightly lighter/off red
    "DeepMosaic": "#5c509d"
}

files = {
    "DRAGEN HS 500x": "hg002_dragen_500_hs/HG002_500HS_rtg/fp_nogerm.vcf.gz",
    "DRAGEN 500x": "hg002_dragen_500/fp_nogermline.vcf.gz",
    "DRAGEN": "HG002_DRAGEN_all/fp_nogermline.vcf.gz",
    "MosaicForecast": "hg002_MF/fp_nogermline.vcf.gz",
    "DeepSomatic 500x": "HG002_realing/fp_nogermline.vcf.gz",
    "DeepSomatic": "hg002_80_DS_rtg/fp_nogermline.vcf.gz",
    "DeepMosaic": "hg002_DM/fp_nogermline.vcf.gz"
}

# Desired plotting order
callers = ["DRAGEN HS 500x","DRAGEN 500x", "DRAGEN", "MosaicForecast", "DeepSomatic 500x", "DeepSomatic", "DeepMosaic"]

# ============================================================
# HELPERS
# ============================================================
def ensure_exists(path):
    if not Path(path).exists():
        raise FileNotFoundError(f"Missing: {path}")

def extract_vaf(vcf_path):
    """Extract AF or AD/DP-based VAFs from a bgzipped VCF."""
    ensure_exists(vcf_path)
    vafs = []
    with subprocess.Popen(
        ["bash", "-c",
         f"zgrep -v '^#' {vcf_path} | "
         f"grep -v 'MFtag=refhom' | "
         f"grep -v 'PRED=artifact' | "
         f"grep -v 'PRED=reference_homozygous'"],
        stdout=subprocess.PIPE, text=True
    ) as proc:
        for line in proc.stdout or []:
            flds = line.rstrip().split("\t")
            if len(flds) < 10:
                continue
            fmt, sample = flds[8].split(":"), flds[9].split(":")
            if "AF" in fmt:
                try:
                    vafs.append(float(sample[fmt.index("AF")].split(",")[0]))
                    continue
                except Exception:
                    pass
            if "AD" in fmt:
                try:
                    ad = list(map(int, sample[fmt.index("AD")].split(",")))
                    if sum(ad) > 0:
                        vafs.append(ad[1] / sum(ad))
                except Exception:
                    continue
    return [v for v in vafs if not np.isnan(v) and 0 <= v <= 1]


# ============================================================
# LOAD DATA
# ============================================================
vaf_data, counts, above5 = [], [], []

for c in callers:
    v = extract_vaf(files[c])
    vaf_data.append(v)
    counts.append(len(v))
    n_above = sum(vv > VAF_THRESHOLD for vv in v)
    above5.append(n_above)
    pct = (n_above / len(v) * 100) if len(v) > 0 else 0
    print(f"{c:<20}: {len(v):>8} FPs, {n_above:>6} >5% ({pct:4.1f}%), median={np.median(v) if v else np.nan:.3f}")

# ============================================================
# FIGURE: log₁₀(FP count) + scaled violins
# ============================================================
fig, (axL, axR) = plt.subplots(
    1, 2, figsize=(13, 5),
    gridspec_kw={'width_ratios': [1, 2]}, sharey=False
)
positions = np.arange(len(callers))

# ------------------------------
# LEFT PANEL — FP COUNTS (log₁₀)
# ------------------------------
log_counts = np.log10(np.array(counts) + 1)
axL.barh(positions, log_counts, color=[colors[c] for c in callers])
axL.set_yticks(positions)
axL.set_yticklabels(callers, fontsize=FONT_SIZE)
axL.invert_yaxis()
axL.set_xlabel("log₁₀(False Positives)", fontsize=FONT_SIZE)
axL.set_title("HG002: FP counts", fontsize=FONT_SIZE + 1)
axL.grid(axis="x", linestyle="--", alpha=0.5)
axL.tick_params(axis='both', which='major', labelsize=FONT_SIZE - 1)

# ------------------------------
# RIGHT PANEL — VAF VIOLINS (scaled like YUMC)
# ------------------------------
ygrid = np.linspace(0, 1, 200)
max_count = max(counts)
min_width, max_width = 0.15, 0.35  # violin width range

for i, (vals, c) in enumerate(zip(vaf_data, callers)):
    if len(vals) < 5:
        continue
    kde = gaussian_kde(vals, bw_method=0.05)
    dens = kde(ygrid)
    dens /= dens.max()  # normalize density shape
    # √ scaling for visual comparability
    width_scale = min_width + (max_width - min_width) * (len(vals) / max_count) ** 0.5

    axR.fill_betweenx(
        ygrid,
        i - dens * width_scale,
        i + dens * width_scale,
        facecolor=colors[c],
        alpha=0.55,
        edgecolor="black",
        linewidth=0.4,
    )

# ------------------------------
# AXIS / LAYOUT
# ------------------------------
axR.axhline(VAF_THRESHOLD, color="red", linestyle="--", linewidth=2.0)
axR.set_ylim(0, 1)
axR.set_xlim(-0.6, len(callers) - 0.4)
axR.set_xticks(positions)
axR.set_xticklabels(callers, rotation=22, ha="right", fontsize=XFONT)
axR.set_ylabel("FP Variant Allele Fraction", fontsize=FONT_SIZE)
axR.set_title("HG002: FP VAF distribution", fontsize=FONT_SIZE + 1)
axR.grid(axis="y", linestyle="--", alpha=0.4)
axR.tick_params(axis='both', which='major', labelsize=FONT_SIZE - 1)

fig.tight_layout()
fig.savefig("HG002_FP_counts_log_scaledViolin_YUMCstyle.png", dpi=400)
print("✅ Saved HG002_FP_counts_log_scaledViolin_YUMCstyle.png")
