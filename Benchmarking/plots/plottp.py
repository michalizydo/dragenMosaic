#!/usr/bin/env python3
import re
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ------------------------------
# Config
# ------------------------------
FONT_SIZE = 17
XFONT = 16
colors = {
    "DRAGEN HS 500x": "#ffe6cc",    # lighter tone for HS
    "DRAGEN 500x": "#ffcc99",
    "DRAGEN": "#f1b16d",
    "MosaicForecast": "#b5dca9",
    "DeepSomatic 500x": "#d62728",
    "DeepSomatic": "#ff6666",
    "DeepMosaic": "#5c509d"
}

summary_files = {
    "DRAGEN HS 500x": "hg002_dragen_500_hs/HG002_500HS_rtg/summary.txt",   # << NEW
    "DRAGEN 500x": "hg002_dragen_500/summary.txt",
    "DRAGEN": "HG002_DRAGEN_all/summary.txt",
    "MosaicForecast": "hg002_MF/summary.txt",
    "DeepSomatic 500x": "HG002_realing/summary.txt",
    "DeepSomatic": "hg002_80_DS_rtg/summary.txt",
    "DeepMosaic": "hg002_DM/summary.txt"
}


# ------------------------------
# Parser
# ------------------------------
def parse_summary_file(path):
    """Extract TP and FN robustly from summary.txt (handles DeepMosaic + standard formats)."""
    if not Path(path).exists():
        raise FileNotFoundError(path)
    header = None
    tp, fn = None, None
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("-")]
    for line in lines:
        if "True-pos" in line:  # header
            header = re.split(r"\s+", line)
            continue
        if line.startswith("None") and header:
            parts = re.split(r"\s+", line)
            if "True-pos-call" in header:
                tp_idx = header.index("True-pos-call")
            elif "True-pos" in header:
                tp_idx = header.index("True-pos")
            else:
                raise ValueError(f"Can't find TP column in {path}")
            fn_idx = header.index("False-neg") if "False-neg" in header else None

            def safe_int(x):
                try:
                    return int(float(x))
                except Exception:
                    return 0

            tp = safe_int(parts[tp_idx]) if tp_idx < len(parts) else 0
            fn = safe_int(parts[fn_idx]) if fn_idx is not None and fn_idx < len(parts) else 0
            break
    if tp is None:
        raise ValueError(f"No valid 'None' row found in {path}")
    return int(tp), int(fn)

# ------------------------------
# Collect data
# ------------------------------
tp_counts = {}
for caller, path in summary_files.items():
    try:
        tp, _ = parse_summary_file(path)
        tp_counts[caller] = tp
        print(f"{caller:<18}: TP={tp:,}")
    except Exception as e:
        print(f"{caller:<18}: ERROR - {e}")
        tp_counts[caller] = 0

# ------------------------------
# Desired fixed order for plotting
# ------------------------------
plot_order = [
    "DRAGEN HS 500x",
    "DRAGEN 500x",
    "DRAGEN",
    "MosaicForecast",
    "DeepSomatic 500x",
    "DeepSomatic",
    "DeepMosaic"
]
callers = [c for c in plot_order if c in tp_counts]
counts = [tp_counts[c] for c in callers]

# ------------------------------
# Plot (vertical, large fonts)
# ------------------------------
fig, ax = plt.subplots(figsize=(7.5, 5.5))
positions = np.arange(len(callers))
bar_width = 0.55

ax.bar(positions, counts, width=bar_width,
       color=[colors[c] for c in callers],
       edgecolor="black", linewidth=0.8)

ax.set_xticks(positions)
ax.set_xticklabels(callers, rotation=20, ha="right", fontsize=XFONT)
ax.set_ylabel("True Positives", fontsize=FONT_SIZE + 1)
ax.set_title("HG002: True Positive Variants", fontsize=FONT_SIZE + 3)
ax.grid(axis="y", linestyle="--", alpha=0.5)
ax.tick_params(axis='both', which='major', labelsize=FONT_SIZE)

fig.tight_layout()
fig.savefig("HG002_TP_counts_vertical_largeFonts.png", dpi=400)
print("✅ Saved HG002_TP_counts_vertical_largeFonts.png")
# plt.show()
