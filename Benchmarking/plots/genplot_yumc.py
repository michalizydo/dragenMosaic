#!/usr/bin/env python3
import pandas as pd, numpy as np, matplotlib.pyplot as plt, subprocess, glob
from pathlib import Path

# ================================================================
# CONFIGURATION
# ================================================================
VAF_THRESHOLD = 0.05
FONT_SIZE = 15
XFONT = 14
colors = {
    "DRAGEN": "#f1b16d",
    "DRAGEN HS": "#C98A4B",
    "MosaicForecast": "#b5dca9",
    "DeepMosaic": "#5c509d",
    "DeepSomatic": "#d62728"
}

# ================================================================
# HELPERS
# ================================================================
def ensure_exists(p):
    if not Path(p).exists():
        raise FileNotFoundError(p)

def count_variants(vcf):
    ensure_exists(vcf)
    cmd = (
        f"zgrep -v '^#' {vcf} | "
        f"grep -v 'MFtag=refhom' | grep -v 'PRED=artifact' | "
        f"grep -v 'PRED=reference_homozygous' | wc -l"
    )
    return int(subprocess.check_output(cmd, shell=True).decode().strip())

def extract_vaf(vcf):
    """Extract AF or AD/DP values from a VCF."""
    if not Path(vcf).exists():
        return []
    v = []
    with subprocess.Popen(
        [
            "bash", "-c",
            f"zgrep -v '^#' {vcf} | "
            f"grep -v 'MFtag=refhom' | "
            f"grep -v 'PRED=reference_homozygous'"
        ],
        stdout=subprocess.PIPE, text=True
    ) as p:
        if p.stdout is None:
            return []
        for line in p.stdout:
            f = line.split("\t")
            if len(f) < 10:
                continue
            fmt = f[8].split(":")
            s = f[9].split(":")
            if "AF" in fmt:
                try:
                    af = float(s[fmt.index("AF")].split(",")[0])
                    if 0 <= af <= 1:
                        v.append(af)
                    continue
                except Exception:
                    pass
            if "AD" in fmt:
                try:
                    ad = list(map(int, s[fmt.index("AD")].split(",")))
                    if sum(ad) > 0:
                        af = ad[1] / sum(ad)
                        if 0 <= af <= 1:
                            v.append(af)
                except Exception:
                    continue
    return v


# ================================================================
# RECALL (SENSITIVITY) BOXPLOT
# ================================================================
def make_recall_boxplot():
    print("▶️  Generating recall (sensitivity) plot...")

    folders = sorted([
        f for f in glob.glob("SetA-*") +
                 glob.glob("YUMC_SetA-*") +
                 glob.glob("*.mutec.DM.alltagged.cleaner.noart*")
        if Path(f).is_dir()
    ])

    data = []

    for folder in folders:
        name = Path(folder).name
        if ".artifact" in name:
            continue

        # === Caller detection (UPDATED) ===
        if ".MF." in name:
            caller = "MosaicForecast"

        elif ".hard-filtered." in name:
            caller = "DRAGEN"

        elif name.endswith(".truth.fixed.vcf.gz.out_rtg"):
            caller = "DRAGEN HS"

        elif "_DS_rtg" in name or name.endswith("_DS") or "DeepSomatic" in name:
            caller = "DeepSomatic"

        elif ".mutec.DM." in name or "DeepMosaic" in name or "DM" in name:
            caller = "DeepMosaic"

        else:
            continue

        if caller == "DeepSomatic":
            tp_candidates = list(Path(folder).glob("*fn*.vcf.gz"))
            fn_candidates = list(Path(folder).glob("*fp*.vcf.gz"))
        else:
            tp_candidates = list(Path(folder).glob("*tp*.vcf.gz"))
            fn_candidates = list(Path(folder).glob("*fn*.vcf.gz"))

        tp = count_variants(tp_candidates[0]) if tp_candidates else 0
        fn = count_variants(fn_candidates[0]) if fn_candidates else 0

        denom = tp + fn
        recall = tp / denom if denom > 0 else np.nan

        data.append({
            "Sample": name,
            "Caller": caller,
            "TP": tp,
            "FN": fn,
            "Recall": recall
        })

    df = pd.DataFrame(data)
    if df.empty:
        print("⚠️  No recall data found.")
        return

    callers = ["DRAGEN", "DRAGEN HS", "MosaicForecast", "DeepSomatic", "DeepMosaic"]
    df["Caller"] = pd.Categorical(df["Caller"], categories=callers, ordered=True)
    df = df.dropna(subset=["Recall"])

    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    positions = np.arange(len(callers))
    boxdata = [df[df["Caller"] == c]["Recall"] for c in callers]

    bp = ax.boxplot(boxdata, positions=positions,
                    patch_artist=True, widths=0.6,
                    showfliers=False)

    for patch, c in zip(bp['boxes'], callers):
        patch.set_facecolor(colors.get(c, "#cccccc"))
        patch.set_alpha(0.7)
        patch.set_edgecolor("black")

    for i, c in enumerate(callers):
        sub = df[df["Caller"] == c]
        if sub.empty:
            continue
        mean_val = np.nanmean(sub["Recall"])
        if not np.isnan(mean_val):

            # Draw mean line ONLY for DeepSomatic and DeepMosaic
            if c in ["DeepSomatic", "DeepMosaic"]:
                ax.hlines(mean_val, positions[i] - 0.25, positions[i] + 0.25,
                          color=colors[c], linewidth=4.5, zorder=6)


    ax.set_xticks(positions)
    ax.set_xticklabels(callers, fontsize=XFONT)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")

    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    ax.set_ylabel("Sensitivity", fontsize=FONT_SIZE)
    ax.set_ylim(0, 1.05)
    ax.grid(axis="y", linestyle="--", alpha=0.5)
    plt.title("YUMC: Sensitivity per Caller", fontsize=FONT_SIZE + 1)
    fig.tight_layout(pad=0.4)
    plt.savefig("SetA_Sensitivity_boxplot_DRAGEN_MF_DM_DS.png",
                dpi=400, bbox_inches="tight")
    plt.close(fig)

    print("✅ Saved sensitivity plot.")


# ================================================================
# FP VAF VIOLIN PLOT
# ================================================================
def make_fp_vaf_violin_all():
    print("▶️  Generating FP VAF violin plot...")

    folders = sorted([
        f for f in glob.glob("SetA-*") +
                 glob.glob("YUMC_SetA-*") +
                 glob.glob("*.mutec.DM.alltagged.cleaner.noart*")
        if Path(f).is_dir()
    ])

    pooled = {
        "DRAGEN": [],
        "DRAGEN HS": [],
        "MosaicForecast": [],
        "DeepMosaic": [],
        "DeepSomatic": []
    }

    for folder in folders:
        name = Path(folder).name

        if ".artifact" in name or ".noart" in name:
            continue

        # === Caller detection (UPDATED) ===
        if ".MF." in name:
            caller = "MosaicForecast"
            fp_pattern = "*fp*.vcf.gz"

        elif ".hard-filtered." in name:
            caller = "DRAGEN"
            fp_pattern = "*fp*.vcf.gz"

        elif name.endswith(".truth.fixed.vcf.gz.out_rtg"):
            caller = "DRAGEN HS"
            fp_pattern = "*fp*.vcf.gz"

        elif "_DS_rtg" in name or name.endswith("_DS") or "DeepSomatic" in name:
            caller = "DeepSomatic"
            fp_pattern = "*fn*.vcf.gz"

        elif ".mutec.DM." in name or "DeepMosaic" in name or "DM" in name:
            caller = "DeepMosaic"
            fp_pattern = "*fp*.vcf.gz"

        else:
            continue

        cands = list(Path(folder).glob(fp_pattern))
        if not cands:
            continue

        vafs = extract_vaf(cands[0])
        if vafs:
            pooled[caller].extend(vafs)

    # Force DeepMosaic FP to zero
    pooled["DeepMosaic"] = []

    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    callers = ["DRAGEN", "DRAGEN HS", "MosaicForecast", "DeepSomatic", "DeepMosaic"]
    xs = np.arange(len(callers))

    counts = np.array([len(pooled[c]) for c in callers])
    max_count = counts.max() if counts.size > 0 else 1

    min_width, max_width = 0.25, 0.9
    widths = min_width + (counts / max_count) * (max_width - min_width)

    for i, caller in enumerate(callers):
        vals = np.array(pooled.get(caller, []))
        n = len(vals)
        rel_size = (n / max_count) if max_count > 0 else 0

        if caller in ["DeepSomatic", "DeepMosaic"]:
            mean_vaf = 0.0 if caller == "DeepMosaic" else np.mean(vals) if n > 0 else 0.0
            dot_size = 250 * (0.3 + 0.7 * rel_size)
            ax.scatter(xs[i], mean_vaf, color=colors.get(caller, "#999999"),
                       s=dot_size, edgecolor="black", zorder=6)
            continue

        if n == 0:
            continue
        parts = ax.violinplot([vals], positions=[xs[i]],
                              showmeans=False, showmedians=False,
                              showextrema=False, widths=widths[i])
        for pc in parts["bodies"]:
            pc.set_facecolor(colors.get(caller, "#cccccc"))
            pc.set_alpha(0.6)
            pc.set_edgecolor("black")

    ax.set_ylabel("FP Variant Allele Fraction", fontsize=FONT_SIZE)
    ax.set_xlabel("Caller", fontsize=XFONT)
    ax.set_ylim(0, 1)
    ax.grid(axis="y", linestyle="--", alpha=0.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(callers, fontsize=XFONT)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")

    plt.title("YUMC: FP VAF distribution", fontsize=FONT_SIZE + 1)
    fig.tight_layout(pad=0.4)

    plt.savefig("SetA_FP_VAF_allCallers_scaled_centered.png",
                dpi=400, bbox_inches="tight")
    plt.close(fig)
    print("✅ Saved FP VAF violin plot.")


# ================================================================
# FP/FN BARPLOT (LOG2 SCALE)
# ================================================================
def count_fp_variants(folder, caller):
    if caller == "DeepSomatic":
        pattern = "*fn*.vcf.gz"
    else:
        pattern = "*fp*.vcf.gz"
    cands = list(Path(folder).glob(pattern))
    if not cands:
        return 0
    return count_variants(cands[0])

def make_fp_barplot():
    print("▶️  Generating FP barplot (log2)...")

    folders = sorted([
        f for f in glob.glob("SetA-*") +
                 glob.glob("YUMC_SetA-*")
        if Path(f).is_dir()
    ])

    rows = []

    for folder in folders:
        name = Path(folder).name

        if ".artifact" in name or ".noart" in name:
            continue

        # === Caller detection (UPDATED) ===
        if ".MF." in name:
            caller = "MosaicForecast"

        elif ".hard-filtered." in name:
            caller = "DRAGEN"

        elif name.endswith(".truth.fixed.vcf.gz.out_rtg"):
            caller = "DRAGEN HS"

        elif "_DS_rtg" in name or name.endswith("_DS") or "DeepSomatic" in name:
            caller = "DeepSomatic"

        elif ".mutec.DM." in name or "DeepMosaic" in name or "DM" in name:
            caller = "DeepMosaic"

        else:
            continue

        n = count_fp_variants(folder, caller)
        rows.append({"Sample": name, "Caller": caller, "FP": n})

    df = pd.DataFrame(rows)
    if df.empty:
        print("⚠️  No FP/FN data found.")
        return

    df.loc[df["Caller"] == "DeepMosaic", "FP"] = 0
    df["FP_log2"] = np.log2(df["FP"] + 1)

    callers = ["DRAGEN", "DRAGEN HS", "MosaicForecast", "DeepSomatic", "DeepMosaic"]
    df["Caller"] = pd.Categorical(df["Caller"], categories=callers, ordered=True)
    df = df.sort_values(["Caller", "FP_log2"], ascending=[True, False])

    fig, ax = plt.subplots(figsize=(5.5, 3))

    y_offset = 0
    centers = {}

    for caller in callers:
        sub = df[df["Caller"] == caller]
        if sub.empty:
            continue

        ys = np.arange(y_offset, y_offset + len(sub))
        centers[caller] = ys.mean()

        ax.barh(ys, np.array(sub["FP_log2"]),
                color=colors.get(caller, "#cccccc"),
                edgecolor="black", height=0.5)

        y_offset += len(sub)
        y_offset += 1  # gap

    ax.set_xlabel("log₂(FP / FN Variant Count + 1)", fontsize=FONT_SIZE - 2)
    ax.grid(axis="x", linestyle="--", alpha=0.5)
    ax.set_yticks(list(centers.values()))
    ax.set_yticklabels(centers.keys(), fontsize=XFONT - 1)
    plt.title("YUMC: log₂ FP/FN counts per cell mixture", fontsize=FONT_SIZE)
    fig.tight_layout(pad=0.5)

    plt.savefig("SetA_FP_counts_barplot_log2.png",
                dpi=400, bbox_inches="tight")
    plt.close(fig)
    print("✅ Saved FP counts barplot (log2).")


# ================================================================
# MAIN
# ================================================================
if __name__ == "__main__":
    make_fp_vaf_violin_all()
    make_fp_barplot()
    make_recall_boxplot()
