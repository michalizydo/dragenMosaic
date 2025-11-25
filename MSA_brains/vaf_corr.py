import pandas as pd
import matplotlib.pyplot as plt
import gzip
import numpy as np
import seaborn as sns
import warnings
from scipy.stats import spearmanr

warnings.filterwarnings("ignore", category=FutureWarning)
plt.style.use("seaborn-v0_8-muted")

# ---------- Helper Functions ----------

def parse_gt(sample_field: str) -> str:
    if not isinstance(sample_field, str) or sample_field == "":
        return "./."
    gt = sample_field.split(":", 1)[0]
    if gt in (".", "./.", ".|."):
        return "./."
    gt = gt.replace("|", "/")
    parts = gt.split("/")
    if len(parts) != 2:
        return "./."
    a, b = parts
    if (a == "." or b == "."):
        return "./."
    return f"{a}/{b}"

def is_called(gt: str) -> bool:
    return isinstance(gt, str) and gt not in ("./.", ".")

def extract_af_from_sample(sample_field: str, fmt: str) -> float:
    if not isinstance(sample_field, str) or not isinstance(fmt, str):
        return np.nan
    fields = fmt.split(":")
    if "AF" not in fields:
        return np.nan
    try:
        af_idx = fields.index("AF")
        vals = sample_field.split(":")
        if af_idx >= len(vals):
            return np.nan
        af_part = vals[af_idx]
        toks = [t for t in af_part.split(",") if t.replace(".", "", 1).isdigit()]
        if not toks:
            return np.nan
        nums = [float(t) for t in toks]
        return min(nums)
    except Exception:
        return np.nan


# ---------- Brain-specific analysis ----------

def analyze_brain(vcf_path, label, bulk_n, germline_n):
    print(f"\n🧠 Processing {label}: {vcf_path}")

    # Extract sample names
    with gzip.open(vcf_path, 'rt') as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break

    # Load VCF
    with gzip.open(vcf_path, 'rt') as f:
        df = pd.read_csv(f, comment='#', sep='\t', header=None, low_memory=False)
        df.columns = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL',
                      'FILTER', 'INFO', 'FORMAT'] + samples

    # Sample groupings
    bulk_samples = samples[:bulk_n]
    sc_samples = samples[bulk_n:-germline_n]
    bulk_germline_samples = samples[-germline_n:]

    sample_name_mapping = {
        **{bulk_samples[i]: f"bulk_{i}" for i in range(len(bulk_samples))},
        **{bulk_germline_samples[i]: f"bulk_germline_{i}" for i in range(len(bulk_germline_samples))}
    }
    df = df.rename(columns=sample_name_mapping)

    # Filter variants of interest
    df_filtered = df[df["INFO"].str.contains("FGT|NML", na=False)].copy()

    # Extract AF values
    for b in bulk_samples:
        col = sample_name_mapping[b]
        df_filtered[f"{col}_AF"] = df_filtered.apply(
            lambda row: extract_af_from_sample(row[col], row["FORMAT"]), axis=1
        )

    bulk_af_cols = [f"{sample_name_mapping[b]}_AF" for b in bulk_samples]
    df_filtered["MAX_BULK_AF"] = df_filtered[bulk_af_cols].max(axis=1, skipna=True)

    # AF bins
    bins = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.1, 1.0]
    labels = ["≤0.01", "0.01–0.02", "0.02–0.03", "0.03–0.04",
              "0.04–0.05", "0.05–0.1", ">0.1"]
    df_filtered["AF_BIN"] = pd.cut(
        df_filtered["MAX_BULK_AF"].clip(0, 1),
        bins=bins, labels=labels, include_lowest=True
    )

    # Chrom type
    df_filtered["CHROM_TYPE"] = df_filtered["#CHROM"].apply(
        lambda x: "chrX" if x in ["X", "chrX"]
        else "chrY" if x in ["Y", "chrY"]
        else "autosome"
    )

    # Genotype matrix
    bulk_cols = [sample_name_mapping[b] for b in bulk_samples]
    bulk_germline_cols = [sample_name_mapping[b] for b in bulk_germline_samples]
    all_membership_cols = bulk_cols + bulk_germline_cols + sc_samples
    gt_frame = df_filtered[all_membership_cols].applymap(parse_gt)
    called_frame = gt_frame.applymap(is_called)

    membership = pd.DataFrame(index=df_filtered.index)
    membership["bulk_mosaic"]   = called_frame[bulk_cols].any(axis=1)
    membership["bulk_germline"] = called_frame[bulk_germline_cols].any(axis=1)
    membership["Combined SC"]   = called_frame[sc_samples].any(axis=1)

    print("Variant category counts:")
    print(membership.sum())

    # SC confirmation summary
    confirmed_mask = membership["Combined SC"]
    df_confirmed = df_filtered.loc[confirmed_mask].dropna(subset=["AF_BIN"]).copy()
    df_confirmed["AF_BIN"] = df_confirmed["AF_BIN"].astype(str)

    summary = (
        df_confirmed.groupby(["CHROM_TYPE", "AF_BIN"])
        .size()
        .reset_index(name="Confirmed_Variants")
    )

    # Fill missing bins
    all_bins = [str(l) for l in df_filtered["AF_BIN"].cat.categories]
    chrom_types = df_filtered["CHROM_TYPE"].unique()
    full_index = pd.MultiIndex.from_product(
        [chrom_types, all_bins], names=["CHROM_TYPE", "AF_BIN"]
    )
    summary = summary.set_index(["CHROM_TYPE", "AF_BIN"]).reindex(full_index, fill_value=0).reset_index()

    summary["BRAIN"] = label
    df_filtered["BRAIN"] = label
    membership["BRAIN"] = label
    return df_filtered, membership, summary


# ---------- Process both brains ----------
vcfs = {
    "MSA1": {"path": "All.MSA1.mosaicAF.SC.merged.filtered.vcf.gz", "bulk_n": 2, "germline_n": 2},
    "MSA2": {"path": "All.MSA2.mosaicAF.SC.merged.filtered.vcf.gz", "bulk_n": 4, "germline_n": 2}
}

results = [analyze_brain(v["path"], name, v["bulk_n"], v["germline_n"]) for name, v in vcfs.items()]
summaries = [r[2] for r in results]

# ---------- Combine summaries ----------
combined_summary = pd.concat(summaries, ignore_index=True)
combined_summary = combined_summary.groupby(["CHROM_TYPE", "AF_BIN"], as_index=False)["Confirmed_Variants"].sum()

# ---------- Plot combined ----------
def sort_key(label):
    if label.startswith("≤"): return 0
    if label.startswith(">"): return 999
    nums = [float(s) for s in label.replace("–", "-").split("-") if s.replace(".", "", 1).isdigit()]
    return nums[0] if nums else 0

af_order = sorted(combined_summary["AF_BIN"].unique(), key=sort_key)
combined_summary["AF_BIN"] = pd.Categorical(combined_summary["AF_BIN"], categories=af_order, ordered=True)

plt.figure(figsize=(8, 5))
sns.barplot(
    data=combined_summary, x="AF_BIN", y="Confirmed_Variants",
    hue="CHROM_TYPE", order=af_order
)
plt.xlabel("Bulk AF bin")
plt.ylabel("Confirmed variants (MSA1 + MSA2)")
plt.title("Combined Confirmed Single-Cell Variants per AF Bin")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.savefig("combined_confirmed_SC_vs_AFbin.png", dpi=400)
plt.close()
print("✅ Saved combined_confirmed_SC_vs_AFbin.png")

# ---------- Fine-grained correlation (combined ≤0.15) ----------
df_all = pd.concat([r[0] for r in results])
membership_all = pd.concat([r[1] for r in results])

confirmed_mask_all = membership_all["Combined SC"]
df_conf_all = df_all.loc[confirmed_mask_all].dropna(subset=["MAX_BULK_AF"])
df_conf_all = df_conf_all[(df_conf_all["MAX_BULK_AF"] > 0) & (df_conf_all["MAX_BULK_AF"] <= 0.15)]

df_conf_all["AF_BIN_FINE"] = (df_conf_all["MAX_BULK_AF"] // 0.005) * 0.005
fine_summary = df_conf_all.groupby("AF_BIN_FINE").size().reset_index(name="Confirmed_Variants")

rho, pval = spearmanr(fine_summary["AF_BIN_FINE"], fine_summary["Confirmed_Variants"], nan_policy="omit")
print(f"\nFine-scale Spearman correlation (combined AF≤0.15): ρ = {rho:.3f}, p = {pval:.3e}")
# --- Debug: inspect variants in first (0.0) AF bin ---
zero_bin_variants = df_conf_all[df_conf_all["AF_BIN_FINE"] == 0.0].copy()
print(f"\n🧩 Found {len(zero_bin_variants)} variants in the 0.0 AF bin (≤0.005 range):")

if not zero_bin_variants.empty:
    # Show first few for manual inspection
    print(zero_bin_variants[["#CHROM", "POS", "REF", "ALT", "MAX_BULK_AF"]].head(20).to_string(index=False))
    print("\nExample FORMAT + sample AF values:")
    af_cols = [c for c in zero_bin_variants.columns if c.endswith("_AF")]
    fmt_cols = ["FORMAT"] + af_cols[:3]  # show a few for brevity
    print(zero_bin_variants[fmt_cols].head(5).to_string(index=False))
else:
    print("No variants found in the 0.0 AF bin.")

plt.figure(figsize=(7, 5))
sns.scatterplot(x="AF_BIN_FINE", y="Confirmed_Variants", data=fine_summary, s=40)
sns.lineplot(x="AF_BIN_FINE", y="Confirmed_Variants", data=fine_summary, color="steelblue")
plt.xlabel("Bulk AF (0.005-step bins, ≤0.15)")
plt.ylabel("Confirmed variants (Combined MSA1+MSA2)")
plt.title(f"Fine-Scale AF Correlation (ρ={rho:.3f}, p={pval:.1e})")
plt.tight_layout()
plt.savefig("combined_confirmed_SC_vs_AF_fine.png", dpi=400)
plt.close()
print("✅ Saved combined_confirmed_SC_vs_AF_fine.png")
