import pandas as pd
import matplotlib.pyplot as plt
import gzip
from upsetplot import UpSet, from_indicators
import sys

plt.style.use("seaborn-v0_8-muted")  # Clean blue-ish aesthetic

vcf_path = sys.argv[1]

try:
    # Extract sample names from header
    with gzip.open(vcf_path, 'rt') as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break

    # Load VCF into DataFrame with samples from header
    with gzip.open(vcf_path, 'rt') as f:
        df = pd.read_csv(f, comment='#', sep='\t', header=None)
        df.columns = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + samples

    # Define sample groupings
    bulk_samples = samples[:4]
    sc_samples = samples[4:-4]
    bulk_germline_samples = samples[-4:]

    # Map final sample names for clarity
    sample_name_mapping = {
        **{bulk_samples[i]: f"bulk_{i}" for i in range(len(bulk_samples))},
        **{bulk_germline_samples[i]: f"bulk_germline_{i}" for i in range(len(bulk_germline_samples))}
    }
    df = df.rename(columns=sample_name_mapping)

    # Filter for FGT or NML variants
    df_filtered = df[df["INFO"].str.contains("FGT|NML", na=False)].copy()

    # Function to extract GT field
    def extract_gt(value):
        if pd.isna(value) or not isinstance(value, str):
            return "./."
        gt = value.split(':')[0]
        if "/" in gt or "|" in gt:
            alleles = gt.replace("|", "/").split("/")
            if len(alleles) == 2 and all(a in ["0", "1", "2", "3", "."] or a.isdigit() for a in alleles):
                return gt
        elif gt == "./.":
            return gt
        return "./."

    # Function to classify genotype
    def classify_gt(gt):
        if gt == "./." or pd.isna(gt):
            return "Uncalled"
        gt = gt.replace("|", "/")
        alleles = gt.split("/")
        if len(alleles) != 2:
            return "Uncalled"
        try:
            a1 = int(alleles[0]) if alleles[0] != "." else None
            a2 = int(alleles[1]) if alleles[1] != "." else None
            if a1 is None or a2 is None:
                return "Uncalled"
            if a1 == 0 and a2 == 0:
                return "Ref/Ref"
            elif 0 in (a1, a2):
                return "Ref/Alt"
            elif a1 > 0 and a2 > 0:
                return "Alt/Alt"
            else:
                return "Uncalled"
        except ValueError:
            return "Uncalled"

    # Process genotypes
    all_samples = list(sample_name_mapping.values()) + sc_samples
    df_filtered[all_samples] = df_filtered[all_samples].apply(lambda x: x.map(extract_gt))
    df_filtered[all_samples] = df_filtered[all_samples].apply(lambda x: x.map(classify_gt))
    df_filtered = df_filtered[(df_filtered[all_samples] != "Uncalled").any(axis=1)]
    # Membership matrix for UpSet
    membership = pd.DataFrame(index=df_filtered.index)

    # Category: bulk_mosaic (any of first 4)
    bulk_cols = [sample_name_mapping[s] for s in bulk_samples]
    membership["bulk_mosaic"] = (df_filtered[bulk_cols] != "Uncalled").any(axis=1)

    # Category: bulk_germline (any of last 4)
    bulk_germline_cols = [sample_name_mapping[s] for s in bulk_germline_samples]
    membership["bulk_germline"] = (df_filtered[bulk_germline_cols] != "Uncalled").any(axis=1)

    # Category: Combined SC
    membership["Combined SC"] = (df_filtered[sc_samples] != "Uncalled").any(axis=1)

    print("Number of variants called in each category (all chromosomes):")
    print(membership.sum())

    # Add chromosome classification
    df_filtered["CHROM_TYPE"] = df_filtered["#CHROM"].apply(
        lambda x: "chrX" if x in ["X", "chrX"]
        else "chrY" if x in ["Y", "chrY"]
        else "autosome"
    )

    # Create separate UpSet plots for autosomes, chrX, and chrY
    for chrom_type, group_df in df_filtered.groupby("CHROM_TYPE"):
        membership_sub = membership.loc[group_df.index]

        upset_data = from_indicators(membership_sub, data=membership_sub)

        fig = plt.figure(figsize=(12, 8))
        upset_plot = UpSet(
            upset_data,
            subset_size='count',
            show_counts=True,
            sort_categories_by=None,
            facecolor='steelblue',
            shading_color='lightgray'
        )
        upset_plot.plot(fig=fig)

        plt.suptitle(
            f"MSA1 small variant overlap ({chrom_type})",
            y=1.02,
            fontsize=12
        )
        filename_suffix = "bulk_mosaic_vs_germline_vs_sc"
        plt.savefig(f"upset_plot_{filename_suffix}_{chrom_type}.png", dpi=600, bbox_inches="tight")
        plt.close()

except Exception as e:
    print(f"An error occurred: {e}")
