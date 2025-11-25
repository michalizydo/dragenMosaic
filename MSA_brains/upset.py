import pandas as pd
import matplotlib.pyplot as plt
import gzip
from upsetplot import UpSet, from_indicators

plt.style.use("seaborn-v0_8-muted")  # Clean blue-ish aesthetic

vcf_path = "All.MSA2.germlineAF.SC.merged.filtered.vcf.gz"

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

    # Define sample groupings - first 4 are bulk, rest are SC
    bulk_samples = samples[:4]
    sc_samples = samples[4:]  # Everything after first 4 is SC

    # Create simplified naming
    sample_name_mapping = {
        **{bulk_samples[i]: f"bulk_{i+1}" for i in range(len(bulk_samples))},
        **{sc_samples[i]: f"SC_{i+1}" for i in range(len(sc_samples))}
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
        elif gt == "1":
            return "1/1"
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

    # Process genotypes for all samples
    all_samples = list(sample_name_mapping.values())
    df_filtered[all_samples] = df_filtered[all_samples].apply(lambda x: x.map(extract_gt))
    df_filtered[all_samples] = df_filtered[all_samples].apply(lambda x: x.map(classify_gt))

    # Membership matrix for UpSet
    membership = pd.DataFrame(index=df_filtered.index)

    # Category: bulk (any of first 4)
    bulk_cols = [sample_name_mapping[s] for s in bulk_samples]
    membership["bulk"] = (df_filtered[bulk_cols] != "Uncalled").any(axis=1)

    # Category: Combined SC
    sc_cols = [sample_name_mapping[s] for s in sc_samples]
    membership["SC"] = (df_filtered[sc_cols] != "Uncalled").any(axis=1)

    print("\nNumber of variants called in each category:")
    print(membership.sum())

    # Add chromosome classification
    df_filtered["CHROM_TYPE"] = df_filtered["#CHROM"].apply(
        lambda x: "chrX" if str(x).replace("chr", "") == "X"
        else "chrY" if str(x).replace("chr", "") == "Y"
        else "autosome"
    )

    # Create separate UpSet plots for autosomes, chrX, and chrY
    for chrom_type, group_df in df_filtered.groupby("CHROM_TYPE"):
        membership_sub = membership.loc[group_df.index]
        
        # Skip if no variants for this chromosome type
        if len(membership_sub) == 0:
            print(f"\nNo variants found for {chrom_type}")
            continue
            
        upset_data = from_indicators(membership_sub, data=membership_sub)

        fig = plt.figure(figsize=(10, 6))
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
            f"Variant Overlap: Bulk vs Single Cells ({chrom_type})",
            y=1.02,
            fontsize=12
        )
        
        plt.savefig(
            f"upset_bulk_vs_sc_{chrom_type}.png", 
            dpi=600, 
            bbox_inches="tight"
        )
        plt.close()
        print(f"\nCreated upset plot for {chrom_type} with {len(group_df)} variants")

except Exception as e:
    print(f"\nAn error occurred: {str(e)}")
finally:
    print("\nAnalysis complete")