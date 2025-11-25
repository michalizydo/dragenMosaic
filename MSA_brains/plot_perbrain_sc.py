import pandas as pd
import matplotlib.pyplot as plt
import gzip
from matplotlib.colors import ListedColormap
import sys

bulkname = sys.argv[1]
vcf_path = sys.argv[2]

def classify_chromosome(chrom):
    """Classify chromosome as autosome, chrX, or chrY"""
    chrom = str(chrom).lower()
    if 'x' in chrom:
        return 'chrX'
    elif 'y' in chrom:
        return 'chrY'
    else:
        return 'autosome'

def process_vcf(df_filtered, chrom_type, bulkname):
    """Process and plot data for a specific chromosome type"""
    # Get single-cell columns (excluding bulk columns)
    sc_columns = [col for col in sample_cols if col.startswith("SC")]
    
    # Calculate private and confirmed variants
    private_cwm, confirmed_cwm, confirmed_by_sc_cwm = calculate_private_and_confirmed(
        df_filtered, "CWM", sc_columns
    )
    
    # Calculate single-cell counts
    sc_counts_cwm = calculate_sc_counts(confirmed_by_sc_cwm, sc_columns)
    
    # Plot with chromosome-specific title and filename
    title = f"{bulkname} ({chrom_type}): Private, Confirmed, and SC Variants by Genotype"
    filename = f"{bulkname}_private_confirmed_sc_stacked_table_{chrom_type}.png"
    
    plot_stacked_genotypes_with_table(
        private_cwm, confirmed_cwm, sc_counts_cwm, 
        title, filename, bulkname
    )
    
    # Print statistics
    print(f"\nStatistics for {chrom_type}:")
    print(f"Private variants: {private_cwm.sum()}")
    print(f"Confirmed variants: {confirmed_cwm.sum()}")
    print(f"Total variants: {len(df_filtered)}")

try:
    # Extract sample names from header
    with gzip.open(vcf_path, 'rt') as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break

    # Load VCF into DataFrame
    with gzip.open(vcf_path, 'rt') as f:
        df = pd.read_csv(f, comment='#', sep='\t', header=None)
        df.columns = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + samples

    # Rename columns
    sample_name_mapping = {samples[0]: "CWM"}  # First sample is bulk
    sample_name_mapping.update({samples[i]: f"SC{i}" for i in range(1, len(samples))})
    df = df.rename(columns=sample_name_mapping)
    sample_cols = list(sample_name_mapping.values())

    # Filter for FGT or NML variants
    df_filtered = df[df["INFO"].str.contains("FGT|NML", na=False)].copy()

    # Add chromosome classification
    df_filtered['CHROM_TYPE'] = df_filtered['#CHROM'].apply(classify_chromosome)

    # Genotype processing functions
    def extract_gt(value):
        if pd.isna(value) or not isinstance(value, str):
            return "./."
        gt = value.split(':')[0]
        if not (gt in ["0/0", "0/1", "1/0", "1/1", "./."] or gt.replace("|", "/") in ["0/0", "0/1", "1/0", "1/1", "./."]):
            return "./."
        return gt

    def classify_gt(gt):
        if gt == "./." or pd.isna(gt):
            return "Uncalled"
        gt = gt.replace("|", "/")
        alleles = gt.split("/")
        if len(alleles) != 2:
            return "Uncalled"
        a1, a2 = alleles
        try:
            a1_num = int(a1) if a1 != "." else None
            a2_num = int(a2) if a2 != "." else None
            if a1_num is None or a2_num is None:
                return "Uncalled"
            if a1_num == 0 and a2_num == 0:
                return "Ref/Ref"
            elif (a1_num == 0 and a2_num > 0) or (a1_num > 0 and a2_num == 0):
                return "Ref/Alt"
            elif a1_num > 0 and a2_num > 0:
                return "Alt/Alt"
            else:
                return "Uncalled"
        except ValueError:
            return "Uncalled"

    # Process genotype data
    df[sample_cols] = df[sample_cols].apply(lambda x: x.map(extract_gt))
    df_filtered[sample_cols] = df_filtered[sample_cols].apply(lambda x: x.map(extract_gt))
    df[sample_cols] = df[sample_cols].apply(lambda x: x.map(classify_gt))
    df_filtered[sample_cols] = df_filtered[sample_cols].apply(lambda x: x.map(classify_gt))

    # Analysis functions
    def calculate_private_and_confirmed(df, bulk_col, sc_columns):
        private_to_bulk = df[(df[bulk_col] != "Uncalled") & (df[sc_columns] == "Uncalled").all(axis=1)]
        private_counts = private_to_bulk[bulk_col].value_counts().reindex(["Ref/Ref", "Ref/Alt", "Alt/Alt"], fill_value=0)

        confirmed_by_sc = df[(df[bulk_col] != "Uncalled") & (df[sc_columns] != "Uncalled").any(axis=1)]
        confirmed_counts = confirmed_by_sc[bulk_col].value_counts().reindex(["Ref/Ref", "Ref/Alt", "Alt/Alt"], fill_value=0)

        return private_counts, confirmed_counts, confirmed_by_sc

    def calculate_sc_counts(confirmed_by_sc, sc_columns):
        sc_counts = {}
        for sc_col in sc_columns:
            sc_counts[sc_col] = confirmed_by_sc[confirmed_by_sc[sc_col] != "Uncalled"][sc_col].value_counts().reindex(["Ref/Ref", "Ref/Alt", "Alt/Alt"], fill_value=0)
        return pd.DataFrame(sc_counts)

    def plot_stacked_genotypes_with_table(private_counts, confirmed_counts, sc_counts, title, filename, bulkname):
        colors = [
            [0.267, 0.004, 0.329, 1.0],  # Purple for Ref/Ref
            [1.0, 0.5, 0.0, 1.0],        # Orange for Ref/Alt
            [0.0, 1.0, 0.0, 1.0]         # Green for Alt/Alt
        ]
        custom_cmap = ListedColormap(colors)

        combined_data = pd.concat([
            private_counts.rename("Private to Bulk"),
            confirmed_counts.rename("Confirmed by SC"),
            sc_counts
        ], axis=1)

        fig, (ax1, ax2) = plt.subplots(1, 2, gridspec_kw={'width_ratios': [3, 1.5]}, figsize=(20, 8))
        combined_data.T.plot(kind="bar", stacked=True, colormap=custom_cmap, ax=ax1)
        ax1.set_ylabel("Variant Count")
        ax1.set_title(title)
        ax1.set_xticklabels(combined_data.columns, rotation=45, ha='right')
        ax1.legend(title="Genotype", bbox_to_anchor=(1.0, 1), loc='upper left')

        table_data = combined_data.T.values
        row_labels = combined_data.columns
        col_labels = combined_data.index
        table = ax2.table(cellText=table_data,
                         rowLabels=row_labels,
                         colLabels=col_labels,
                         loc='center',
                         cellLoc='center')
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        table.scale(1, 1.5)
        ax2.axis('off')

        plt.subplots_adjust(wspace=0.5, right=0.85)
        plt.savefig(filename, dpi=600, bbox_inches="tight")
        plt.close()

    # Process each chromosome type separately
    for chrom_type in ['autosome', 'chrX', 'chrY']:
        chrom_df = df_filtered[df_filtered['CHROM_TYPE'] == chrom_type]
        if len(chrom_df) > 0:
            process_vcf(chrom_df, chrom_type, bulkname)
        else:
            print(f"\nNo variants found for {chrom_type}")

except Exception as e:
    print(f"\nAn error occurred: {e}")
finally:
    print("\nAnalysis complete")