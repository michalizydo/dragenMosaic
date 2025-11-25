#!/usr/bin/env python3
import sys, gzip, argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import gaussian_kde

def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")

def parse_vaf(fmt_str, sample_field):
    parts = fmt_str.split(":")
    vals = sample_field.split(":")
    try:
        if "AF" in parts:
            af_raw = vals[parts.index("AF")]
            afs = [float(x) for x in af_raw.split(",") if x not in ("", ".")]
            return max(afs) if afs else None
        ad_i = parts.index("AD") if "AD" in parts else None
        dp_i = parts.index("DP") if "DP" in parts else None
        if ad_i is not None and dp_i is not None:
            ad = vals[ad_i].split(",")
            dp = float(vals[dp_i]) if vals[dp_i] not in ("", ".") else 0.0
            if dp <= 0:
                return None
            alt_count = max([float(x) for x in ad[1:]] or [0.0]) if len(ad) > 1 else 0.0
            return alt_count / dp
    except Exception:
        return None
    return None

def parse_gt(gt_field):
    gt = gt_field.split(":")[0]
    if gt in ("./.", ".", ""):
        return None
    alleles = gt.replace("|", "/").split("/")
    alt = any(a.isdigit() and int(a) > 0 for a in alleles)
    ref = all(a.isdigit() and int(a) == 0 for a in alleles)
    return "alt" if alt else "ref"

def collect_variants(vcf_path, n_bulk=2, ignore_last=0, max_bulk_vaf=None):
    rows = []
    with open_any(vcf_path) as f:
        for line in f:
            if line.startswith("#CHROM"):
                hdr = line.strip().split("\t")[9:]
                if ignore_last > 0:
                    hdr = hdr[:-ignore_last]
                samples = hdr
                continue
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 10:
                continue
            chrom, pos, vid, ref, alt, qual, flt, info, fmt = parts[:9]
            sample_fields = parts[9:]
            if ignore_last > 0:
                sample_fields = sample_fields[:-ignore_last]

            bulk_fields = sample_fields[:n_bulk]
            sc_fields = sample_fields[n_bulk:]

            vafs = [parse_vaf(fmt, s) for s in bulk_fields]
            valid = [v for v in vafs if v is not None and v > 0]
            if not valid:
                continue
            if max_bulk_vaf:
                below = [v for v in valid if v <= max_bulk_vaf]
                if not below:
                    continue
                bulk_vaf = max(below)
            else:
                bulk_vaf = max(valid)

            sc_gts = [parse_gt(s) for s in sc_fields]
            cov = sum(v is not None for v in sc_gts)
            altc = sum(v == "alt" for v in sc_gts)
            if cov == 0:
                continue
            frac = altc / cov

            rows.append({
                "chrom": chrom,
                "pos": int(pos),
                "bulk_vaf": bulk_vaf,
                "sc_frac_alt": frac,
                "cov": cov,
                "altc": altc
            })
    return pd.DataFrame(rows)

def summarize_peak(df, x_range, y_range):
    sub = df[(df["sc_frac_alt"] >= x_range[0]) & (df["sc_frac_alt"] <= x_range[1]) &
             (df["bulk_vaf"] >= y_range[0]) & (df["bulk_vaf"] <= y_range[1])]
    if sub.empty:
        return None
    return {
        "variants": len(sub),
        "mean_cov": sub["cov"].mean(),
        "median_cov": sub["cov"].median(),
        "mean_altc": sub["altc"].mean(),
        "median_altc": sub["altc"].median(),
        "mean_frac": sub["sc_frac_alt"].mean()
    }

def plot_combined(df, max_bulk_vaf, png_out=None):
    plt.figure(figsize=(8,7))
    df_sc = df[df["sc_frac_alt"] > 0]
    df_bulk_only = df[df["sc_frac_alt"] == 0]

    # KDE density
    sns.kdeplot(
        x=df_sc["sc_frac_alt"], y=df_sc["bulk_vaf"],
        fill=True, cmap="Oranges", bw_adjust=0.8,
        levels=100, thresh=0.05, alpha=0.8
    )

    x = df_sc["sc_frac_alt"].values
    y = df_sc["bulk_vaf"].values
    kde = gaussian_kde(np.vstack([x, y]))
    xi, yi = np.mgrid[0:1:200j, 0:(max_bulk_vaf if max_bulk_vaf else max(y)+0.01):200j]
    zi = kde(np.vstack([xi.flatten(), yi.flatten()]))
    zi2d = zi.reshape(xi.shape)

    # target peaks ~0.3, 0.5, 1.0
    approx_fracs = [0.3, 0.5, 1.0]
    reported = []

    for target in approx_fracs:
        row_idx = np.argmin(np.abs(xi[:,0]-target))
        col_idx = np.argmax(zi2d[row_idx,:])  # pick max density along that row
        reported.append((xi[row_idx, col_idx], yi[row_idx, col_idx], zi2d[row_idx, col_idx]))

    print("\n📊 Density peaks with true SC stats:")
    for i,(fx, fy, dens) in enumerate(reported,1):
        print(f" {i}. sc_frac≈{fx:.2f}, bulk_vaf≈{fy:.3f}, density={dens:.4f}")
        region = summarize_peak(df_sc,
                                (fx-0.05, fx+0.05),
                                (fy-0.01, fy+0.01))
        if region:
            print(f"    variants={region['variants']}, mean_cov={region['mean_cov']:.1f}, "
                  f"median_cov={region['median_cov']:.1f}, "
                  f"mean_altc={region['mean_altc']:.1f}, median_altc={region['median_altc']:.1f}, "
                  f"mean_sc_frac={region['mean_frac']:.2f}")
        else:
            print("    (no variants found in this region)")

    # overlay points
    plt.scatter(df_bulk_only["sc_frac_alt"], df_bulk_only["bulk_vaf"],
                s=6, color="black", alpha=0.25, linewidths=0)
    plt.scatter(df_sc["sc_frac_alt"], df_sc["bulk_vaf"],
                s=6, color="black", alpha=0.25, linewidths=0)
    plt.xlabel("Fraction of single-cells with variant \n(of those covering locus)", fontsize=16, weight="bold")
    plt.ylabel("Bulk VAF", fontsize=16, weight="bold")
    plt.title("Mosaic variants in bulk vs single-cells", fontsize=18, weight="bold")
    plt.xlim(-0.02, 1.02)
    plt.ylim(0, max_bulk_vaf if max_bulk_vaf else 1)
    plt.tick_params(axis='both', which='major', labelsize=14)  # major ticks
    plt.tick_params(axis='both', which='minor', labelsize=14) 
    plt.tight_layout()
    if png_out:
        plt.savefig(png_out, dpi=300)
        print(f"\n🖼 Saved figure to {png_out}")
    else:
        plt.show()

def main():
    ap = argparse.ArgumentParser(description="Report real single-cell stats around key density peaks.")
    ap.add_argument("vcfs", nargs="+", help="VCF files")
    ap.add_argument("--n-bulks", nargs="+", type=int, required=True)
    ap.add_argument("--ignore-lasts", nargs="+", type=int, default=[0])
    ap.add_argument("--max-bulk-vaf", type=float)
    ap.add_argument("--png-out")
    args = ap.parse_args()

    if len(args.n_bulks) != len(args.vcfs):
        sys.exit("Number of --n-bulks must match VCFs.")
    if len(args.ignore_lasts) == 1:
        args.ignore_lasts = args.ignore_lasts * len(args.vcfs)

    dfs = []
    for vcf, nb, ig in zip(args.vcfs, args.n_bulks, args.ignore_lasts):
        print(f"🔍 Processing {vcf} ...")
        df = collect_variants(vcf, n_bulk=nb, ignore_last=ig, max_bulk_vaf=args.max_bulk_vaf)
        if df.empty:
            print(f"⚠️ No variants found in {vcf}")
            continue
        dfs.append(df)
    if not dfs:
        sys.exit("⚠️ No variants found.")
    combined = pd.concat(dfs, ignore_index=True)
    plot_combined(combined, args.max_bulk_vaf, args.png_out)

if __name__ == "__main__":
    main()
