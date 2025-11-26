#!/usr/bin/env python3
import argparse, csv
import pysam

def load_preds(path):
    preds = {}
    with open(path) as fh:
        # read & clean header
        raw = fh.readline().lstrip("#").rstrip("\n")
        hdr = raw.split("\t")
        # locate mandatory columns
        i_chrom = hdr.index("chrom")
        i_pos   = hdr.index("pos")
        i_ref   = hdr.index("ref")
        i_alt   = hdr.index("alt")
        # find prediction column (or default to next-to-last)
        if "prediction" in hdr:
            i_pred = hdr.index("prediction")
        else:
            i_pred = len(hdr) - 2

        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) <= max(i_chrom, i_pos, i_ref, i_alt, i_pred):
                continue
            key = (row[i_chrom], row[i_pos], row[i_ref], row[i_alt])
            preds[key] = row[i_pred]
    return preds

def main():
    p = argparse.ArgumentParser(description="Annotate VCF with PRED from predict.txt")
    p.add_argument("-v", "--vcf",     required=True, help="Input VCF (.vcf or .vcf.gz)")
    p.add_argument("-p", "--predict", required=True, help="chrX_deepmosaic_predict.txt")
    p.add_argument("-o", "--output",  required=True, help="Output VCF (.gz suffix  bgzip)")
    args = p.parse_args()

    preds = load_preds(args.predict)

    # 1) Read original VCF
    invcf = pysam.VariantFile(args.vcf)

    # 2) Inject only the PRED INFO header line
    invcf.header.add_line(
        '##INFO=<ID=PRED,Number=1,Type=String,Description="DeepMosaic classification">'
    )

    # 3) Open output VCF (bgzip if .gz)
    mode = "wz" if args.output.endswith(".gz") else "w"
    outvcf = pysam.VariantFile(args.output, mode, header=invcf.header)

    # 4) Copy records, filling in PRED when available
    for rec in invcf:
        key = (rec.chrom, str(rec.pos), rec.ref, rec.alts[0])
        if key in preds:
            rec.info["PRED"] = preds[key]
        outvcf.write(rec)

    invcf.close()
    outvcf.close()

if __name__ == "__main__":
    main()

