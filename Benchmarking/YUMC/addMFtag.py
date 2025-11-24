#!/usr/bin/env python3
import sys
import gzip
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description="Append MFtag from annotation to VCF INFO")
    parser.add_argument("-v", "--vcf", required=True, help="Input VCF file (.vcf or .vcf.gz)")
    parser.add_argument("-a", "--annot", required=True, help="Annotation file with MFtag info")
    parser.add_argument("-o", "--output", required=True, help="Output VCF (.vcf or .vcf.gz)")
    return parser.parse_args()

def read_annotation(annot_file):
    annot_dict = {}
    with open(annot_file) as f:
        for line in f:
            if not line.strip():
                continue
            fields = line.strip().split('\t')
            try:
                var_id = fields[0]
                parts = var_id.split("~")
                if len(parts) < 4:
                    continue
                key = "~".join(parts[-4:])  # CHROM~POS~REF~ALT
                mftag = fields[34]          # Column 35 (0-based)
                annot_dict[key] = mftag
            except IndexError:
                continue
    return annot_dict

def construct_key(chrom, pos, ref, alt):
    return f"{chrom}~{pos}~{ref}~{alt}"

def open_vcf(path):
    return gzip.open(path, 'rt') if path.endswith(".gz") else open(path)

def open_output(path):
    return gzip.open(path, 'wt') if path.endswith(".gz") else open(path, 'w')

def write_vcf(args, annotations):
    with open_vcf(args.vcf) as vcf, open_output(args.output) as out:
        for line in vcf:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#CHROM"):
                out.write('##INFO=<ID=MFtag,Number=1,Type=String,Description="Custom annotation from column 35">\n')
                out.write(line)
                continue

            fields = line.strip().split('\t')
            chrom, pos, id_, ref, alt, qual, filt, info = fields[:8]
            key = construct_key(chrom, pos, ref, alt)
            mftag = annotations.get(key, "NA")
            new_info = f"{info};MFtag={mftag}" if info != "." else f"MFtag={mftag}"
            fields[7] = new_info
            out.write('\t'.join(fields) + '\n')

if __name__ == "__main__":
    args = parse_args()
    annotations = read_annotation(args.annot)
    write_vcf(args, annotations)

