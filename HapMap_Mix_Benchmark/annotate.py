#!/usr/bin/env python3
#
# Copyright (c) 2024 Illumina, Inc.
#
# Author: Massimiliano Rossi <mrossi1@illumina.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.


import sys
import pysam
import argparse


description = """
Finalize the truth file generation for the HG001-HG002-HG005 HapMap Mixture sample.
"""


def getArgs():
    """Return the parsed arguments."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("-i", "--input", help="Input File", default="/dev/stdin")
    parser.add_argument("-o", "--output", help="Output File", default="/dev/stdout")
    parser.add_argument(
        "-v", "--verbose", help="Print skipped variants", action="store_true"
    )

    args = parser.parse_args()
    return args


def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)

def gtToStr(sample):
    delimiter = "|" if sample.phased else '/'
    return f"{delimiter}".join([
        '.' if hp is None else str(hp) for hp in list(sample["GT"])
    ])

#  60:2:1 (HG005: HG001: HG002)
expected_haploid_af = {
    "HG001": 2/126,
    "HG002": 1/126,
    "HG005": 60/126,
}

germline_sample = "HG005"
mosaic_samples = ["HG001", "HG002"]

samples = [
    *mosaic_samples,
    germline_sample]


def main():
    args = getArgs()

    with pysam.VariantFile(args.input, "r") as in_file:
        assert set(in_file.header.samples) == set(samples), f"Input file samples {in_file.header.samples} do not match {samples}."

        header = pysam.VariantHeader()
        for record in in_file.header.records:
            header.add_record(record)

        header.add_sample("_".join(samples))
        header.add_meta('INFO', items=[('ID',"MOSAIC"), ('Number',0), ('Type','Flag'), ('Description','Mosaic call.')])
        header.add_meta('INFO', items=[('ID',"EAF"), ('Number','A'), ('Type','Float'), ('Description','Expected allele frequency.')])
        header.add_meta('INFO', items=[('ID',"OGT"), ('Number',1), ('Type','String'), ('Description','Original genotypes.')])

        with pysam.VariantFile(args.output, "w", header=header) as out_file:
            for call in in_file:
                if all(
                    (gt is None or gt == 0)
                    for sample_name in in_file.header.samples
                    for gt in list(call.samples[sample_name]["GT"])
                ):
                    if args.verbose:
                        eprint(f"Skipping for GT=0/0: {str(call).rstrip()}")
                    continue

                is_mosaic = all(
                    [(gt is None or gt == 0) for gt in list(call.samples[germline_sample]["GT"])]
                )
                expected_af = sum(
                    [
                        (
                            expected_haploid_af[sample]
                            if (gt is not None and gt != 0)
                            else 0.0
                        )
                        for sample in samples
                        for gt in list(call.samples[sample]["GT"])
                    ]
                )
                original_genotypes = " ".join(
                    f"{sample}:{gtToStr(call.samples[sample])}"
                    for sample in samples
                )
                # Preserve GT if variant in the germline sample, otherwise convert the MOSAIC GT to 0/1
                gt = call.samples[germline_sample]["GT"]
                if is_mosaic:
                    gt = tuple([0,1])

                info = {} # {key: value for key,value in call.info.items()}
                info.update({
                    "OGT": original_genotypes,
                })
                if is_mosaic:
                    info.update({
                      "MOSAIC": True
                  })
                info.update({
                    "EAF": expected_af,
                })

                variant = out_file.new_record(
                  contig = call.chrom, 
                  start = call.start,
                  stop =  call.stop,
                  alleles = call.alleles,
                  info = info,
                  qual = call.qual,
                  filter = call.filter,
                  samples = [
                    {
                      "GT": gt,
                      'phased': False
                    }
                  ]
                )

                out_file.write(variant)

if __name__ == "__main__":
    main()
