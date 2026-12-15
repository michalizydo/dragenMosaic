
base="GIAB_HG002.vcf.gz"
bed="GIAB_HG002.vcf.gz"
rtgtool="rtg"

v1="HG002_<Reference>.vcf.gz"
$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $v1 \
	-t GRCh38.sdf \
	-o $2 \
	--squash-ploidy\
