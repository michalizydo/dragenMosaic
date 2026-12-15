
base="HG002_GRCh38_MosaicSNVv1.1.vcf.gz"
bed="HG002_GRCh38_MosaicSNVv1.1.bed"
rtgtool="rtg"
v1="HG002_cellLine_<Tool>.vcf.gz"
$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $v1 \
	-t GRCh38.sdf \
	-o $2 \
	--squash-ploidy\
	
