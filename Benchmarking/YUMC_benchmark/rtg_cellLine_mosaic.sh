
base="benchmark_YUMC.vcf.gz"
bed="benchmark_YUMC.bed"
rtgtool="rtg"

v1="YUMC_<Tool>.vcf.gz"
$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $v1 \
	-t GRCh38.sdf \
	-o $2 \
	--squash-ploidy\
	
