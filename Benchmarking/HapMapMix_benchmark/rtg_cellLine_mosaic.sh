
base="benchmark_HG001_02_05.vcf.gz"
bed="GIAB_highconfidence_HG001_02_05.bed"
rtgtool="rtg"

v1="hapmap_mix_<tool>.vcf.gz"
$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $v1 \
	-t GRCh38.sdf \
	-o $2 \
	--squash-ploidy\
	
