
base="benchmark_HG001_02_05.vcf.gz"
bed="GIAB_highconfidence_HG001_02_05.bed"
rtgtool="rtg"

v1=$1
$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $v1 \
	-t /research/sedlazeck/mike/hapmap_hg002_realign/GRCh38.sdf \
	-o $2 \
	--squash-ploidy\
	
