
base="benchmark_YUMC.vcf.gz"
bed="benchmark_YUMC.bed"
call="YUMC_<Tool>.vcf.gz"
out="<out_dir>"

rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $call \
	-t GRCh38.sdf \
	-o $out \
	--squash-ploidy
	
