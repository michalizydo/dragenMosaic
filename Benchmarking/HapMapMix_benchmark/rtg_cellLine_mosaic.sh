
base="benchmark_HG001_02_05.vcf.gz"
bed="GIAB_highconfidence_HG001_02_05.bed"
call="hapmap_mix_<tool>.vcf.gz"
out="<out_dir>"

rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $call \
	-t GRCh38.sdf \
	-o $out \
	--squash-ploidy\
	
