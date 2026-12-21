
base="GIAB_HG002.vcf.gz"
bed="GIAB_HG002.vcf.gz"
call="HG002_<Reference>.vcf.gz"
out="<out_dir">

$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $call \
	-t GRCh38.sdf \
	-o $out \
	--squash-ploidy\
