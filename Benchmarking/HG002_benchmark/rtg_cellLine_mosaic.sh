
base="HG002_GRCh38_MosaicSNVv1.1.vcf.gz"
bed="HG002_GRCh38_MosaicSNVv1.1.bed"
call="HG002_cellLine_<Tool>.vcf.gz"
out="<out_dir>"

$rtgtool vcfeval \
	--ref-overlap \
	-b $base \
	--bed-regions $bed \
	-c $vcf \
	-t GRCh38.sdf \
	-o $out \
	--squash-ploidy
	
