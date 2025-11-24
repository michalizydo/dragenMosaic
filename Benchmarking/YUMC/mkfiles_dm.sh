#!/bin/bash



for i in *.primary.sorted.bam; do
    
    printf "hg002\t%s\t%s\t80\tM\n" $i $(basename -s .primary.sorted.bam $i).mutec.vcf.gz > $i.dm.txt
done
