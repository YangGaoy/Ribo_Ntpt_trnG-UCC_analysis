#!/bin/bash

pattern="(.*)_Aligned.sortedByCoord.out.bam"

for file_path in /path/to/project/04_pt_alignment/RNA/*.out.bam; do
        file_name=$(basename "$file_path")
        if [[ $file_name =~ $pattern ]]; then
        extracted_part="${BASH_REMATCH[1]}"
        featureCounts -M -T 12 -s 2 -t CDS -g gene_name -a /path/to/reference/transcriptome_78_pt.gtf -o /path/to/project/09_feature_counts/RNA/${extracted_part}_gene_counts /path/to/project/04_pt_alignment/RNA/$file_name

        fi
        
done
