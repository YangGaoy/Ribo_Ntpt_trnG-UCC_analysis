#!/bin/bash

pattern="(.*)_pt_Aligned.sortedByCoord.out.bam"

for file_path in /path/to/project/04_pt_alignment/Ribo/*.out.bam; do
        file_name=$(basename "$file_path")
        if [[ $file_name =~ $pattern ]]; then
            extracted_part="${BASH_REMATCH[1]}"
	        echo "process $file_name"
			umi_tools dedup --stdin=/path/to/project/04_pt_alignment/Ribo/$file_name --log=/path/to/project/07_dedup_pt/Ribo/${extracted_part}_pt_dedup_log > /path/to/project/07_dedup_pt/Ribo/dedup_${extracted_part}_pt_Aligned.sortedByCoord.out.bam
			samtools index /path/to/project/07_dedup_pt/Ribo/dedup_${extracted_part}_pt_Aligned.sortedByCoord.out.bam
			samtools idxstats /path/to/project/07_dedup_pt/Ribo/dedup_${extracted_part}_pt_Aligned.sortedByCoord.out.bam >> /path/to/project/07_dedup_pt/Ribo/dedup_${extracted_part}_pt_statistics
			
        fi


done
