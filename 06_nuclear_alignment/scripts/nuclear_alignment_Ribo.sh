#!/bin/bash

pattern="(.*)_mt_Unmapped.out.mate1"

for file_path in /path/to/project/05_mt_alignment/Ribo/*.out.mate1; do
        file_name=$(basename "$file_path")
        if [[ $file_name =~ $pattern ]]; then
            extracted_part="${BASH_REMATCH[1]}"
            echo "process $file_name"
            STAR --runThreadN 14 --genomeDir /path/to/genomes/sequential_mapping/NtaSR1_index --readFilesIn /path/to/project/05_mt_alignment/Ribo/$file_name --outFilterMismatchNoverLmax 0.1 --alignIntronMax 8000 --outMultimapperOrder Random --outSAMmultNmax 1 --outFileNamePrefix /path/to/project/06_nuclear_alignment/Ribo/${extracted_part}_nuclear_ --outSAMtype BAM SortedByCoordinate	
            samtools index /path/to/project/06_nuclear_alignment/Ribo/${extracted_part}_nuclear_Aligned.sortedByCoord.out.bam
            samtools idxstats /path/to/project/06_nuclear_alignment/Ribo/${extracted_part}_nuclear_Aligned.sortedByCoord.out.bam >> /path/to/project/06_nuclear_alignment/Ribo/${extracted_part}_nuclear_mapping_statistics
                
        fi
        
       
done

