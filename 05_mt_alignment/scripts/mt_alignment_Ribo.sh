#!/bin/bash

pattern="(.*)_pt_Unmapped.out.mate1"

for file_path in /path/to/project/04_pt_alignment/Ribo/*.out.mate1; do
        file_name=$(basename "$file_path")
        if [[ $file_name =~ $pattern ]]; then
                extracted_part="${BASH_REMATCH[1]}"
            echo "process $file_name"
        STAR --runThreadN 14 --genomeDir /path/to/genomes/sequential_mapping/mt_index --readFilesIn /path/to/project/04_pt_alignment/Ribo/$file_name --alignEndsType EndToEnd --alignSJoverhangMin 40 --outFilterMismatchNmax 2 --outMultimapperOrder Random --outSAMmultNmax 1 --outFileNamePrefix /path/to/project/05_mt_alignment/Ribo/${extracted_part}_mt_ --outSAMtype BAM SortedByCoordinate --outReadsUnmapped Fastx --limitBAMsortRAM 1500000000
        samtools index /path/to/project/05_mt_alignment/Ribo/${extracted_part}_mt_Aligned.sortedByCoord.out.bam
        samtools idxstats /path/to/project/05_mt_alignment/Ribo/${extracted_part}_mt_Aligned.sortedByCoord.out.bam >> /path/to/project/05_mt_alignment/Ribo/${extracted_part}_mt_mapping_statistics
                
        fi
done
