#!/bin/bash

pattern="(.*)_rRNA_filter_Unmapped.out.mate1"

for file_path in /path/to/project/03_contaminant_filter/Ribo/*.out.mate1; do
        file_name=$(basename "$file_path")
        if [[ $file_name =~ $pattern ]]; then
        extracted_part="${BASH_REMATCH[1]}"
                echo "process $file_name"
                STAR --runThreadN 14 --genomeDir /path/to/genomes/transcriptome_pt/indexPT78trscp --readFilesIn /path/to/project/03_contaminant_filter/Ribo/$file_name --alignEndsType EndToEnd --alignSJoverhangMin 40 --outFilterMismatchNmax 2 --outMultimapperOrder Random --outSAMmultNmax 1 --outFileNamePrefix /path/to/project/04_pt_alignment/Ribo/${extracted_part}_pt_ --outSAMtype BAM SortedByCoordinate --outReadsUnmapped Fastx --limitBAMsortRAM 1500000000
                samtools index /path/to/project/04_pt_alignment/Ribo/${extracted_part}_pt_Aligned.sortedByCoord.out.bam
                samtools idxstats /path/to/project/04_pt_alignment/Ribo/${extracted_part}_pt_Aligned.sortedByCoord.out.bam >> /path/to/project/04_pt_alignment/Ribo/${extracted_part}_pt_mapping_statistics
      
  
        fi
done
