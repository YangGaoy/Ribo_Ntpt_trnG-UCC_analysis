#!/bin/bash

pattern="sizefilter_(.*)_corrected.fastq.gz"

for file_path in /path/to/project/02_trim/2.5_header_correction/*.fastq.gz; do
        file_name=$(basename "$file_path")
        if [[ $file_name =~ $pattern ]]; then
                extracted_part="${BASH_REMATCH[1]}"
                echo "process $file_name"
                STAR --readFilesCommand zcat --runThreadN 14 --genomeDir /path/to/genomes/sequential_mapping/NtaSR1_total_rRNA_tRNA_contaminants_index --readFilesIn /path/to/project/02_trim/2.5_header_correction/$file_name --outSAMmultNmax 1 --outFilterMismatchNoverLmax 0.1 --outFileNamePrefix /path/to/project/03_contaminant_filter/Ribo/Ribo_${extracted_part}_rRNA_filter_ --outSAMtype BAM SortedByCoordinate --outReadsUnmapped Fastx
				

        fi

done
