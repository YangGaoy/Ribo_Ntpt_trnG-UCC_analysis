#!/bin/bash

pattern="-[0-9]{3}-(.*)_S"  # adjust the pattern to your own FASTQ file names; the part in parentheses is the sample name

for file_name in /path/to/project/rawdata/totalRNA/*.fastq.gz; do
		if [[ $file_name =~ $pattern ]]; then
    		extracted_part="${BASH_REMATCH[1]}"
			echo "process $file_name"
	     	STAR --readFilesCommand zcat --runThreadN 14 --genomeDir /path/to/genomes/sequential_mapping/NtaSR1_total_rRNA_tRNA_contaminants_index --readFilesIn $file_name --outSAMmultNmax 1 --outFilterMismatchNoverLmax 0.1 --outFileNamePrefix /path/to/project/03_contaminant_filter/totalRNA/${extracted_part}_rRNA_filter_ --outSAMtype BAM SortedByCoordinate --outReadsUnmapped Fastx

        fi

done

