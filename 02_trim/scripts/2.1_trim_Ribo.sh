#!/bin/bash

pattern="-[0-9]{3}-RFP-(.*)_S"  # adjust the pattern to your own FASTQ file names; the part in parentheses is the sample name
adapter_sequence=TGGAATTCTCGGGTGCCAAGG

for file_name in /path/to/project/rawdata/RFP/*fastq.gz; do
    if [[ $file_name =~ $pattern ]]; then
    	extracted_part="${BASH_REMATCH[1]}"
        echo "process $file_name"
    	cutadapt --cores=12 --minimum-length 9 -a $adapter_sequence -o /path/to/project/02_trim/2.1_cutadapt/trim_${extracted_part}.fastq.gz $file_name 1> /path/to/project/02_trim/2.1_cutadapt/trimlog_${extracted_part}
    	
    fi
done
