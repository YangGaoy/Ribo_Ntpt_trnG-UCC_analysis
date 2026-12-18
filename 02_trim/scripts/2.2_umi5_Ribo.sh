#!/bin/bash

pattern="trim_(.*).fastq.gz"

for file_name in /path/to/project/02_trim/2.1_cutadapt/*.fastq.gz; do
    if [[ $file_name =~ $pattern ]]; then
    	extracted_part="${BASH_REMATCH[1]}"
        echo "process $file_name"
   		umi_tools extract --stdin=$file_name --bc-pattern=NNNN --log=/path/to/project/02_trim/2.2_umi5/${extracted_part}_umi5log --stdout=/path/to/project/02_trim/2.2_umi5/umi5_${extracted_part}.fastq.gz	

    fi
done