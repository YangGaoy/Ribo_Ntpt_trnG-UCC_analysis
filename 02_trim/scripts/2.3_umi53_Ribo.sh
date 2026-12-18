#!/bin/bash

pattern="umi5_(.*).fastq.gz"

for file_name in /path/to/project/02_trim/2.2_umi5/*.fastq.gz; do
	if [[ $file_name =~ $pattern ]]; then
    	extracted_part="${BASH_REMATCH[1]}"
		echo "process $file_name"
   		umi_tools extract --stdin=$file_name --bc-pattern=NNNN --3prime --log=/path/to/project/02_trim/2.3_umi53/${extracted_part}_umi53log --stdout=/path/to/project/02_trim/2.3_umi53/umi53_${extracted_part}.fastq.gz	

	fi
done
