#!/bin/bash

# cutadapt is called on the UMI-filtered file, this time with no adapter sequence to trim off, but with minimum and maximum length options, removing all reads out of the range 18 – 38 nucleotides and saving the surviving reads to a new file (gel cutting range: 20 - 35 nt).

pattern="umi53_(.*).fastq.gz"

for file_name in /path/to/project/02_trim/2.3_umi53/*.fastq.gz; do
	if [[ $file_name =~ $pattern ]]; then
    	extracted_part="${BASH_REMATCH[1]}"
		echo "process $file_name"
    	cutadapt --cores=12 --minimum-length 18 --maximum-length 38 -o /path/to/project/02_trim/2.4_sizefilter/sizefilter_${extracted_part}.fastq.gz $file_name 1> /path/to/project/02_trim/2.4_sizefilter/${extracted_part}_sizelog
    
	fi
done
