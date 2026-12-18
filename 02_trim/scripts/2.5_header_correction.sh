#!/bin/bash

for file_name in /path/to/project/02_trim/2.4_sizefilter/*.fastq.gz; do
  # Check if the file exists
  if [ ! -e "$file_name" ]; then
    echo "Warning: File '$file_name' does not exist. Skipping."
    continue
  fi

  mkdir -p /path/to/project/02_trim/2.5_header_correction

  # Run the Python script with the file as an argument
  python "/path/to/project/02_trim/scripts/umi_header_correction.py" "$file_name" "/path/to/project/02_trim/2.5_header_correction"
  # Check the exit status of the Python script (optional)
  if [ $? -eq 0 ]; then
    echo "Processed: $file_name"
  else
    echo "Error processing: $file_name"
  fi
done