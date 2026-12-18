import gzip
import sys
import os

def extract_umi(header):
    parts = header.split("_")
    return parts[0] + "_" + parts[1] + parts[2]

def main():
    if len(sys.argv) != 3:
        print("Usage: python script.py input.fastq.gz output_path")
        sys.exit(1)

    # input_path = sys.argv[1]
    # output_path = sys.argv[2]
    input_path = os.path.expanduser(sys.argv[1])
    output_path = os.path.expanduser(sys.argv[2])
    # output_dir = os.path.dirname(output_path)
    output_name = os.path.basename(input_path).replace(".fastq.gz", "_corrected.fastq.gz")
    output_path = os.path.join(output_path, output_name)

    with gzip.open(input_path, "rt") as reads, gzip.open(output_path, "wt") as corrected:
        for line in reads:
            if line.startswith("@"):
                corrected.write(extract_umi(line.strip()) + "\n")
            else:
                corrected.write(line)

if __name__ == "__main__":
    main()