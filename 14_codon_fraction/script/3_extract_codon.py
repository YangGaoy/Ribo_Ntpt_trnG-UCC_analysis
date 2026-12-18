import pandas as pd
import os
import argparse

def parse_nfasta(file_path):
    """
    Parse a FASTA file and store each sequence name with its sequence in a dictionary.
    """
    fasta_dict = {}
    with open(file_path, "r") as file:
        current_name = None
        current_sequence = []
        for line in file:
            if line.startswith(">"):
                if current_name:
                    # add the previous sequence to the dictionary
                    fasta_dict[current_name] = "".join(current_sequence)
                current_name = line.strip()[1:]  # remove ">" and store the sequence name
                current_sequence = []
            else:
                # accumulate the sequence
                current_sequence.append(line.strip())
        if current_name:
            # add the last sequence
            fasta_dict[current_name] = "".join(current_sequence)
    return fasta_dict

def extract_codons_from_csv(csv_file, fasta_file, output_file):
    """
    Extract the codon at each position from the CSV and FASTA files and save the result to a new CSV file.
    """
    # read the CSV file
    df = pd.read_csv(csv_file)
    
    # parse the FASTA file
    fasta_dict = parse_nfasta(fasta_file)
    
    # list that will hold the extracted codons
    codons = []
    
    # process the CSV file row by row
    for _, row in df.iterrows():
        transcript_name = row['transcript']
        start_index = row['start']
        
        # check whether the transcript is present in fasta_dict
        if transcript_name in fasta_dict:
            sequence = fasta_dict[transcript_name]
            # extract the 3 nucleotides (one codon) starting at start_index
            codon = sequence[start_index:start_index + 3]
            codons.append(codon)
        else:
            # if the transcript is not found, fill with None
            codons.append(None)
    
    # add the extracted codons as a new column
    df['extracted_codon'] = codons
    
    # add the codon_position column (1-based), if the from_cds_start column exists
    if 'from_cds_start' in df.columns:
        df['codon_position'] = df['from_cds_start'] + 1
    
    columns_order = ['transcript','extracted_codon','codon_position'] + [col for col in df.columns if col not in ['gene_names','transcript','extracted_codon','codon_position']]
    df = df[columns_order]
    df.drop(columns=['start', 'end', 'region'], inplace=True)
    # save the result to a new CSV file
    df.to_csv(output_file, index=False)
    print(f"Done. Result saved to {output_file}")


parser = argparse.ArgumentParser(description="Process CSV file")
parser.add_argument("--data_folder", type=str, default="results", help="name of the data folder")
args = parser.parse_args()

# input and output files
data_folder = args.data_folder
csv_file = "step2_process_zero_rows.csv"  # input file name
output_file = "step3_extract_codon.csv"  # output file name

# parent directory of the folder containing this script
script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(script_dir)

csv_file = os.path.join(parent_dir, data_folder, csv_file)
output_file = os.path.join(parent_dir, data_folder, output_file)
fasta_file = os.path.join(parent_dir, "..", "reference", "transcriptome_78_pt_edited.fasta")

# run the extraction
extract_codons_from_csv(csv_file, fasta_file, output_file)
