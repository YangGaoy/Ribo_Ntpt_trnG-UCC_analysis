import os
import pandas as pd
import argparse
import numpy as np

def normalize_codons(input_file, output_file):
    # read the CSV file
    df = pd.read_csv(input_file)

    # fixed columns: these are not normalized
    fixed_columns = ["transcript", "extracted_codon", "from_cds_start", "from_cds_stop", 'codon_position']  

    # index of the first numeric column
    numeric_start_index = len(fixed_columns)
    
    # names of the numeric columns
    numeric_columns = df.columns[numeric_start_index:]
    
    # vectorized: total of each column within each transcript
    # transform returns a result with the same shape as the DataFrame; each row holds the total of its transcript
    group_totals = df.groupby("transcript")[numeric_columns].transform('sum')
    
    # replace totals of 0 with NaN to avoid division by zero
    group_totals = group_totals.replace(0, np.nan)
    
    # vectorized normalization: divide each value by the total of its transcript
    df[numeric_columns] = df[numeric_columns] / group_totals
    
    # save the result
    df.to_csv(output_file, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Normalize codon values by total sum for each transcript group.")
    parser.add_argument("--data_folder", type=str, default="results", help="name of the data folder")
    args = parser.parse_args()

    # parent directory of the folder containing this script
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parent_dir = os.path.dirname(script_dir)

    # input and output file paths
    data_folder = args.data_folder
    input_file = os.path.join(parent_dir, data_folder, "step3_extract_codon.csv")
    output_file = os.path.join(parent_dir, data_folder, "step4_divide_total_sum.csv")

    # process the CSV file
    normalize_codons(input_file, output_file)