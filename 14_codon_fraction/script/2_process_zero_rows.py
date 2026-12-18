import os
import pandas as pd
import numpy as np
import argparse
import shutil

def process_csv(input_file, output_file, exclude_headers):
    # read the CSV file
    df = pd.read_csv(input_file)

    # columns to be processed per group (genotype)
    group_columns = [col for col in df.columns if col not in exclude_headers]
    
    # group columns by group name
    groups = {}
    for col in group_columns:
        group_name = col.rsplit('-', 1)[0]  # extract the group name (e.g. WT from WT-1)
        if group_name not in groups:
            groups[group_name] = []
        groups[group_name].append(col)

    # for each group: if a row has a zero in any column of the group, set that row to missing (NaN) in all columns of the group
    for group, cols in groups.items():
        zero_mask = (df[cols] == 0).any(axis=1)
        df.loc[zero_mask, cols] = np.nan

    # save the processed data
    df.to_csv(output_file, index=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process CSV file.")
    parser.add_argument("--data_folder", type=str, default="results", help="name of the data folder")
    parser.add_argument("--set_zero", type=bool, default=True, help="apply the zero rule (set a row to NaN in all replicates of a group if any replicate is zero); if false, the input file is copied unchanged")
    args = parser.parse_args()

    # parent directory of the folder containing this script
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parent_dir = os.path.dirname(script_dir)
    # input and output file paths
    data_folder = args.data_folder
    input_file = os.path.join(parent_dir, data_folder, "step1_remove_noncds_rows.csv")
    output_file = os.path.join(parent_dir, data_folder, "step2_process_zero_rows.csv")

    # columns that are not processed
    exclude_headers = [ "transcript", "extracted_codon", "start", "end", "from_cds_start", "from_cds_stop", "region"]

    # process the CSV file
    if args.set_zero:
        process_csv(input_file, output_file, exclude_headers)
    else:
        # if no processing is needed, copy the file unchanged
        shutil.copy(input_file, output_file)
