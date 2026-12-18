import pandas as pd
import os
import argparse

def create_folder_if_not_exists(folder_path):
    if not os.path.exists(folder_path):
        os.makedirs(folder_path)
        print(f"Folder '{folder_path}' created.")
    else:
        print(f"Folder '{folder_path}' already exists.")

parser = argparse.ArgumentParser(description="Process CSV file")
parser.add_argument("--data_folder", type=str, default="results", help="name of the data folder")
args = parser.parse_args()

data_folder = args.data_folder
# parent directory of the folder containing this script
script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(script_dir)

# input and output files
input_file = "codon_coverage_frame0_in_frame_Asite.csv"  # input file name
output_file = "step1_remove_noncds_rows.csv"  # output file name
input_file = os.path.join(parent_dir, "input", input_file)
output_file = os.path.join(parent_dir, data_folder, output_file)

# read the CSV file with pandas
df = pd.read_csv(input_file, sep="\t")

# remove rows whose "region" is not "cds"
filtered_df = df[df['region'] == 'cds']

create_folder_if_not_exists(os.path.dirname(output_file))
# save the result to a new CSV file
filtered_df.to_csv(output_file, index=False)

print(f"Filtered data saved to {output_file}")
