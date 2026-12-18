import pandas as pd
import os
import argparse

parser = argparse.ArgumentParser(description="Process CSV file")
parser.add_argument("--data_folder", type=str, default="results", help="name of the data folder")
args = parser.parse_args()

# input and output files
data_folder = args.data_folder
input_file = "step4_divide_total_sum.csv"  # input file name
output_file = "step5_remove_two_ends_rows.csv"  # output file name

# parent directory of the folder containing this script
script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(script_dir)

input_file = os.path.join(parent_dir, data_folder, input_file)
output_file = os.path.join(parent_dir, data_folder, output_file)

# read the CSV file with pandas
df = pd.read_csv(input_file)

# remove the codons close to both ends of the CDS (from_cds_start < 3 or from_cds_stop > -2)
filtered_df = df[(df['from_cds_start'] >= 3) & (df['from_cds_stop'] <= -2)].copy()

# drop the position columns that are no longer needed and save to a CSV file
filtered_df = filtered_df.drop(columns=['from_cds_stop', 'from_cds_start'])
filtered_df.to_csv(output_file, index=False)

print(f"Filtered data saved to {output_file}")
