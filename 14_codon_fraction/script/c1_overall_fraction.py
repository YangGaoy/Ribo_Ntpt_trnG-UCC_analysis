import pandas as pd
import os
import argparse

parser = argparse.ArgumentParser(description="Process CSV file")
parser.add_argument("--data_folder", type=str, default="results", help="name of the data folder")
args = parser.parse_args()

# input and output files
data_folder = args.data_folder
input_file = "step5_remove_two_ends_rows.csv" 

# parent directory of the folder containing this script
script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(script_dir)

input_file = os.path.join(parent_dir, data_folder, input_file)
output_file = os.path.join(parent_dir, data_folder, "c1_overall_fraction")

# read the CSV file with pandas
df = pd.read_csv(input_file)

# 1. drop the transcript and codon_position columns
df = df.drop(['transcript', 'codon_position'], axis=1)

# 2. group by extracted_codon and sum the numeric columns
df_grouped = df.groupby('extracted_codon').sum().reset_index()

print(f"{len(df_grouped)} rows after grouping by extracted_codon")

# 3. all numeric columns (everything except extracted_codon)
numeric_columns = [col for col in df_grouped.columns if col != 'extracted_codon']

# 4. convert each column to fractions (each value divided by the column total)
for col in numeric_columns:
    column_sum = df_grouped[col].sum()
    if column_sum != 0:  # avoid division by zero
        df_grouped[col] = df_grouped[col] / column_sum
    else:
        print(f"Warning: the total of column '{col}' is 0; fraction calculation skipped")

print(f"Fractions calculated for {len(numeric_columns)} numeric columns")

# 5. save the result to a CSV file
df_grouped.to_csv(output_file + '.csv', index=False)

print(f"Result saved to: {output_file}.csv")
print(f"Final data shape: {df_grouped.shape}")

