import pandas as pd
import glob
import os

# Directory containing all the per-sample SBS96.all files
input_dir = "/path/to/OSCC_project/Mutational_signature/SBS96/OSCC_all"
output_file = os.path.join(input_dir, "SBS96_merged_OSCC_raw.all")

files = glob.glob(os.path.join(input_dir, "*.SBS96.all"))
print(f"Found {len(files)} sample files")

dfs = []
for f in files:
    sample_name = os.path.basename(f).replace(".SBS96.all", "")
    df = pd.read_csv(f, sep="\t", index_col=0)
    # If the per-sample file's data column isn't already named after the sample, rename it
    if df.shape[1] == 1:
        df.columns = [sample_name]
    dfs.append(df)

merged = pd.concat(dfs, axis=1)
merged.index.name = "MutationType"
merged.to_csv(output_file, sep="\t")
print(f"Merged matrix written to: {output_file}")
print(f"Shape: {merged.shape[0]} mutation types x {merged.shape[1]} samples")
