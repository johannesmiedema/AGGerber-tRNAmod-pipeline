#%%
import pandas as pd
from Bio import SeqIO
import argparse

def filter_splint_pos(bed_path,reference_path,adapter_len_5,adapter_len_3,min_coverage,min_freq, output_path):
    """
    Filters and adjusts positions in a modkit .bed file, 
    accounting for splint adapters, minimum coverage, and modification frequency thresholds.

    Parameters:
        bed_path (str): Path to the input BED file containing base modification data. 
                        Lines starting with '#' are treated as headers.
        reference_path (str): Path to the reference genome in FASTA format.
        adapter_len_5 (int or str): Length of the 5′ adapter.
        adapter_len_3 (int or str): Length of the 3′ adapter.
        min_coverage (int or str): Minimum number of valid reads required at a position to retain it in the output.
        min_freq (int or float or str): Minimum frequency of modified bases required at a position to retain it.
        output_path (str): Path to write the filtered and adjusted BED file.

    Returns:
        None. Output is written directly to the file specified by output_path.
    """
    adapter_len_5 = int(adapter_len_5)
    adapter_len_3 = int(adapter_len_3)
    min_coverage = int(min_coverage)
    min_freq = float(min_freq)
    ref_lengths = {}

    for record in SeqIO.parse(reference_path, "fasta"):
        ref_lengths[record.id] = len(record.seq)

    header_lines = []
    with open(bed_path, "r") as f:
        for line in f:
            if line.startswith("#"):
                header_lines.append(line.rstrip("\n"))
            else:
                break

    column_names = [
            "chrom",
            "start position",
            "end position",
            "modified base code",
            "score",
            "strand",
            "start position 2",
            "end position 2",
            "color",
            "Nvalid_cov",
            "fraction modified",
            "Nmod",
            "Ncanonical",
            "Nother_mod",
            "Ndelete",
            "Nfail",
            "Ndiff",
            "Nnocall"
        ]
    df = pd.read_csv(bed_path, sep="\t",comment="#", names=column_names)
    

    # filter splint adapter and CCA positions
    mask = (df["start position"] >=  adapter_len_5) & (df["end position"] <= df["chrom"].map(ref_lengths)-(adapter_len_3+3))
    df = df[mask]
    #filter for min. coverage and modification frequency
    mask2 = (df["Nvalid_cov"] >= min_coverage) & (df["fraction modified"] >= min_freq)
    df = df[mask2]
    

    #adjust to no splint adapters
    df["start position"] = df["start position"]-adapter_len_5
    df["end position"] = df["end position"]-adapter_len_5
    df["start position 2"] = df["start position 2"]-adapter_len_5
    df["end position 2"] = df["end position 2"]-adapter_len_5
    
    with open(output_path, "w") as f:
        # write header
        for line in header_lines:
            f.write(line + "\n")
        
        # write dataframe
        df.to_csv(f, sep="\t", header=False, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--bedfile", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--adapterlen5", required=True)
    parser.add_argument("--adapterlen3", required=True)
    parser.add_argument("--mincoverage", required=True)
    parser.add_argument("--minfreq", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    
    filter_splint_pos(
        bed_path=args.bedfile,
        reference_path=args.reference,
        adapter_len_5=args.adapterlen5,
        adapter_len_3=args.adapterlen3,
        min_coverage=args.mincoverage,
        min_freq=args.minfreq,
        output_path=args.output)
