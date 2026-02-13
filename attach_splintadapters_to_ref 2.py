#%%
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import argparse

def add_splint_adapters_to_ref(input_fasta,output_fasta):
    """
    Adds predefined 5′ and 3′ splint adapters to each sequence in a reference FASTA file 
    and writes the modified sequences to a new FASTA file.

    Assumes CCA not added to reference (true for STEP1 reference)

    Parameters:
        input_fasta (str): Path to the input FASTA file containing reference sequences.
        output_fasta (str): Path to the output FASTA file to save sequences with added adapters.

    Returns:
        None. The modified FASTA sequences are written directly to output_fasta.
    """
      
    adaptor5 = "CCUAAGAGCAAGAAGAAGCCUGGN"
    adaptor3 = "GGCUUCUUCUUGCUCUUAGGAAAAAAAAAAAAA"
    cca = "CCA"
  
    new_records = []
    for record in SeqIO.parse(input_fasta, "fasta"):
        name = record.description
        seq = adaptor5 + str(record.seq) + cca + adaptor3
        #seq = adaptor5 + str(record.seq) + adaptor3
        seq = seq.upper()
        seq = seq.replace("U", "T")
        new_record = SeqRecord(Seq(seq),id=name,description="")
        new_records.append(new_record)

    # Write all modified records to a new FASTA file
    SeqIO.write(new_records, output_fasta, "fasta")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_ref", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    add_splint_adapters_to_ref(args.input_ref, args.output)

