import pysam
import argparse
from copy import deepcopy

def filter_full_length(args):
    """
    Filter aligned reads based on full length and highest AS for query. Writes the filtered reads to an output BAM file and attaches original flags.

    Parameters:
    -----------
    args : argparse.Namespace
        Contains the following attributes:
        - input : str : input BAM file path
        - output : str : output BAM file path
        - dorado : str : original BAM file path for retrieving tags
        - AS : int : minimum alignment score threshold
        - adapter_len_5 : int : 5' adapter length
        - adapter_len_3 : int : 3' adapter length
    """
    input_file = args.input
    output_file = args.output
    dorado_file = args.dorado
    as_threshold = args.AS
    adapter_len_5 = args.adapter_len_5
    adapter_len_3 = args.adapter_len_3
    
    rawfile = pysam.AlignmentFile(dorado_file, "rb", check_sq=False)
    infile = pysam.AlignmentFile(input_file, "rb")

    # --- Modify header to add original RGs ---
    header = infile.header.to_dict()

    # Get RGs from rawfile
    raw_rg = rawfile.header.to_dict().get('RG', [])

    # Append RGs if they aren't already in header
    existing_ids = {rg['ID'] for rg in header.get('RG', [])}
    for rg in raw_rg:
        if rg['ID'] not in existing_ids:
            header.setdefault('RG', []).append(rg)
    
    outfile = pysam.AlignmentFile(output_file, 'wb', header=header)
    
    read2best = {}
    
    for read in infile.fetch():
        if read.get_tag("AS") < as_threshold:
            continue

        #filter possible reverse alignments, assumption is that mature tRNA was used as reference
        if read.is_reverse:
            continue

        # filter for full length reads
        ref_name = read.reference_name
        ref_len = infile.get_reference_length(ref_name)
        mapped_positions = read.get_reference_positions()
        
        #CCG extension + splint adapters
        if mapped_positions[0] >= adapter_len_5 or mapped_positions[-1] < ref_len-(adapter_len_3+3):
            continue
        
        if read.query_name not in read2best:
            read2best[read.query_name] = [deepcopy(read)]
            continue
         
        if read.get_tag("AS") > read2best[read.query_name][0].get_tag("AS"):
            read2best[read.query_name] = [deepcopy(read)]
            continue

        if read.get_tag("AS") == read2best[read.query_name][0].get_tag("AS"):
            read2best[read.query_name].append(deepcopy(read))
    

    multi_AS_counter = 0
    for read in rawfile:
        if read.query_name in read2best:
            # clear top AS score filter
            if len(read2best[read.query_name]) < 2:
                for i in range(len(read2best[read.query_name])):
                
                    read2best[read.query_name][i].set_tag("ts", read.get_tag("ts"))

                    if read.has_tag("mv"):
                        read2best[read.query_name][i].set_tag("mv", read.get_tag("mv"))

                    if read.has_tag("MM"):
                        read2best[read.query_name][i].set_tag("MM", read.get_tag("MM"))
                        read2best[read.query_name][i].set_tag("ML", read.get_tag("ML"))

                    if read.has_tag("pi"):
                        read2best[read.query_name][i].set_tag("pi", read.get_tag("pi"))
                        read2best[read.query_name][i].set_tag("sp", read.get_tag("sp"))

                    if read.has_tag("ns"):
                        read2best[read.query_name][i].set_tag("ns", read.get_tag("ns"))
                
                    outfile.write(read2best[read.query_name][i])
            else:
                multi_AS_counter+=1
    #print(multi_AS_counter)

    infile.close()
    outfile.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, type=str, help="Input bwa alignment bamfile")
    parser.add_argument("-o", "--output", required=True, type=str, help="Output filtered bwa alignment bamfile")
    parser.add_argument("-d", "--dorado", required=True, type=str, help="Original alignment bamfile")
    parser.add_argument("--AS", type=int, help="Minimum threshold of alignment score (AS) to filter parasail alignments")
    parser.add_argument("--adapter_len_5", type=int, help="Split adapter length at 5' end")
    parser.add_argument("--adapter_len_3", type=int, help="Split adapter length at 3' end")

    args = parser.parse_args()
    filter_full_length(args)