'''
Ryan Gallagher

I'm finding that a lot of our super scaffolds are purporetly spanning further than the length of the chromosome.

My hunch is that this is because my naive calculation for contig length is simply POSITION + len(SEQ). This does not account for large insertions 
or other potential structural variants.

I'm going to investiage the CIGAR string to see if there are any massive SVs affecting these number for the suspect super scaffolds.

'''


import pysam
import argparse
import sys

def find_large_insertions(sam_filepath, target_qname, min_insertion_size, no_cigar):
    """
    Parses a SAM file to find and report large insertions for a specific query name (QNAME).
    """
    found_count = 0
    total_insertion_length = 0  # Initialize total length counter
    
    print(f"🔎 Searching for '{target_qname}' in '{sam_filepath}'...")
    print(f"Reporting insertions > {min_insertion_size} bp.\n" + "-"*40)

    try:
        samfile = pysam.AlignmentFile(sam_filepath, "r")
        for record in samfile.fetch(until_eof=True):
            if record.query_name == target_qname:
                if record.cigartuples:
                    for op, length in record.cigartuples:
                        # Operation 1 is an Insertion
                        if op == 1 and length > min_insertion_size:
                            found_count += 1
                            total_insertion_length += length # Add to total

                            print(f"✅ Found large insertion in {target_qname}:")
                            print(f"   Insertion Size: {length} bp")
                            print(f"   Reference Chromosome: {record.reference_name}")
                            print(f"   Alignment Start on Ref: {record.reference_start}")
                            
                            # Conditionally print the CIGAR string
                            if not no_cigar:
                                print(f"   Full CIGAR: {record.cigarstring}")
                            print() # Adds a clean newline after each entry

        samfile.close()

    except FileNotFoundError:
        print(f"❌ ERROR: The file '{sam_filepath}' was not found.")
        sys.exit(1)
    except ValueError:
        print(f"❌ ERROR: Cannot parse SAM file. It may be corrupted or in BAM format.")
        sys.exit(1)

    print("-"*40)
    print(f"Search complete. Found {found_count} records with large insertions.")
    print(f"📊 Total length of all found insertions: {total_insertion_length} bp")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Find large insertions in a SAM file for a specific contig (QNAME).",
        formatter_class=argparse.RawTextHelpFormatter
    )
    
    parser.add_argument("sam_filepath", help="Path to the input SAM file.")
    parser.add_argument("target_qname", help="The query name (contig) to search for.")
    parser.add_argument("min_insertion_size", type=int, help="The minimum size of an insertion to report.")
    
    # New optional argument to suppress CIGAR output
    parser.add_argument(
        "--no-cigar",
        action="store_true", # This makes it a flag
        help="Suppress printing the full CIGAR string for each insertion."
    )

    args = parser.parse_args()

    find_large_insertions(args.sam_filepath, args.target_qname, args.min_insertion_size, args.no_cigar)
