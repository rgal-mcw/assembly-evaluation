'''
Ryan Gallagher

Previously, I looked at whether the insertions were the culpret for our extremely long contigs that exceeded the length of the chromosome.

Insertions were not the issue.

This script will look to see if softclipping is the issue.
'''


import pysam
import argparse
import sys

def find_large_clipping(sam_filepath, target_qname, min_clip_size, no_cigar, chromosomes):
    """
    Parses a SAM file to find and report large soft-clipped regions for a specific query name (QNAME),
    optionally filtering by chromosome.
    """
    found_count = 0
    total_clipped_length = 0  # Initialize total length counter

    print(f"🔎 Searching for '{target_qname}' in '{sam_filepath}'...")
    if chromosomes:
        print(f"🎯 Targeting chromosomes: {', '.join(chromosomes)}")
    else:
        print("🎯 Searching all chromosomes.")
    print(f"Reporting soft clipping > {min_clip_size} bp.\n" + "-"*40)

    try:
        samfile = pysam.AlignmentFile(sam_filepath, "r")
        for record in samfile.fetch(until_eof=True):
            # Filter by query name
            if record.query_name == target_qname:
                # If chromosomes are specified, filter by reference name
                if chromosomes and record.reference_name not in chromosomes:
                    continue # Skip this record if it's not on a target chromosome

                if record.cigartuples:
                    # Operation 4 is Soft Clipping
                    for op, length in record.cigartuples:
                        if op == 4 and length > min_clip_size:
                            found_count += 1
                            total_clipped_length += length # Add to total

                            print(f"✅ Found large soft clip in {target_qname}:")
                            print(f"   Clip Size: {length} bp")
                            print(f"   Reference: {record.reference_name}:{record.reference_start}")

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
    print(f"Search complete. Found {found_count} records with large soft clips.")
    print(f"📊 Total length of all found soft-clipped bases: {total_clipped_length} bp")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Find large soft-clipped regions in a SAM file for a specific contig (QNAME).",
        formatter_class=argparse.RawTextHelpFormatter
    )

    parser.add_argument("sam_filepath", help="Path to the input SAM file.")
    parser.add_argument("target_qname", help="The query name (contig) to search for.")
    parser.add_argument("min_clip_size", type=int, help="The minimum size of a soft clip to report.")

    # Optional argument to suppress CIGAR output
    parser.add_argument(
        "--no-cigar",
        action="store_true", # This makes it a flag
        help="Suppress printing the full CIGAR string for each soft clip."
    )
    
    # New optional argument to target specific chromosomes
    parser.add_argument(
        "--chromosomes",
        nargs='+', # Accepts one or more space-separated values
        metavar='CHR',
        help="One or more specific chromosome names to search (e.g., chr1 chrX). If not provided, all chromosomes are searched."
    )

    args = parser.parse_args()

    find_large_clipping(args.sam_filepath, args.target_qname, args.min_clip_size, args.no_cigar, args.chromosomes)

