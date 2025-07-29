import sys
import os

def parse_sam_file(filepath):
    """
    Parses a SAM file to extract specific fields from each alignment record.

    This function reads a SAM file, skips the header lines (those starting with '@'),
    and for each alignment record, it extracts and prints the QNAME, FLAG,
    Reference Name (CHROM), Position, and the length of the SEQ field.

    Args:
        filepath (str): The full path to the input .sam file.
    
    Returns:
        None: This function prints the output directly to the console.
    """
    # --- Validate input file path ---
    if not os.path.exists(filepath):
        print(f"Error: File not found at '{filepath}'")
        return
    
    if not os.path.isfile(filepath):
        print(f"Error: Path '{filepath}' is not a file.")
        return

    # --- Print Header for the output ---
    # Using tabs to separate columns for easy readability or redirection to a .tsv file.
    print("QNAME\tFLAG\tCHROM\tPOSITION\tSEQ_LENGTH")

    try:
        with open(filepath, 'r') as sam_file:
            for line in sam_file:
                # --- Skip Header Lines ---
                # In the SAM format, header lines start with the '@' symbol.
                if line.startswith('@'):
                    continue

                # --- Process Alignment Records ---
                # Split the line into fields based on the tab delimiter.
                fields = line.strip().split('\t')

                # A valid SAM alignment line must have at least 11 fields.
                # We need up to the 10th field (SEQ).
                if len(fields) >= 10:
                    # Extract the required fields by their column index.
                    qname = fields[0]    # Query template NAME
                    flag = fields[1]     # bitwise FLAG
                    chrom = fields[2]    # Reference sequence NAME
                    position = fields[3] # 1-based leftmost mapping POSITION
                    seq = fields[9]      # segment SEQuence

                    # Calculate the length of the sequence.
                    seq_length = len(seq)

                    # Print the organized data.
                    print(f"{qname}\t{flag}\t{chrom}\t{position}\t{seq_length}")

    except IOError as e:
        print(f"Error reading file: {e}")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

if __name__ == "__main__":
    # --- Command-Line Argument Handling ---
    # Check if a file path is provided as a command-line argument.
    if len(sys.argv) < 2:
        print("Usage: python your_script_name.py <path_to_sam_file>")
        # Exit if no file is provided.
        sys.exit(1)
    
    # The first argument (sys.argv[0]) is the script name.
    # The second argument (sys.argv[1]) is the file path.
    sam_file_path = sys.argv[1]
    
    parse_sam_file(sam_file_path)

