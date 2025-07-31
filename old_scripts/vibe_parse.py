import sys
import os
import polars as pl
from itertools import repeat

# I'll add a try-except block here for robustness, in case the module is not found.
try:
    from resources.chromosome_lengths import get_chromosome_lengths_dict
except ImportError:
    print("Warning: 'resources.chromosome_lengths' not found. Using a placeholder dictionary.")
    # Placeholder dictionary for chromosome lengths (hg38).
    # Replace with your actual reference genome lengths if this is not correct.
    def get_chromosome_lengths_dict():
        return {
            1: 248956422, 2: 242193529, 3: 198295559, 4: 190214555,
            5: 181538259, 6: 170805979, 7: 159345973, 8: 145138636,
            9: 138394717, 10: 133797422, 11: 135086622, 12: 133275309,
            13: 114364328, 14: 107043718, 15: 101991189, 16: 90338345,
            17: 83257441, 18: 80373285, 19: 58617616, 20: 64444167,
            21: 46709983, 22: 50818468
        }


def merge_overlapping_structs(coord_structs_series):
    """
    Merges a list of coordinate structs to resolve overlaps.
    e.g., [{'POSITION': 0, 'END': 10}, {'POSITION': 7, 'END': 13}] -> [{'POSITION': 0, 'END': 13}]
    e.g., [{'POSITION': 0, 'END': 10}, {'POSITION': 5, 'END': 9}] -> [{'POSITION': 0, 'END': 10}]
    """
    coord_list = coord_structs_series.to_list()
    if not coord_list:
        return []
    sorted_coords = sorted(coord_list, key=lambda x: x['POSITION'])
    merged_coords = [sorted_coords[0]]
    for current_coord in sorted_coords[1:]:
        last_coord = merged_coords[-1]
        if current_coord['POSITION'] <= last_coord['END']:
            last_coord['END'] = max(last_coord['END'], current_coord['END'])
        else:
            merged_coords.append(current_coord)
    return merged_coords

def parse_sam_file(filepath):
    """
    Parses a SAM file to extract specific fields from each alignment record.
    """
    if not os.path.exists(filepath):
        print(f"Error: File not found at '{filepath}'")
        return
    if not os.path.isfile(filepath):
        print(f"Error: Path '{filepath}' is not a file.")
        return

    print("QNAME\tFLAG\tCHROM\tPOSITION\tSEQ_LENGTH")
    QNAME, FLAG, CHROM, POSITION, SEQ_LENGTH = map(lambda x: list(x), repeat([], 5))
    try:
        with open(filepath, 'r') as sam_file:
            for line in sam_file:
                if line.startswith('@'):
                    continue
                fields = line.strip().split('\t')
                # Check for valid chromosome format (e.g., 'chr1', 'chr22')
                if len(fields) >= 10 and fields[2].startswith('chr') and fields[2][3:].isdigit():
                    chrom_num = int(fields[2][3:])
                    if 1 <= chrom_num <= 22:
                        QNAME.append(fields[0])
                        FLAG.append(int(fields[1]))
                        CHROM.append(chrom_num)
                        POSITION.append(int(fields[3]))
                        seq = fields[9]
                        SEQ_LENGTH.append(len(seq))

        print("Creating Polars Dataframe") 
        return pl.DataFrame({"QNAME":QNAME, "FLAG":FLAG, "CHROM":CHROM, "POSITION":POSITION, "SEQ_LENGTH":SEQ_LENGTH})
    except IOError as e:
        print(f"Error reading file: {e}")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

def get_chromosome_scaffolds(pl_dataframe):
    """
    Analyzes scaffolds within each QNAME, reports on total length, and
    identifies overlaps between different QNAMEs on the same chromosome.
    Returns a dictionary of effective contig counts per chromosome.
    """
    cols = ["QNAME", "FLAG", "CHROM", "POSITION", "SEQ_LENGTH"]
    chromosome_lengths_dict = get_chromosome_lengths_dict()
    if pl_dataframe.columns != cols:
        raise Exception(f"Columns in input are not exactly: {cols}")
        sys.exit(1)

    sam_df_sorted = pl_dataframe.sort(by=["CHROM", "POSITION"], descending=[False, False]) 
    
    effective_counts_per_chrom = {}
    total_contigs_per_chrom = {}

    for i in range(1,23):
        print(f"----- PROCESSING CHROMOSOME {i} -----")
        chr_df = sam_df_sorted.filter(pl.col("CHROM") == i)
        
        chrom_length = chromosome_lengths_dict.get(i)
        if not chrom_length:
            print(f"Warning: Length for chromosome {i} not found. Skipping.")
            continue

        # --- START: MODIFICATION as per user request ---
        # Filter out alignments that start beyond the chromosome length and truncate
        # the END of alignments that cross the boundary.
        print(f"Original read count for CHROM {i}: {len(chr_df)}")
        chr_df = chr_df.filter(pl.col("POSITION") < chrom_length)
        print(f"Read count after filtering out-of-bounds starts: {len(chr_df)}")
        
        if chr_df.is_empty():
            print(f"No data for Chromosome {i} within its known length.\n")
            effective_counts_per_chrom[i] = 0
            total_contigs_per_chrom[i] = 0
            continue

        chr_df_with_END = chr_df.with_columns(
            (pl.col("POSITION") + pl.col("SEQ_LENGTH")).alias("END")
        ).with_columns(
            pl.when(pl.col("END") > chrom_length)
            .then(chrom_length)
            .otherwise(pl.col("END"))
            .alias("END")
        )
        # --- END: MODIFICATION ---

        chr_df_coords = chr_df_with_END.group_by("QNAME").agg(
                pl.struct([pl.col("POSITION"), pl.col("END")]).alias("coords"),
                pl.len().alias("coord_count"),
                pl.col("FLAG").first().alias("FLAG")
                ).sort(pl.col("coords").list.first().struct.field("POSITION"))

        chr_df_coords_merged = chr_df_coords.with_columns(
            pl.col("coords").map_elements(
                merge_overlapping_structs,
                return_dtype=pl.List(pl.Struct([
                    pl.Field("POSITION", pl.Int64),
                    pl.Field("END", pl.Int64)
                ]))
            ).alias("merged_coords")
            )

        chr_df_coords_coverage = chr_df_coords_merged.with_columns(
                pl.col("merged_coords").list.eval(
                pl.element().struct.field("END") - pl.element().struct.field("POSITION")
                ).list.sum().alias("bp_coverage")
            ).with_columns(
                    (pl.col("bp_coverage") / chromosome_lengths_dict[i] * 100).alias("% CHROM Coverage"),
                    pl.col("merged_coords").list.first().struct.field("POSITION").alias("Contig Start"),
                    pl.col("merged_coords").list.last().struct.field("END").alias("Contig End")
            )

        # --- START: New section for contig summary stats ---
        print("\n--- Contig Summary Statistics ---")
        total_contigs = chr_df_coords_coverage.height
        contigs_ge_1_percent = chr_df_coords_coverage.filter(pl.col("% CHROM Coverage") >= 1).height
        contigs_lt_1_percent = total_contigs - contigs_ge_1_percent
        
        effective_counts_per_chrom[i] = contigs_ge_1_percent
        total_contigs_per_chrom[i] = total_contigs

        print(f"Number of contigs with >= 1% coverage: {contigs_ge_1_percent}")
        print(f"Number of contigs with < 1% coverage:  {contigs_lt_1_percent}")
        # --- END: New section ---

        # --- START: Filtering section ---
        print("\n--- Filtering for contigs with >= 1% coverage ---")
        chr_df_coords_filtered = chr_df_coords_coverage.filter(pl.col("% CHROM Coverage") >= 1)
        
        if chr_df_coords_filtered.is_empty():
            print("No contigs met the >= 1% coverage threshold.\n")
            continue
        else:
            print(f"Found {len(chr_df_coords_filtered)} contigs meeting the threshold.")
        # --- END: New section ---

        excel_friendly_df = chr_df_coords_filtered.explode("merged_coords").unnest("merged_coords").drop("coords")
        
        # --- START: New section to find overlaps between QNAMEs ---
        print("\n--- Checking for overlaps between significant contigs (coverage >= 1%) ---")
        contig_spans_df = excel_friendly_df.select(["QNAME", "POSITION", "END"])

        overlapping_contigs = contig_spans_df.join(
            contig_spans_df, on=None, how="cross"
        ).filter(
            pl.col("QNAME") < pl.col("QNAME_right")
        ).filter(
            (pl.col("POSITION") < pl.col("END_right")) & (pl.col("END") > pl.col("POSITION_right"))
        ).with_columns(
            overlap_start=pl.max_horizontal(pl.col("POSITION"), pl.col("POSITION_right")),
            overlap_end=pl.min_horizontal(pl.col("END"), pl.col("END_right")),
        ).with_columns(
            overlap_length=pl.col("overlap_end") - pl.col("overlap_start")
        ).with_columns(
            (pl.col("overlap_length") / chromosome_lengths_dict[i] * 100).alias("% CHROM Overlap")
        ).select(
            pl.col("QNAME").alias("qname_1"),
            pl.col("QNAME_right").alias("qname_2"),
            "overlap_start",
            "overlap_end",
            "overlap_length",
            "% CHROM Overlap"
        )
        
        # --- START: MODIFICATION as per user request ---
        sum_of_overlap_pct = 0.0
        if not overlapping_contigs.is_empty():
            print(f"--- DETECTED {len(overlapping_contigs)} OVERLAPS ON CHROMOSOME {i} ---")
            sorted_overlaps = overlapping_contigs.sort("overlap_length", descending=True)
            with pl.Config(set_tbl_rows=-1, set_tbl_cols=-1):
                print(sorted_overlaps)
            
            sum_of_overlap_pct = sorted_overlaps.select(pl.col("% CHROM Overlap")).sum().item()
            print(f"Sum of % CHROM Overlap: {round(sum_of_overlap_pct, 3)}%")
        else:
            print(f"--- NO OVERLAPS DETECTED BETWEEN SIGNIFICANT CONTIGS ON CHROMOSOME {i} ---")
        # --- END: New section ---

        print(f"\n--- Per-Contig Coverage on CHROM {i} (for contigs >= 1% coverage) ---")
        with pl.Config(set_tbl_rows=-1, set_tbl_cols=-1):
            print(chr_df_coords_filtered.select(["QNAME", "FLAG", "coord_count", "bp_coverage", "% CHROM Coverage", "Contig Start", "Contig End"]))
        
        total_redundant_coverage = chr_df_coords_filtered['% CHROM Coverage'].sum()
        print(f"\nTotal (potentially redundant) assembly coverage from significant contigs: {round(total_redundant_coverage,3)}%")
        
        adjusted_coverage = total_redundant_coverage - sum_of_overlap_pct
        print(f"Adjusted assembly coverage (Total - Overlap): {round(adjusted_coverage, 3)}%\n")
        # --- END: MODIFICATION ---

    return effective_counts_per_chrom, total_contigs_per_chrom

def get_true_chromosome_coverage(pl_dataframe):
    """
    Calculates the total, non-redundant coverage of each chromosome by merging
    all scaffolds together, ignoring the QNAME.
    """
    print("==========================================================")
    print("CALCULATING TRUE NON-REDUNDANT GENOMIC COVERAGE (FROM ALL READS)")
    print("==========================================================")
    chromosome_lengths_dict = get_chromosome_lengths_dict()

    for i in range(1, 23):
        chr_df = pl_dataframe.filter(pl.col("CHROM") == i)
        
        # --- START: MODIFICATION as per user request ---
        # Ensure consistency by applying the same filtering and truncation logic.
        chrom_length = chromosome_lengths_dict.get(i)
        if not chrom_length:
            continue
        chr_df = chr_df.filter(pl.col("POSITION") < chrom_length)
        # --- END: MODIFICATION ---
        
        if chr_df.is_empty():
            print(f"Chromosome {i}: 0.000% true coverage.")
            continue

        # --- START: MODIFICATION as per user request ---
        all_coords = chr_df.with_columns(
            (pl.col("POSITION") + pl.col("SEQ_LENGTH")).alias("END")
        ).with_columns(
            pl.when(pl.col("END") > chrom_length)
            .then(chrom_length)
            .otherwise(pl.col("END"))
            .alias("END")
        ).select(
            pl.struct([pl.col("POSITION"), pl.col("END")]).alias("coords")
        )["coords"]
        # --- END: MODIFICATION ---
        
        merged_intervals = merge_overlapping_structs(all_coords)
        
        total_bp_coverage = sum(
            interval['END'] - interval['POSITION'] for interval in merged_intervals
        )
        
        percent_coverage = (total_bp_coverage / chromosome_lengths_dict[i]) * 100
        
        print(f"True Non-Redundant Coverage on Chromosome {i}: {round(percent_coverage, 3)}%")

def print_final_summary(effective_contig_counts, total_contig_counts):
    """
    Prints a final summary of effective contigs for each chromosome.
    """
    print("\n==========================================================")
    print("FINAL SUMMARY OF EFFECTIVE CONTIGS (>= 1% COVERAGE)")
    print("==========================================================")
    if effective_contig_counts:
        total_effective = 0
        total_contigs = 0
        for chrom, count in effective_contig_counts.items():
            effective_count = count
            total_count = total_contig_counts.get(chrom, 0)
            total_effective += effective_count
            total_contigs += total_count
            print(f"Chromosome {chrom}: {effective_count} Effective Contigs out of {total_count} total contigs")
        
        print("---")
        print(f"Total: {total_effective} Effective Contigs out of {total_contigs} total contigs.")
    else:
        print("No effective contigs found for any chromosome.")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python your_script_name.py <path_to_sam_file>")
        sys.exit(1)
    
    sam_file_path = sys.argv[1]
    
    # First, parse the file into a DataFrame
    parsed_df = parse_sam_file(sam_file_path)

    # Only proceed if parsing was successful and returned data
    if parsed_df is not None and not parsed_df.is_empty():
        # This function now returns two dictionaries
        effective_contig_counts, total_contig_counts = get_chromosome_scaffolds(parsed_df)
        
        # This function calculates the true, non-redundant coverage
        get_true_chromosome_coverage(parsed_df)

        # This new function prints the final summary
        print_final_summary(effective_contig_counts, total_contig_counts)
    else:
        print("Could not proceed with analysis as SAM parsing yielded no data.")

