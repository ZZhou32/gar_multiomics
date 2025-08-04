import re
import os
from collections import defaultdict

def extract_stage(filename):
    """Extract stage information from filename, ignoring replicates."""
    base = os.path.basename(filename)
    
    # Remove everything after first occurrence of '_sorted_no_mito_'
    if '_sorted_no_mito_' in base:
        base = base.split('_sorted_no_mito_')[0]
    
    # Remove replicate information if present
    base = re.sub(r'_rep\d+', '', base)
    
    return base

def count_peak_distribution(input_file):
    # Initialize a dictionary to store counts
    stage_counts = defaultdict(int)
    total_peaks = 0

    with open(input_file, 'r') as f:
        # Skip the header line
        header = next(f)
        
        for line in f:
            if not line.strip():
                continue
                
            # Split the line by tabs
            parts = line.strip().split('\t')
            
            # The "Parent files" is the 7th column (0-based index 6)
            if len(parts) < 7:
                continue
                
            parent_files = parts[6]
            
            # Get unique stages (ignoring replicates)
            contributing_files = parent_files.split('|')
            stages = set()
            for fname in contributing_files:
                stage = extract_stage(fname)
                stages.add(stage)
            
            num_stages = len(stages)
            stage_counts[num_stages] += 1
            total_peaks += 1

    return stage_counts, total_peaks

def main():
    #input_file = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_raw/stage-specific/homer_merged_narrowPeaks_raw.txt"  # Your input file path
    input_file = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/ncOCR_narrow_peaks/stage-specific/homer_merged_ncOCR.txt"
    # Get the directory of the input file
    input_dir = os.path.dirname(input_file)
    
    # Define output file path in the same directory (now as .tsv)
    output_file = os.path.join(input_dir, "ocr_in_dev_stages.tsv")
    
    stage_counts, total_peaks = count_peak_distribution(input_file)
    
    # Write results to TSV file
    with open(output_file, 'w') as f:
        # Write TSV header
        f.write("# Stages\t# Peaks\tPercentage\n")
        
        # Write data rows
        for num_stages in sorted(stage_counts.keys()):
            count = stage_counts[num_stages]
            percentage = (count / total_peaks) * 100
            f.write(f"{num_stages}\t{count}\t{percentage:.2f}\n")
        
        # Write footer with total count
        f.write(f"Total peaks\t{total_peaks}\t100.00\n")

if __name__ == "__main__":
    main()