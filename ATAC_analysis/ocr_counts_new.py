import os
import glob
import subprocess
import re
import csv
from collections import defaultdict

def extract_stage_and_replicate(filename):
    """Extract stage and replicate information from filename."""
    base = os.path.basename(filename)
    
    if '_sorted_no_mito_' in base:
        base = base.split('_sorted_no_mito_')[0]
    
    rep_match = re.search(r'_rep(\d+)', base)
    if rep_match:
        stage = base[:rep_match.start()]
        replicate = f"rep{rep_match.group(1)}"
    else:
        stage = base
        replicate = "rep1"  # Default if replicate not found
    
    return stage, replicate

def count_lines_in_file(filepath):
    """Count non-empty lines in a file."""
    with open(filepath, 'r') as f:
        return sum(1 for line in f if line.strip())

def merge_individual_replicate(input_file):
    """Merge peaks within each replicate using bedtools merge."""
    #output_file = input_file.replace("_ncOCR.bed", "_ncOCR_merged.bed")
    output_file = input_file.replace("_peaks.narrowPeak", "_combined_peaks.bed")
    cmd_sort = f"bedtools sort -i {input_file}"
    cmd_merge = f"bedtools merge -i - > {output_file}"
    p1 = subprocess.Popen(cmd_sort, shell=True, stdout=subprocess.PIPE)
    p2 = subprocess.Popen(cmd_merge, shell=True, stdin=p1.stdout)
    p1.stdout.close()
    p2.communicate()
    return output_file

def merge_peaks_with_bedtools(input_files, output_file):
    """Merge peaks using bedtools merge with proper sorting."""
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    
    sorted_files = []
    for f in input_files:
        sorted_file = f"{f}.sorted"
        cmd_sort = f"bedtools sort -i {f} > {sorted_file}"
        subprocess.run(cmd_sort, shell=True, check=True)
        sorted_files.append(sorted_file)
    
    cat_file = f"{output_file}.cat"
    cmd_cat = f"cat {' '.join(sorted_files)} > {cat_file}"
    subprocess.run(cmd_cat, shell=True, check=True)
    
    cat_sorted = f"{cat_file}.sorted"
    cmd_sort_cat = f"bedtools sort -i {cat_file} > {cat_sorted}"
    subprocess.run(cmd_sort_cat, shell=True, check=True)
    
    cmd_merge = f"bedtools merge -i {cat_sorted} > {output_file}"
    subprocess.run(cmd_merge, shell=True, check=True)
    
    for f in sorted_files + [cat_file, cat_sorted]:
        try:
            os.remove(f)
        except FileNotFoundError:
            pass

def generate_stage_specific_counts(output_dir):
    """Generate OCR counts for stage-specific merged peaks (TXT and CSV)."""
    merged_peak_files = glob.glob(os.path.join(output_dir, '*_combined_peaks.bed'))
    
    if not merged_peak_files:
        print(f"No merged peak files found in: {output_dir}")
        return
    
    counts_file_txt = os.path.join(output_dir, "stage_specific_OCR_counts.txt")
    counts_file_csv = os.path.join(output_dir, "stage_peak_counts.csv")
    
    with open(counts_file_txt, 'w') as txt, open(counts_file_csv, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        txt.write("Stage\t# OCR (merged peaks)\tFile\n")
        writer.writerow(["Stage", "# OCR (merged peaks)", "File"])
        
        for filepath in merged_peak_files:
            stage = os.path.basename(filepath).replace('_combined_peaks.bed', '')
            peak_count = count_lines_in_file(filepath)
            txt.write(f"{stage}\t{peak_count}\t{os.path.basename(filepath)}\n")
            writer.writerow([stage, peak_count, os.path.basename(filepath)])
    
    print(f"Stage-specific OCR counts saved to:\n- {counts_file_txt}\n- {counts_file_csv}")

def main():
    directory = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_stringent"
    #directory = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC_peaks/narrowPeaks_raw"

    output_dir = os.path.join(directory, "stage-specific")

    # Find all .bed files recursively
    #peak_files = glob.glob(os.path.join(directory, '**/*_ncOCR.bed'), recursive=True)
    peak_files = glob.glob(os.path.join(directory, '**/*_peaks.narrowPeak'), recursive=True)

    

    if not peak_files:
        print(f"No .bed files found in: {directory}")
        return

    stage_files = defaultdict(list)
    stage_replicate_tracker = defaultdict(list)  # track replicates per stage

    for filepath in peak_files:
        stage, replicate = extract_stage_and_replicate(filepath)

        # Merge individual replicate
        merged_file = merge_individual_replicate(filepath)

        # Count peaks
        peak_count = count_lines_in_file(merged_file)

        # Store for downstream steps
        stage_files[stage].append(merged_file)
        stage_replicate_tracker[stage].append((replicate, peak_count, os.path.basename(merged_file)))

    # Write replicate-level CSV
    rep_counts_csv = os.path.join(directory, "replicate_peak_counts.csv")
    with open(rep_counts_csv, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(["Stage", "Replicate", "# OCR (merged)", "File"])
        for stage, rep_entries in stage_replicate_tracker.items():
            if len(rep_entries) == 1:
                _, peak_count, filename = rep_entries[0]
                writer.writerow([stage, "", peak_count, filename])
            else:
                for replicate, peak_count, filename in rep_entries:
                    full_replicate = f"{stage}_{replicate}"  # Combine stage + replicate
                    writer.writerow([stage, full_replicate, peak_count, filename])

    print(f"\nReplicate peak counts saved to: {rep_counts_csv}")

    # Merge replicates for each stage
    print("\nMerging peaks by stage:")
    for stage, files in stage_files.items():
        output_file = os.path.join(output_dir, f"{stage}_combined_peaks.bed")
        print(f"\nProcessing {len(files)} replicate(s) for stage '{stage}':")
        for f in files:
            print(f"- {os.path.basename(f)}")
        merge_peaks_with_bedtools(files, output_file)
        print(f"Saved merged peaks to: {output_file}")

    # Write stage-level summary (CSV + TXT)
    generate_stage_specific_counts(output_dir)
    print("\nAll stages processed.")

if __name__ == "__main__":
    main()
