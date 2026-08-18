
import csv
from collections import defaultdict

from pexpect import EOF

# Read the CSV file
csv_file = '/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/paralog_CDS/input/zebrafish_scorpios_blocks.csv'

# Dictionary to store positions for each zebrafish block
zebrafish_blocks = defaultdict(list)

with open(csv_file, 'r') as f:
    reader = csv.DictReader(f)
    for row in reader:
        block_name = row['Zebrafish blocks name']
        gene_regions = row['Zebrafish gene regions']
        zebrafish_blocks[block_name].append(gene_regions)

# Process each zebrafish block to find chained positions
print("Zebrafish Block | Chained Position | Gene Count")
print("-" * 70)

for block_name in sorted(zebrafish_blocks.keys()):
    regions = zebrafish_blocks[block_name]
    
    # Parse all positions
    all_positions = []
    chromosomes = set()
    
    for region in regions:
        # Example: chr25:20,021,812-20,029,433
        parts = region.split(':')
        chrom = parts[0]
        chromosomes.add(chrom)
        
        pos_parts = parts[1].split('-')
        start = int(pos_parts[0].replace(',', ''))
        end = int(pos_parts[1].replace(',', ''))
        
        all_positions.append((start, end))
    
    # Find min start and max end
    min_start = min(pos[0] for pos in all_positions)
    max_end = max(pos[1] for pos in all_positions)
    
    # Format with commas
    chrom = list(chromosomes)[0]
    chained_position = f"{chrom}:{min_start:,}-{max_end:,}"
    
    print(f"{block_name:35} | {chained_position:25} | {len(regions):2}")
