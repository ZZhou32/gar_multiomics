#!/usr/bin/env python3
"""
chain_synteny.py

Reads a CSV mapping zebrafish genes to blocks and a GTF file, then
identifies chains of neighboring genes (adjacent in the zebrafish
genome ordering) within each block to report syntenic stretches.

Usage:
  python3 scripts/chain_synteny.py \
    --blocks input/zebrafish_scorpios_blocks.csv \
    --gtf path/to/zebrafish.gtf \
    --out chains.csv

"""
import argparse
import csv
import re
from collections import defaultdict
import sys
import gzip


def normalize_col(name):
    return re.sub(r"[^a-z0-9]","", name.lower())


def parse_gtf_attributes(attr_text):
    attrs = {}
    for part in attr_text.strip().split(';'):
        if not part.strip():
            continue
        if '"' in part:
            k, v = part.strip().split(' ', 1)
            v = v.strip().strip('"')
            attrs[k] = v
        else:
            if ' ' in part:
                k, v = part.strip().split(' ', 1)
                attrs[k] = v
    return attrs


def read_gtf(gtf_path):
    gene_info = {}  # gene_id -> (chrom, start, end, strand)
    chrom_genes = defaultdict(list)  # chrom -> list of (start, gene_id)
    opener = gzip.open if gtf_path.endswith('.gz') else open
    with opener(gtf_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs = cols
            if feature != 'gene':
                continue
            attrs_d = parse_gtf_attributes(attrs)
            gene_id = attrs_d.get('gene_id') or attrs_d.get('geneID') or attrs_d.get('gene')
            gene_name = attrs_d.get('gene_name') or attrs_d.get('gene_name')
            if not gene_id:
                # try to find ENS* pattern in attributes
                m = re.search(r'(ENS[A-Z0-9]+\d+)', attrs)
                gene_id = m.group(1) if m else None
            if not gene_id:
                continue
            s = int(start)
            e = int(end)
            gene_info[gene_id] = (chrom, s, e, strand)
            chrom_genes[chrom].append((s, gene_id))
    # sort chrom genes by start to get genome order
    chrom_order = {}
    for chrom, lst in chrom_genes.items():
        lst.sort()
        chrom_order[chrom] = [g for (_, g) in lst]
    return gene_info, chrom_order


def read_blocks_csv(blocks_csv):
    block_map = defaultdict(list)  # block_name -> list of gene_ids
    with open(blocks_csv) as f:
        reader = csv.DictReader(f)
        # map column names
        cols = {normalize_col(c): c for c in reader.fieldnames}
        # find likely keys
        block_key = None
        gene_key = None
        for knorm, orig in cols.items():
            if 'block' in knorm and 'zebrafish' in knorm:
                block_key = orig
            if 'gene' in knorm and ('zebrafish' in knorm or 'ens' in knorm):
                gene_key = orig
        # fallback guesses
        if not block_key:
            for k in reader.fieldnames:
                if 'block' in k.lower():
                    block_key = k
                    break
        if not gene_key:
            for k in reader.fieldnames:
                if 'gene' in k.lower():
                    gene_key = k
                    break
        if not block_key or not gene_key:
            raise SystemExit('Could not detect block or gene columns in CSV')
        for row in reader:
            blk = row[block_key].strip()
            gid = row[gene_key].strip()
            if gid:
                block_map[blk].append(gid)
    return block_map


def find_chains_for_block(block_genes, gene_info, chrom_order, min_len=2):
    # block_genes: list of gene_ids (may be on different chroms)
    chains = []
    # group by chromosome
    by_chrom = defaultdict(list)
    for g in block_genes:
        if g in gene_info:
            chrom = gene_info[g][0]
            by_chrom[chrom].append(g)
    for chrom, genes in by_chrom.items():
        order = chrom_order.get(chrom, [])
        # build index mapping
        idx_map = {g: i for i, g in enumerate(order)}
        indices = sorted([idx_map[g] for g in genes if g in idx_map])
        if not indices:
            continue
        # find consecutive runs where diff == 1
        run = [indices[0]]
        for a, b in zip(indices, indices[1:]):
            if b - a == 1:
                run.append(b)
            else:
                if len(run) >= min_len:
                    chains.append((chrom, [order[i] for i in run]))
                run = [b]
        if len(run) >= min_len:
            chains.append((chrom, [order[i] for i in run]))
    return chains


def main():
    p = argparse.ArgumentParser(description='Chain neighboring zebrafish genes per block')
    p.add_argument('--blocks', required=True, help='CSV mapping blocks to zebrafish genes')
    p.add_argument('--gtf', required=True, help='Zebrafish GTF file (genes)')
    p.add_argument('--out', default='chains.csv', help='Output CSV for chains')
    p.add_argument('--min-len', type=int, default=2, help='Minimum genes in chain')
    args = p.parse_args()

    print('Reading GTF...')
    gene_info, chrom_order = read_gtf(args.gtf)
    print(f'Parsed {len(gene_info)} genes from GTF')

    print('Reading blocks CSV...')
    block_map = read_blocks_csv(args.blocks)
    print(f'Found {len(block_map)} blocks in CSV')

    missing = set()
    out_rows = []
    for blk, genes in block_map.items():
        # detect missing genes
        for g in genes:
            if g not in gene_info:
                missing.add(g)
        chains = find_chains_for_block(genes, gene_info, chrom_order, min_len=args.min_len)
        for chrom, chain_genes in chains:
            start_gid = chain_genes[0]
            end_gid = chain_genes[-1]
            start_coord = gene_info[start_gid][1]
            end_coord = gene_info[end_gid][2]
            out_rows.append({
                'block': blk,
                'chrom': chrom,
                'start_gene': start_gid,
                'end_gene': end_gid,
                'gene_count': len(chain_genes),
                'start_coord': start_coord,
                'end_coord': end_coord,
                'genes': ';'.join(chain_genes),
            })

    # write output
    with open(args.out, 'w', newline='') as f:
        fieldnames = ['block','chrom','start_gene','end_gene','gene_count','start_coord','end_coord','genes']
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in out_rows:
            writer.writerow(r)

    print(f'Wrote {len(out_rows)} chains to {args.out}')
    if missing:
        print(f'{len(missing)} gene IDs were not found in GTF. Sample: {list(missing)[:5]}')


if __name__ == '__main__':
    main()
