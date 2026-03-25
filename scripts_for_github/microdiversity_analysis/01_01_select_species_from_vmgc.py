#!/usr/bin/env python3
"""
Select species from VMGC abundance matrix for inStrain analysis.

Selection criteria:
- Prevalence >= 10 samples (abundance >= 0.1% in a sample counts as present)
- OR max_abundance >= 10%

Input: VMGC prokaryote+fungal relative abundance matrix
Output: List of selected SGBs with metadata
"""

import pandas as pd
import numpy as np
import os
import re
from pathlib import Path
from datetime import datetime

# Configuration
VMGC_ABUNDANCE_FILE = "/home/data2/fangcong2/Cos_cohord/result/vmgc_analysis/data/vmgc_prokaryote_fungal_relabun.csv"
VMGC_GENOME_DIR = "/home/data/fangcong/cpg/ref/VMGC/VMGC_prokaryote_SGB_genomes"
OUTPUT_DIR = "/home/data2/fangcong2/Cos_cohord/microdiversity_analysis/ref"

# Selection thresholds
PREVALENCE_THRESHOLD = 10  # minimum number of samples
ABUNDANCE_THRESHOLD = 0.001  # 0.1% to count as present
MAX_ABUNDANCE_THRESHOLD = 0.10  # 10% max abundance

def parse_sgb_id(taxon_kingdom):
    """Extract SGB ID from taxon_kingdom format: SGB###:Species_name|Kingdom"""
    match = re.match(r'(SGB\d+):', taxon_kingdom)
    if match:
        return match.group(1)
    return None

def parse_species_name(taxon_kingdom):
    """Extract species name from taxon_kingdom format"""
    match = re.match(r'SGB\d+:([^|]+)\|', taxon_kingdom)
    if match:
        return match.group(1)
    return None

def parse_kingdom(taxon_kingdom):
    """Extract kingdom from taxon_kingdom format"""
    match = re.search(r'\|(\w+)$', taxon_kingdom)
    if match:
        return match.group(1)
    return None

def main():
    print(f"=== VMGC Species Selection for inStrain ===")
    print(f"Timestamp: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print()
    
    # Load abundance matrix
    print(f"Loading abundance matrix: {VMGC_ABUNDANCE_FILE}")
    df = pd.read_csv(VMGC_ABUNDANCE_FILE)
    print(f"  Total taxa: {len(df)}")
    print(f"  Total samples: {len(df.columns) - 1}")
    
    # Parse SGB information
    df['sgb_id'] = df['taxon_kingdom'].apply(parse_sgb_id)
    df['species_name'] = df['taxon_kingdom'].apply(parse_species_name)
    df['kingdom'] = df['taxon_kingdom'].apply(parse_kingdom)
    
    # Get sample columns (all except metadata columns)
    sample_cols = [c for c in df.columns if c not in ['taxon_kingdom', 'sgb_id', 'species_name', 'kingdom']]
    
    # Calculate prevalence and max abundance
    abundance_matrix = df[sample_cols].values
    df['prevalence'] = np.sum(abundance_matrix >= ABUNDANCE_THRESHOLD, axis=1)
    df['max_abundance'] = np.max(abundance_matrix, axis=1)
    df['mean_abundance'] = np.mean(abundance_matrix, axis=1)
    
    # Filter to prokaryotes only (for inStrain)
    prokaryotes = df[df['kingdom'] == 'Prokaryote'].copy()
    print(f"  Prokaryotic taxa: {len(prokaryotes)}")
    
    # Apply selection criteria
    selected = prokaryotes[
        (prokaryotes['prevalence'] >= PREVALENCE_THRESHOLD) | 
        (prokaryotes['max_abundance'] >= MAX_ABUNDANCE_THRESHOLD)
    ].copy()
    
    print(f"\n=== Selection Results ===")
    print(f"  Selected by prevalence (>={PREVALENCE_THRESHOLD} samples): {sum(prokaryotes['prevalence'] >= PREVALENCE_THRESHOLD)}")
    print(f"  Selected by max abundance (>={MAX_ABUNDANCE_THRESHOLD*100}%): {sum(prokaryotes['max_abundance'] >= MAX_ABUNDANCE_THRESHOLD)}")
    print(f"  Total selected (union): {len(selected)}")
    
    # Check genome availability
    available_genomes = []
    missing_genomes = []
    
    for _, row in selected.iterrows():
        sgb_id = row['sgb_id']
        genome_path = os.path.join(VMGC_GENOME_DIR, f"{sgb_id}.fa")
        if os.path.exists(genome_path):
            available_genomes.append(sgb_id)
        else:
            missing_genomes.append(sgb_id)
    
    print(f"\n=== Genome Availability ===")
    print(f"  Available in VMGC: {len(available_genomes)}")
    print(f"  Missing from VMGC: {len(missing_genomes)}")
    
    # Save results
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    # Save selected species list
    selected_file = os.path.join(OUTPUT_DIR, "species_for_instrain.txt")
    with open(selected_file, 'w') as f:
        for sgb_id in available_genomes:
            f.write(f"{sgb_id}\n")
    print(f"\nSaved species list: {selected_file}")
    
    # Save detailed metadata
    metadata_file = os.path.join(OUTPUT_DIR, "species_metadata.csv")
    selected['genome_available'] = selected['sgb_id'].isin(available_genomes)
    selected[['sgb_id', 'species_name', 'kingdom', 'prevalence', 'max_abundance', 
              'mean_abundance', 'genome_available']].to_csv(metadata_file, index=False)
    print(f"Saved metadata: {metadata_file}")
    
    # Print top species by prevalence
    print(f"\n=== Top 20 Species by Prevalence ===")
    top_prev = selected.nlargest(20, 'prevalence')[['sgb_id', 'species_name', 'prevalence', 'max_abundance']]
    print(top_prev.to_string(index=False))
    
    print(f"\n=== Selection Complete ===")

if __name__ == "__main__":
    main()

