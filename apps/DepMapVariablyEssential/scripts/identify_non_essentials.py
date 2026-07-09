import os
import pandas as pd
from shared_utils.python.config_loader import load_config
from apps.DepMapVariablyEssential.modules.ground_truth import identify_common_non_essentials

def main():
    cfg = load_config()
    
    # Load AchillesNonessentialControls from 25Q3
    controls_path = "/Users/alichegini/Desktop/NGC6543Beta/data/raw/depmap25q3/AchillesNonessentialControls.csv"
    if not os.path.exists(controls_path):
        print(f"Error: Controls file not found at {controls_path}")
        return
        
    controls_df = pd.read_csv(controls_path)
    controls_full = set(controls_df['Gene'].tolist())
    # Clean version (just symbol)
    controls_symbols = set(g.split(' ')[0] for g in controls_df['Gene'].tolist())
    
    print("======================================================================")
    print("DEPMAP COMMON NON-ESSENTIAL GENES IDENTIFICATION & CROSS-VALIDATION")
    print(f"Loaded {len(controls_full)} gold-standard non-essential controls from 25Q3.")
    print("======================================================================\n")
    
    for release in ['DEPMAP25Q3', 'DEPMAP26Q1']:
        print(f"Processing {release}...")
        
        # Identify common non-essentials using default parameters from config
        identified_genes_full = identify_common_non_essentials(release=release)
        identified_symbols = [g.split(' ')[0] for g in identified_genes_full]
        
        # Full name matching intersection & difference
        intersection_full = set(identified_genes_full).intersection(controls_full)
        diff_identified_only_full = set(identified_genes_full) - controls_full
        diff_controls_only_full = controls_full - set(identified_genes_full)
        
        # Base symbol matching intersection & difference
        intersection_symbols = set(identified_symbols).intersection(controls_symbols)
        diff_identified_only_symbols = set(identified_symbols) - controls_symbols
        diff_controls_only_symbols = controls_symbols - set(identified_symbols)
        
        print(f"\n--- Results for {release} ---")
        print(f"Identified common non-essential genes: {len(identified_genes_full)}")
        print(f"Overlap with gold-standard controls (exact name): {len(intersection_full)} / {len(controls_full)} ({len(intersection_full)/len(controls_full)*100:.2f}%)")
        print(f"Overlap with gold-standard controls (symbol only): {len(intersection_symbols)} / {len(controls_symbols)} ({len(intersection_symbols)/len(controls_symbols)*100:.2f}%)")
        
        print("\nExamples of intersecting genes (first 10):")
        print(", ".join(list(intersection_full)[:10]))
        
        print("\nExamples of identified genes NOT in gold-standard (first 10):")
        print(", ".join(list(diff_identified_only_full)[:10]))
        
        print("\nExamples of gold-standard genes NOT identified (first 10):")
        print(", ".join(list(diff_controls_only_full)[:10]))
        print("----------------------------------------------------------------------\n")

if __name__ == '__main__':
    main()
