import os
import argparse
import pandas as pd
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import argrelextrema
import warnings
from shared_utils.python.config_loader import load_config, get_default_release, require_release_data

warnings.filterwarnings('ignore')

def main():
    parser = argparse.ArgumentParser(description="Cross-validate pan-dependent gene inference.")
    parser.add_argument('--dataset', type=str, default=None,
                        help="Dataset version (e.g. DEPMAP25Q3, DEPMAP26Q1). "
                             "Defaults to GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE.")
    args = parser.parse_args()

    dataset_version = args.dataset or get_default_release()
    dataset_key = dataset_version.upper()
    
    print(f"Loading global configuration for {dataset_version}...")
    cfg = load_config()
    
    dir_key = f"DATA_RAW_{dataset_key}"
    if dir_key not in cfg['DIRECTORIES'] or dataset_key not in cfg['DATASETS']:
        raise ValueError(f"Dataset version '{dataset_version}' is not configured in global_settings.yaml")

    require_release_data(dataset_key, cfg)
    raw_dir = cfg['DIRECTORIES'][dir_key]
    
    effect_path = os.path.join(raw_dir, cfg['DATASETS'][dataset_key]['FILES']['CRISPR_GENE_EFFECT'])
    gt_path = os.path.join(raw_dir, cfg['DATASETS'][dataset_key]['FILES']['CRISPR_INFERRED_COMMON_ESSENTIALS'])
    
    print(f"Loading Gene Effect data from {effect_path}...")
    effect = pd.read_csv(effect_path, index_col=0)
    
    print(f"Loading Ground Truth essentials from {gt_path}...")
    ground_truth = pd.read_csv(gt_path)['Essentials'].values
    gt_set = set(ground_truth)

    print("Inferring pan-dependent genes using module logic...")
    from apps.DepMapVariablyEssential.modules.ground_truth import infer_common_essentials
    my_essentials = infer_common_essentials(effect_df=effect, dataset_version=dataset_version)
    my_set = set(my_essentials)

    # Cross-validate
    intersection = gt_set & my_set
    only_gt = gt_set - my_set
    only_my = my_set - gt_set

    print("\n" + "="*50)
    print("CROSS-VALIDATION RESULTS")
    print("="*50)
    print(f"Total Ground Truth (DepMap) pan-dependent genes: {len(gt_set)}")
    print(f"Total Calculated pan-dependent genes:            {len(my_set)}")
    print(f"Intersection (Exact Matches):                    {len(intersection)}")
    print(f"False Negatives (In DepMap, not in ours):        {len(only_gt)}")
    print(f"False Positives (In ours, not in DepMap):        {len(only_my)}")
    print("="*50)
    
    if len(only_gt) > 0:
        print("\nGenes only in DepMap ground truth:")
        print(sorted(list(only_gt)))
        
    if len(only_my) > 0:
        print("\nGenes only in our calculation:")
        print(sorted(list(only_my)))

if __name__ == "__main__":
    main()
