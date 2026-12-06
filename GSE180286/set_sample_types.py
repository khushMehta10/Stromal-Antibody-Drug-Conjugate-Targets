#!/usr/bin/env python3
"""
Set the sample_type labels in the GSE180286 h5ad file
=====================================================
Sets the sample_type column:
- Labels PRIMARY samples as 'primary'
- Labels LYMPH NODE samples as 'metastatic'

Dataset: GSE180286
- 5 patients (P1-P5)
- 15 samples: 5 primary + 10 lymph nodes (2 per patient)
"""

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem, write_elem
from pathlib import Path

# Primary breast cancer GSM IDs (should be 'primary')
PRIMARY_GSMS = {
    'GSM5457199',  # P1-primary
    'GSM5457202',  # P2-primary
    'GSM5457205',  # P3-primary
    'GSM5457208',  # P4-primary
    'GSM5457211',  # P5-primary
}

# Lymph node GSM IDs (should be 'metastatic')
LYMPH_NODE_GSMS = {
    'GSM5457200',  # P1-lymph node 1
    'GSM5457201',  # P1-lymph node 2
    'GSM5457203',  # P2-lymph node 1
    'GSM5457204',  # P2-lymph node 2
    'GSM5457206',  # P3-lymph node 1
    'GSM5457207',  # P3-lymph node 2
    'GSM5457209',  # P4-lymph node 1
    'GSM5457210',  # P4-lymph node 2
    'GSM5457212',  # P5-lymph node 1
    'GSM5457213',  # P5-lymph node 2
}

def patch_h5ad():
    """Set each cell's sample_type from its GSM ID"""
    
    print("="*80)
    print("SETTING SAMPLE TYPES IN THE GSE180286 H5AD FILE")
    print("="*80)
    
    h5ad_path = Path('./data/dataset.h5ad')
    
    if not h5ad_path.exists():
        print(f"\nERROR: {h5ad_path} not found! Run this script from the GSE180286 folder.")
        return False
    
    print(f"\nFile: {h5ad_path.absolute()}")
    print(f"   Size: {h5ad_path.stat().st_size / 1024**3:.2f} GB")
    
    # Create backup
    backup_path = h5ad_path.parent / f"{h5ad_path.stem}_backup{h5ad_path.suffix}"
    
    if not backup_path.exists():
        print(f"\nCreating backup: {backup_path.name}")
        import shutil
        shutil.copy2(h5ad_path, backup_path)
        print("   Backup created")
    else:
        print(f"\nBackup already exists: {backup_path.name}")
    
    # Read only the cell metadata (obs), set sample_type from gsm_id and write obs
    # back. The expression matrix is not loaded.
    print("\nLoading metadata...")

    with h5py.File(h5ad_path, 'r+') as f:
        obs = read_elem(f['obs'])
        gsm_ids = obs['gsm_id'].astype(str)

        unknown = sorted(set(gsm_ids) - PRIMARY_GSMS - LYMPH_NODE_GSMS)
        if unknown:
            print(f"\nERROR: GSM IDs not in the primary or lymph-node lists: {unknown}")
            return False

        labels = np.where(gsm_ids.isin(PRIMARY_GSMS), 'primary', 'metastatic')
        obs['sample_type'] = pd.Categorical(labels, categories=['metastatic', 'primary'])
        write_elem(f, 'obs', obs)

    print(f"   Set {int((labels == 'primary').sum()):,} cells to 'primary'")
    print(f"   Set {int((labels == 'metastatic').sum()):,} cells to 'metastatic'")

    # Show summary by GSM
    counts = gsm_ids.value_counts()
    print("\nUpdated samples:")
    print("\n   PRIMARY SAMPLES:")
    for gsm in sorted(PRIMARY_GSMS):
        if gsm in counts:
            print(f"   {gsm} ({gsm_to_patient(gsm)}): {counts[gsm]:,} cells → primary")

    print("\n   METASTATIC SAMPLES (Lymph Nodes):")
    for gsm in sorted(LYMPH_NODE_GSMS):
        if gsm in counts:
            print(f"   {gsm} ({gsm_to_patient(gsm)}): {counts[gsm]:,} cells → metastatic")

    print("\n" + "="*80)
    print("SAMPLE TYPES SET")
    print("="*80)
    
    print(f"\nModified: {h5ad_path}")
    print(f"Backup: {backup_path}")
    
    print("\nNext step: python run_GSE180286.py")
    
    return True


def gsm_to_patient(gsm):
    """Convert GSM ID to patient label"""
    gsm_to_patient_map = {
        'GSM5457199': 'P1-primary',
        'GSM5457200': 'P1-LN1',
        'GSM5457201': 'P1-LN2',
        'GSM5457202': 'P2-primary',
        'GSM5457203': 'P2-LN1',
        'GSM5457204': 'P2-LN2',
        'GSM5457205': 'P3-primary',
        'GSM5457206': 'P3-LN1',
        'GSM5457207': 'P3-LN2',
        'GSM5457208': 'P4-primary',
        'GSM5457209': 'P4-LN1',
        'GSM5457210': 'P4-LN2',
        'GSM5457211': 'P5-primary',
        'GSM5457212': 'P5-LN1',
        'GSM5457213': 'P5-LN2',
    }
    return gsm_to_patient_map.get(gsm, 'Unknown')


if __name__ == "__main__":
    success = patch_h5ad()
    
    if success:
        print("\nAll done.")
