#!/usr/bin/env python3
"""
Coronavirus Target Search Script
Following Data Professor's approach
"""

import pandas as pd
from chembl_webresource_client.new_client import new_client

def main():
    print("=== Coronavirus Target Search ===")
    
    # Search for coronavirus targets
    target = new_client.target
    target_query = target.search('coronavirus')
    targets = pd.DataFrame.from_dict(target_query)
    
    print(f"Found {len(targets)} coronavirus targets")
    print("\nFirst few targets:")
    print(targets[['target_chembl_id', 'pref_name', 'organism']].head())
    
    # Save targets
    targets.to_csv('../data/raw/coronavirus_targets.csv', index=False)
    print("\nTargets saved to data/raw/coronavirus_targets.csv")
    
    # Focus on 3C-like proteinase
    selected_target = 'CHEMBL3927'
    print(f"\nFocusing on target: {selected_target}")
    
    # Get bioactivity data
    activity = new_client.activity
    res = activity.filter(target_chembl_id=selected_target).filter(standard_type="IC50")
    df = pd.DataFrame.from_dict(res)
    
    print(f"Found {len(df)} bioactivity records")
    
    # Save raw data
    df.to_csv('../data/raw/coronavirus_3cl_proteinase_bioactivity_raw.csv', index=False)
    print("Raw bioactivity data saved")

if __name__ == "__main__":
    main()
