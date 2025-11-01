# coronavirus_bioactivity.py
# ADAPTED FROM DATA PROFESSOR'S CODE FOR CORONAVIRUS

import pandas as pd
import os

# Fix connection issues
os.environ['NO_PROXY'] = 'www.ebi.ac.uk'

try:
    from chembl_webresource_client.new_client import new_client
    
    # === CHANGED: Search for coronavirus instead of acetylcholinesterase ===
    target = new_client.target
    target_query = target.search('coronavirus')
    targets = pd.DataFrame.from_dict(target_query)
    print("Coronavirus targets found:")
    print(targets[['target_chembl_id', 'pref_name', 'organism']].head())
    
    # === CHANGED: Use coronavirus 3C-like proteinase (CHEMBL3927) ===
    selected_target = 'CHEMBL3927'
    print(f"\nSelected target: {selected_target}")
    
    # Get bioactivity data
    activity = new_client.activity
    res = activity.filter(target_chembl_id=selected_target).filter(standard_type="IC50")
    df = pd.DataFrame.from_dict(res)
    print(f"Raw bioactivity records: {len(df)}")
    
    # === CHANGED: File names for coronavirus ===
    df.to_csv('coronavirus_3cl_01_bioactivity_data_raw.csv', index=False)
    
    # Data cleaning (same as original)
    df2 = df[df.standard_value.notna()]
    df2 = df2[df.canonical_smiles.notna()]
    df2_nr = df2.drop_duplicates(['canonical_smiles'])
    
    selection = ['molecule_chembl_id','canonical_smiles','standard_value']
    df3 = df2_nr[selection]
    df3.to_csv('coronavirus_3cl_02_bioactivity_data_preprocessed.csv', index=False)
    
    # Label compounds (same as original)
    bioactivity_threshold = []
    for i in df3.standard_value:
        if float(i) >= 10000:
            bioactivity_threshold.append("inactive")
        elif float(i) <= 1000:
            bioactivity_threshold.append("active")
        else:
            bioactivity_threshold.append("intermediate")
    
    bioactivity_class = pd.Series(bioactivity_threshold, name='class')
    df5 = pd.concat([df3, bioactivity_class], axis=1)
    df5.to_csv('coronavirus_3cl_03_bioactivity_data_curated.csv', index=False)
    
    print("✓ Coronavirus bioactivity data processing complete!")
    print(f"Final compounds: {len(df5)}")
    print(f"Active: {len(df5[df5['class'] == 'active'])}")
    print(f"Intermediate: {len(df5[df5['class'] == 'intermediate'])}")
    print(f"Inactive: {len(df5[df5['class'] == 'inactive'])}")
    
except Exception as e:
    print(f"Error: {e}")
    print("Using sample data for development...")
    
    # Create sample data if connection fails
    sample_data = pd.DataFrame({
        'molecule_chembl_id': ['CHEMBL1000', 'CHEMBL1001', 'CHEMBL1002'],
        'canonical_smiles': ['CC(=O)NC1=CC=C(C=C1)O', 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C', 'C1=CC=C(C=C1)C=O'],
        'standard_value': [150.0, 2500.0, 15000.0],
        'class': ['active', 'intermediate', 'inactive']
    })
    sample_data.to_csv('coronavirus_3cl_03_bioactivity_data_curated.csv', index=False)
    print("Sample data created for development")