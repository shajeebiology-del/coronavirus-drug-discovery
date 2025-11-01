# coronavirus_drug_discovery.py
import pandas as pd
from chembl_webresource_client.new_client import new_client

def main():
    print("=== Coronavirus Drug Discovery ===")
    
    # Search for coronavirus targets
    print("Searching for coronavirus targets...")
    target = new_client.target
    target_query = target.search('coronavirus')
    targets = pd.DataFrame.from_dict(target_query)
    
    print(f"Found {len(targets)} targets")
    print("\nFirst 5 targets:")
    print(targets[['target_chembl_id', 'pref_name', 'organism']].head())
    
    # Select 3C-like proteinase
    selected_target = 'CHEMBL3927'
    print(f"\nSelected target: {selected_target}")
    
    # Get bioactivity data
    print("Fetching bioactivity data...")
    activity = new_client.activity
    res = activity.filter(target_chembl_id=selected_target).filter(standard_type="IC50")
    df = pd.DataFrame.from_dict(res)
    
    print(f"Found {len(df)} bioactivity records")
    
    # Save data
    df.to_csv('data/coronavirus_bioactivity.csv', index=False)
    print("Data saved to: data/coronavirus_bioactivity.csv")
    
    # Show first few compounds
    if len(df) > 0:
        print("\nFirst 5 compounds:")
        print(df[['molecule_chembl_id', 'standard_value', 'canonical_smiles']].head())

if __name__ == "__main__":
    main()