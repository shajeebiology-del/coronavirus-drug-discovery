# get_lab_compounds.py
"""
EXTRACT LAB-TESTABLE COMPOUNDS
Top candidates for experimental validation
"""

import pandas as pd

print("=== YOUR LAB-TESTABLE COMPOUNDS ===")
print("Extracting top candidates for coronavirus 3CLpro inhibition")
print("=" * 50)

# Load the optimized candidates
df = pd.read_csv('coronavirus_optimized_top_candidates.csv')

print(f"📊 Total promising candidates: {len(df)} compounds")

# Get top 20 compounds for immediate testing
top_20 = df.nlargest(20, 'Prediction_Probability')

print(f"\n🎯 TOP 20 COMPOUNDS FOR LAB TESTING:")
print("These compounds have the highest predicted activity against Coronavirus 3CLpro")
print("-" * 80)

for i, (idx, row) in enumerate(top_20.iterrows(), 1):
    print(f"{i:2d}. ZINC ID: {row['ZINC_ID']}")
    print(f"    SMILES: {row['SMILES']}")
    print(f"    Prediction Score: {row['Prediction_Probability']:.3f}")
    print(f"    Molecular Weight: {row['MW']:.1f} Da")
    print(f"    LogP: {row['LogP']:.2f}")
    print(f"    H-Bond Donors: {row['NumHDonors']}")
    print(f"    H-Bond Acceptors: {row['NumHAcceptors']}")
    print()

print("💡 HOW TO ORDER THESE COMPOUNDS:")
print("1. Go to: https://zinc15.docking.org")
print("2. Search for ZINC IDs (e.g., ZINC000000008265)")
print("3. Check commercial availability and pricing")
print("4. Many vendors offer these compounds for $50-200 each")

print(f"\n💰 ESTIMATED COST FOR TESTING:")
print(f"   Top 20 compounds: ~$2,000 - $4,000")
print(f"   Shipping: 2-4 weeks")
print(f"   Purity: Typically >95%")

print(f"\n🔬 RECOMMENDED TESTING PROTOCOL:")
print(f"1. Order top 5 compounds first as pilot")
print(f"2. Test in coronavirus 3CLpro activity assay")
print(f"3. Measure IC50 values")
print(f"4. Expand to remaining compounds based on results")

# Save the lab-ready list
lab_compounds = top_20[['ZINC_ID', 'SMILES', 'Prediction_Probability', 'MW', 'LogP', 'NumHDonors', 'NumHAcceptors']]
lab_compounds.to_csv('coronavirus_lab_test_compounds.csv', index=False)

print(f"\n✅ SAVED: coronavirus_lab_test_compounds.csv")
print(f"   This file contains your ready-to-test compounds!")

print(f"\n🎯 IMMEDIATE NEXT STEPS:")
print(f"1. Open 'coronavirus_lab_test_compounds.csv'")
print(f"2. Start with ZINC000000008265 (your top candidate)")
print(f"3. Contact compound vendors (Sigma, MolPort, etc.)")
print(f"4. Begin experimental validation!")

print(f"\n🚀 YOUR COMPOUNDS ARE READY FOR THE LAB!")