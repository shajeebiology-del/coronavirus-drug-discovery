# coronavirus_experimental_plan.py
"""
Experimental Validation Plan for Top Candidates
"""

import pandas as pd
import numpy as np

print("=== EXPERIMENTAL VALIDATION PLAN ===")
print("Target: Coronavirus 3C-like Proteinase (CHEMBL3927)")
print("=" * 50)

# Load optimized candidates
df = pd.read_csv('coronavirus_optimized_top_candidates.csv')

print(f"📊 Candidate Pool: {len(df)} compounds")

# Categorize candidates by prediction confidence
df['Confidence_Level'] = pd.cut(df['Prediction_Probability'], 
                               bins=[0, 0.4, 0.5, 1.0],
                               labels=['Low', 'Medium', 'High'])

# Analysis by confidence level
confidence_summary = df.groupby('Confidence_Level').agg({
    'ZINC_ID': 'count',
    'Prediction_Probability': ['mean', 'min', 'max'],
    'MW': 'mean',
    'LogP': 'mean'
}).round(3)

print("\n🎯 CANDIDATES BY CONFIDENCE LEVEL:")
print(confidence_summary)

# Prioritization strategy
high_confidence = df[df['Confidence_Level'] == 'High']
medium_confidence = df[df['Confidence_Level'] == 'Medium']

print(f"\n🔬 EXPERIMENTAL PRIORITIZATION:")
print(f"Phase 1 (High Confidence): {len(high_confidence)} compounds")
print(f"Phase 2 (Medium Confidence): {len(medium_confidence)} compounds")
print(f"Phase 3 (Low Confidence): {len(df[df['Confidence_Level'] == 'Low'])} compounds")

# Generate purchase/synthesis list
print(f"\n💊 TOP 20 CANDIDATES FOR EXPERIMENTAL TESTING:")
top_20 = df.nlargest(20, 'Prediction_Probability')[['ZINC_ID', 'SMILES', 'Prediction_Probability', 'MW', 'LogP']]
print(top_20.to_string(index=False))

# Save experimental plan
experimental_plan = df.nlargest(50, 'Prediction_Probability')  # Top 50 for testing
experimental_plan.to_csv('coronavirus_experimental_validation_plan.csv', index=False)

print(f"\n✅ Saved: coronavirus_experimental_validation_plan.csv")

print(f"\n🔬 RECOMMENDED EXPERIMENTAL WORKFLOW:")
print("PHASE 1: Initial Screening (Top 20 compounds)")
print("  - Purchase/commercial availability check")
print("  - In vitro activity assay (IC50 determination)")
print("  - Dose-response curves")
print("  - Timeline: 2-4 weeks")

print("\nPHASE 2: Hit Confirmation (Active compounds from Phase 1)")
print("  - Cytotoxicity testing")
print("  - Selectivity profiling")
print("  - Preliminary ADMET assessment")
print("  - Timeline: 4-6 weeks")

print("\nPHASE 3: Lead Optimization")
print("  - Structure-activity relationship (SAR) studies")
print("  - Medicinal chemistry optimization")
print("  - Advanced in vivo testing")
print("  - Timeline: 3-6 months")

print(f"\n💡 EXPECTED OUTCOMES:")
print(f"  - 2-5 confirmed active compounds (10-25% success rate)")
print(f"  - 1-2 lead compounds for further optimization")
print(f"  - Potential patent applications")
print(f"  - Research publication material")