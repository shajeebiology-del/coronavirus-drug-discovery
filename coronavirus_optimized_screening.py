# coronavirus_optimized_screening.py
"""
Optimized Virtual Screening with Improved Parameters
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

print("=== OPTIMIZED VIRTUAL SCREENING ANALYSIS ===")

# Load the screening results
df = pd.read_csv('coronavirus_large_scale_screening_full.csv')

print(f"📊 Screening Results Analysis:")
print(f"Total compounds: {len(df):,}")
print(f"Prediction probability range: {df['Prediction_Probability'].min():.3f} - {df['Prediction_Probability'].max():.3f}")
print(f"Mean prediction: {df['Prediction_Probability'].mean():.3f}")

# Analyze prediction distribution
plt.figure(figsize=(15, 5))

# Distribution plot
plt.subplot(1, 3, 1)
plt.hist(df['Prediction_Probability'], bins=100, alpha=0.7, color='blue', edgecolor='black')
plt.axvline(x=0.5, color='red', linestyle='--', linewidth=2, label='Current Threshold (0.5)')
plt.axvline(x=0.3, color='orange', linestyle='--', linewidth=2, label='Suggested Threshold (0.3)')
plt.xlabel('Prediction Probability')
plt.ylabel('Number of Compounds')
plt.title('Prediction Probability Distribution')
plt.legend()
plt.grid(alpha=0.3)

# MW vs LogP with probability coloring
plt.subplot(1, 3, 2)
scatter = plt.scatter(df['MW'], df['LogP'], c=df['Prediction_Probability'], 
                     cmap='viridis', alpha=0.6, s=10)
plt.colorbar(scatter, label='Prediction Probability')
plt.xlabel('Molecular Weight')
plt.ylabel('LogP')
plt.title('Chemical Space Colored by Prediction')
plt.grid(alpha=0.3)

# Apply optimized threshold
optimized_threshold = 0.3
df['Predicted_Class_Optimized'] = ['active' if p > optimized_threshold else 'inactive' for p in df['Prediction_Probability']]

optimized_candidates = df[
    (df['Predicted_Class_Optimized'] == 'active') & 
    (df['Drug_Likeness_Score'] == True)
].sort_values('Prediction_Probability', ascending=False)

plt.subplot(1, 3, 3)
plt.scatter(df['MW'], df['LogP'], alpha=0.1, color='gray', label='All Compounds')
plt.scatter(optimized_candidates['MW'], optimized_candidates['LogP'], 
            alpha=0.7, color='red', label=f'Optimized Candidates (>{optimized_threshold})', 
            s=30, edgecolors='black')
plt.xlabel('Molecular Weight')
plt.ylabel('LogP')
plt.title(f'Optimized Candidates (Threshold: {optimized_threshold})')
plt.legend()
plt.grid(alpha=0.3)

plt.tight_layout()
plt.savefig('plot_optimized_screening_analysis.pdf', bbox_inches='tight', dpi=300)
plt.show()

print(f"\n🎯 OPTIMIZED RESULTS (Threshold: {optimized_threshold}):")
print(f"Predicted active compounds: {len(df[df['Predicted_Class_Optimized'] == 'active']):,}")
print(f"Drug-like active compounds: {len(optimized_candidates):,}")
print(f"Optimized hit rate: {len(optimized_candidates)/len(df)*100:.2f}%")

if len(optimized_candidates) > 0:
    print(f"\n🏆 TOP 10 OPTIMIZED CANDIDATES:")
    top_10_optimized = optimized_candidates.head(10)[['ZINC_ID', 'SMILES', 'Prediction_Probability', 'MW', 'LogP']]
    print(top_10_optimized.to_string(index=False))
    
    # Save optimized candidates
    optimized_candidates.to_csv('coronavirus_optimized_top_candidates.csv', index=False)
    print("✅ Saved: coronavirus_optimized_top_candidates.csv")

print(f"\n💡 RECOMMENDATIONS:")
print(f"1. Use threshold of {optimized_threshold} for future screenings")
print(f"2. This increases candidates from 1 to {len(optimized_candidates)}")
print(f"3. Consider even lower threshold (0.2) for initial screening")
print(f"4. Focus on compounds with probability > 0.6 for experimental testing")