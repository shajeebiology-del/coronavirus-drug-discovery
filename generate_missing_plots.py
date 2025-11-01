# generate_missing_plots.py
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import os

print("🔧 GENERATING MISSING PLOTS...")

# Load your final dataset
df_2class = pd.read_csv('coronavirus_3cl_bioactivity_data_2class.csv')
print(f"Loaded dataset with {len(df_2class)} compounds")

# Set style
sns.set(style='ticks')

# Generate all missing box plots
plots_to_create = [
    ('pIC50', 'pIC50 value'),
    ('MW', 'Molecular Weight'),
    ('LogP', 'LogP'), 
    ('NumHDonors', 'Number of H-Bond Donors'),
    ('NumHAcceptors', 'Number of H-Bond Acceptors')
]

print("\n📈 CREATING BOX PLOTS...")
for descriptor, ylabel in plots_to_create:
    filename = f'plot_{descriptor}.pdf'
    if not os.path.exists(filename):
        print(f"Creating {filename}...")
        plt.figure(figsize=(5.5, 5.5))
        sns.boxplot(x='bioactivity_class', y=descriptor, data=df_2class)
        plt.xlabel('Bioactivity class', fontsize=14, fontweight='bold')
        plt.ylabel(ylabel, fontsize=14, fontweight='bold')
        plt.savefig(filename, bbox_inches='tight')
        plt.close()  # Important: close the figure
        print(f"✅ Created {filename}")
    else:
        print(f"✅ {filename} already exists")

# Also generate the statistical analysis files if missing
print("\n📊 GENERATING STATISTICAL ANALYSIS...")
from scipy.stats import mannwhitneyu

def mannwhitney_test(descriptor, data):
    active = data[data['bioactivity_class'] == 'active'][descriptor]
    inactive = data[data['bioactivity_class'] == 'inactive'][descriptor]
    
    stat, p = mannwhitneyu(active, inactive)
    
    alpha = 0.05
    if p > alpha:
        interpretation = 'Same distribution (fail to reject H0)'
    else:
        interpretation = 'Different distribution (reject H0)'
    
    results = pd.DataFrame({
        'Descriptor': descriptor,
        'Statistics': stat,
        'p': p,
        'alpha': alpha,
        'Interpretation': interpretation
    }, index=[0])
    
    filename = f'mannwhitneyu_{descriptor}.csv'
    results.to_csv(filename, index=False)
    return results

# Perform statistical tests for all descriptors
stats_results = []
for descriptor, _ in plots_to_create:
    filename = f'mannwhitneyu_{descriptor}.csv'
    if not os.path.exists(filename):
        print(f"Performing Mann-Whitney U test for {descriptor}...")
        result = mannwhitney_test(descriptor, df_2class)
        stats_results.append(result)
        print(f"✅ Created {filename}")
    else:
        print(f"✅ {filename} already exists")

print("\n🎉 ALL MISSING FILES GENERATED!")
print("\n📋 FINAL FILE CHECK:")
pdf_files = [f for f in os.listdir() if f.endswith('.pdf')]
csv_files = [f for f in os.listdir() if 'mannwhitneyu' in f and f.endswith('.csv')]

print("PDF plots:")
for pdf in sorted(pdf_files):
    print(f"   📄 {pdf}")

print("\nStatistical results:")
for csv in sorted(csv_files):
    print(f"   📊 {csv}")