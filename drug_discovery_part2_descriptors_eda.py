# coronavirus_part2_descriptors_eda.py
"""
Bioinformatics Project - Computational Drug Discovery [Part 2] 
Coronavirus 3C-like Proteinase (CHEMBL3927)
Exploratory Data Analysis

Following Data Professor's exact workflow with NaN handling
"""

import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
import warnings
warnings.filterwarnings('ignore')

print("=== CORONAVIRUS DRUG DISCOVERY - PART 2: EXPLORATORY DATA ANALYSIS ===")

# Step 1: Load preprocessed data
df = pd.read_csv('coronavirus_3cl_03_bioactivity_data_curated.csv')
print(f"Loaded dataset with {len(df)} compounds")

# Rename 'class' column to match Data Professor's naming
df = df.rename(columns={'class': 'bioactivity_class'})

# Check for missing SMILES
print(f"\n📊 Data Quality Check:")
print(f"Total compounds: {len(df)}")
print(f"Compounds with valid SMILES: {df['canonical_smiles'].notna().sum()}")
print(f"Compounds with missing SMILES: {df['canonical_smiles'].isna().sum()}")

# Remove compounds with missing SMILES before descriptor calculation
df = df.dropna(subset=['canonical_smiles'])
print(f"✅ Compounds available for analysis: {len(df)}")

print("Data columns:", df.columns.tolist())
print("\nFirst few rows:")
print(df.head())

# Step 2: Calculate Lipinski descriptors (FIXED with NaN handling)
def lipinski(smiles, verbose=False):
    """
    Calculate Lipinski descriptors from SMILES strings
    Fixed version with NaN handling
    """
    moldata = []
    for elem in smiles:
        if isinstance(elem, str):  # Check if it's a valid string
            mol = Chem.MolFromSmiles(elem) 
            moldata.append(mol)
        else:
            moldata.append(None)  # Handle NaN/None values
       
    baseData = np.arange(1,1)
    i = 0  
    for mol in moldata:        
        if mol is not None:
            desc_MolWt = Descriptors.MolWt(mol)
            desc_MolLogP = Descriptors.MolLogP(mol)
            desc_NumHDonors = Lipinski.NumHDonors(mol)
            desc_NumHAcceptors = Lipinski.NumHAcceptors(mol)
        else:
            # Use NaN for invalid molecules
            desc_MolWt = np.nan
            desc_MolLogP = np.nan
            desc_NumHDonors = np.nan
            desc_NumHAcceptors = np.nan
           
        row = np.array([desc_MolWt,
                        desc_MolLogP,
                        desc_NumHDonors,
                        desc_NumHAcceptors])   
    
        if(i == 0):
            baseData = row
        else:
            baseData = np.vstack([baseData, row])
        i = i + 1      
    
    columnNames = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]   
    descriptors = pd.DataFrame(data=baseData, columns=columnNames)
    
    return descriptors

print("\n🔬 Calculating Lipinski descriptors...")
df_lipinski = lipinski(df.canonical_smiles)
print("Lipinski descriptors calculated:")
print(df_lipinski.head())
print(f"Descriptors shape: {df_lipinski.shape}")

# Step 3: Combine DataFrames
df_combined = pd.concat([df.reset_index(drop=True), df_lipinski], axis=1)
print(f"\n✅ Combined dataset shape: {df_combined.shape}")
print("Combined data preview:")
print(df_combined[['molecule_chembl_id', 'MW', 'LogP', 'NumHDonors', 'NumHAcceptors', 'bioactivity_class']].head())

# Check for any remaining NaN values in descriptors
print(f"\n📊 Descriptor Quality Check:")
print("Missing values in descriptors:")
print(df_combined[['MW', 'LogP', 'NumHDonors', 'NumHAcceptors']].isna().sum())

# Remove any compounds that failed descriptor calculation
df_combined = df_combined.dropna(subset=['MW', 'LogP'])
print(f"✅ Final compounds with valid descriptors: {len(df_combined)}")

# Step 4: Normalize IC50 values
def norm_value(input):
    """
    Normalize standard_value - cap at 100,000,000
    """
    norm = []
    for i in input['standard_value']:
        if i > 100000000:
            i = 100000000
        norm.append(i)

    input['standard_value_norm'] = norm
    x = input.drop('standard_value', axis=1)
    return x

print("\n📊 Normalizing IC50 values...")
df_norm = norm_value(df_combined)
print("Normalized value statistics:")
print(df_norm.standard_value_norm.describe())

# Step 5: Convert to pIC50
def pIC50(input):
    """
    Convert IC50 to pIC50
    """
    pIC50 = []
    for i in input['standard_value_norm']:
        molar = i * (10**-9)  # Converts nM to M
        pIC50.append(-np.log10(molar))

    input['pIC50'] = pIC50
    x = input.drop('standard_value_norm', axis=1)
    return x

print("\n🔄 Converting to pIC50...")
df_final = pIC50(df_norm)
print("pIC50 statistics:")
print(df_final.pIC50.describe())
print(f"\nFinal dataset shape: {df_final.shape}")

# Step 6: Remove intermediate class for binary classification
df_2class = df_final[df_final.bioactivity_class != 'intermediate']
print(f"\n🎯 Binary classification dataset: {len(df_2class)} compounds")
print("Class distribution:")
print(df_2class.bioactivity_class.value_counts())

# Continue with the rest of the EDA and statistical analysis...
print("\n📈 STARTING EXPLORATORY DATA ANALYSIS...")

# Set style
sns.set(style='ticks')

# Frequency plot of bioactivity classes
plt.figure(figsize=(5.5, 5.5))
sns.countplot(x='bioactivity_class', data=df_2class, edgecolor='black')
plt.xlabel('Bioactivity class', fontsize=14, fontweight='bold')
plt.ylabel('Frequency', fontsize=14, fontweight='bold')
plt.savefig('plot_bioactivity_class.pdf', bbox_inches='tight')
plt.show()

# Scatter plot of MW vs LogP
plt.figure(figsize=(5.5, 5.5))
sns.scatterplot(x='MW', y='LogP', data=df_2class, hue='bioactivity_class', 
                size='pIC50', edgecolor='black', alpha=0.7)
plt.xlabel('MW', fontsize=14, fontweight='bold')
plt.ylabel('LogP', fontsize=14, fontweight='bold')
plt.legend(bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0)
plt.savefig('plot_MW_vs_LogP.pdf', bbox_inches='tight')
plt.show()

# Box plots for each descriptor
def create_boxplot(descriptor, ylabel):
    plt.figure(figsize=(5.5, 5.5))
    sns.boxplot(x='bioactivity_class', y=descriptor, data=df_2class)
    plt.xlabel('Bioactivity class', fontsize=14, fontweight='bold')
    plt.ylabel(ylabel, fontsize=14, fontweight='bold')
    plt.savefig(f'plot_{descriptor}.pdf', bbox_inches='tight')
    plt.show()

create_boxplot('pIC50', 'pIC50 value')
create_boxplot('MW', 'MW')
create_boxplot('LogP', 'LogP')
create_boxplot('NumHDonors', 'NumHDonors')
create_boxplot('NumHAcceptors', 'NumHAcceptors')

# Statistical Analysis - Mann-Whitney U Test
def mannwhitney(descriptor, verbose=False):
    selection = [descriptor, 'bioactivity_class']
    df = df_2class[selection]
    active = df[df.bioactivity_class == 'active']
    active = active[descriptor]
    
    inactive = df[df.bioactivity_class == 'inactive']
    inactive = inactive[descriptor]
    
    # Compare samples
    stat, p = mannwhitneyu(active, inactive)
    
    # Interpret
    alpha = 0.05
    if p > alpha:
        interpretation = 'Same distribution (fail to reject H0)'
    else:
        interpretation = 'Different distribution (reject H0)'
    
    results = pd.DataFrame({'Descriptor': descriptor,
                          'Statistics': stat,
                          'p': p,
                          'alpha': alpha,
                          'Interpretation': interpretation}, index=[0])
    
    filename = 'mannwhitneyu_' + descriptor + '.csv'
    results.to_csv(filename, index=False)
    
    return results

print("\n📊 PERFORMING STATISTICAL ANALYSIS...")

descriptors = ['pIC50', 'MW', 'LogP', 'NumHDonors', 'NumHAcceptors']
stats_results = []

for descriptor in descriptors:
    print(f"\nAnalyzing {descriptor}...")
    result = mannwhitney(descriptor)
    stats_results.append(result)
    print(result)

# Combine all statistical results
all_stats = pd.concat(stats_results, ignore_index=True)
print("\n📋 SUMMARY OF STATISTICAL ANALYSIS:")
print(all_stats)

# Save final datasets
print("\n💾 SAVING FINAL DATASETS...")
df_final.to_csv('coronavirus_3cl_bioactivity_data_pIC50.csv', index=False)
df_2class.to_csv('coronavirus_3cl_bioactivity_data_2class.csv', index=False)
print("✅ Saved: coronavirus_3cl_bioactivity_data_pIC50.csv")
print("✅ Saved: coronavirus_3cl_bioactivity_data_2class.csv")

print("\n🎉 PART 2 COMPLETED SUCCESSFULLY!")
print("🔬 Next: Machine Learning Model Building (Part 3)")