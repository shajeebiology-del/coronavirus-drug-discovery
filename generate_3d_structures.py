# generate_3d_structures.py
"""
GENERATE 3D STRUCTURES FOR YOUR 20 COMPOUNDS
"""

from rdkit import Chem
from rdkit.Chem import AllChem
import os

print("=== GENERATING 3D STRUCTURES FOR 20 COMPOUNDS ===")

# Your compounds data
compounds = [
    ("ZINC000000008265", "C1=CN=CC=C1(CCl)", "Pyridine-chloride"),
    ("ZINC000000007630", "C(=O)OC1CCCCC1CC", "Cyclic ester"),
    ("ZINC000000009036", "C1CC2=CC=CC=C2C1(CCl)", "Naphthalene-chloride"),
    ("ZINC000000001170", "C1CSCC1(C#N)", "Heterocyclic nitrile"),
    ("ZINC000000004603", "C1CC2=CC=CC=C2C1(C#N)", "Naphthalene-nitrile"),
    ("ZINC000000002821", "C(=O)OC1CC2=CC=CC=C2C1C#N", "Ester-nitrile"),
    ("ZINC000000007689", "CCC1=CN=CC=C1CO", "Pyridine-alcohol"),
    ("ZINC000000002454", "CC1CCCC1CC", "Cyclic alkane"),
    ("ZINC000000000877", "CC1CC2=CC=CC=C2C1CC", "Fused ring alkane"),
    ("ZINC000000006856", "CCOC1CCCCC1C", "Cyclic ether"),
    ("ZINC000000003669", "C1=CN=CC=C1(CF)", "Pyridine-fluoride"),
    ("ZINC000000005504", "CCOC1=CC=CC=C1CO", "Aromatic ether-alcohol"),
    ("ZINC000000003022", "C1=CN=CC=C1(CCl)", "Pyridine-chloride"),
    ("ZINC000000003166", "CCOC1CCCCC1CC", "Cyclic ether-ester"),
    ("ZINC000000003856", "CCOC1CCCCC1CO", "Cyclic ether-alcohol"),
    ("ZINC000000005936", "C1=CN=CC=C1(CO)", "Pyridine-alcohol"),
    ("ZINC000000003981", "CC1=CC=CC=C1CO", "Toluene-alcohol"),
    ("ZINC000000002354", "CCC1CCCCC1CF", "Cyclic fluoroalkane"),
    ("ZINC000000007683", "C1=CN=CN1(CCO)", "Imidazole-ethanol"),
    ("ZINC000000006636", "CCC1CC2=CC=CC=C2C1CC", "Fused ring alkane")
]

# Create directory for 3D structures
os.makedirs('3d_structures', exist_ok=True)

print("🔬 Generating 3D structures...")

success_count = 0
for zinc_id, smiles, compound_type in compounds:
    print(f"Processing {zinc_id}...")
    
    # Create molecule from SMILES
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        # Add hydrogens
        mol = Chem.AddHs(mol)
        
        # Generate 3D coordinates
        try:
            AllChem.EmbedMolecule(mol, randomSeed=42)
            
            # Optimize the structure
            AllChem.MMFFOptimizeMolecule(mol)
            
            # Save as .mol file
            mol_filename = f"3d_structures/{zinc_id}.mol"
            Chem.MolToMolFile(mol, mol_filename)
            
            # Also save as .pdb file for better visualization
            pdb_filename = f"3d_structures/{zinc_id}.pdb"
            Chem.MolToPDBFile(mol, pdb_filename)
            
            success_count += 1
            print(f"✅ Saved: {zinc_id}.mol and {zinc_id}.pdb")
            
        except Exception as e:
            print(f"❌ Error with {zinc_id}: {e}")
    else:
        print(f"❌ Could not parse SMILES: {smiles}")

print(f"\n🎯 SUCCESS: Generated {success_count}/20 3D structures!")
print("📁 Files saved in '3d_structures' folder")

print("\n🚀 QUICK 3D VIEWING OPTIONS (FREE):")
print("\n1. 🌐 WEB-BASED (No installation):")
print("   Go to: https://molview.org")
print("   Paste SMILES and click '3D' tab")