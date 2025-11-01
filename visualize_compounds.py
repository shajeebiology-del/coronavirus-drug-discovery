# visualize_compounds.py
"""
VISUALIZE YOUR 20 COMPOUND STRUCTURES
"""

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, Descriptors
import matplotlib.pyplot as plt

print("=== COMPOUND STRUCTURE VISUALIZATION ===")

# Your compounds data
compounds_data = [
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

# Create molecules and visualize
mols = []
legends = []

for zinc_id, smiles, compound_type in compounds_data:
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        mols.append(mol)
        legends.append(f"{zinc_id}\n{compound_type}")

# Generate grid image
print("🖼️ Generating compound structures...")
img = Draw.MolsToGridImage(mols, molsPerRow=5, subImgSize=(300, 300), 
                          legends=legends, returnPNG=False)
img.save('all_20_compounds_structures.png')
print("✅ Saved: all_20_compounds_structures.png")

# Individual analysis
print("\n🔬 COMPOUND STRUCTURE ANALYSIS:")
for zinc_id, smiles, compound_type in compounds_data[:5]:  # Show first 5
    mol = Chem.MolFromSmiles(smiles)
    if mol:
        print(f"\n{zinc_id} - {compound_type}:")
        print(f"  SMILES: {smiles}")
        print(f"  Heavy Atoms: {mol.GetNumHeavyAtoms()}")
        print(f"  Rotatable Bonds: {Descriptors.NumRotatableBonds(mol)}")
        print(f"  Aromatic Rings: {Descriptors.NumAromaticRings(mol)}")
# generate_3d_structures.py
"""
GENERATE 3D STRUCTURES FOR YOUR 20 COMPOUNDS
"""

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Draw, PyMol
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

print("🔬 Generating 3D structures and optimization...")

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
            
            print(f"✅ Saved: {zinc_id}.mol and {zinc_id}.pdb")
            
        except Exception as e:
            print(f"❌ Error with {zinc_id}: {e}")

print("\n🎯 3D STRUCTURES GENERATED!")
print("Files saved in '3d_structures' folder:")
print("• .mol files - For chemical software")
print("• .pdb files - For molecular viewers")

print("\n🚀 HOW TO VIEW 3D STRUCTURES:")

viewing_options = [
    ("PyMOL", "Professional molecular viewer", "https://pymol.org"),
    ("ChimeraX", "Free academic software", "https://www.cgl.ucsf.edu/chimerax/"),
    ("UCSF Chimera", "Free molecular modeling", "https://www.cgl.ucsf.edu/chimera/"),
    ("Avogadro", "Free, user-friendly", "https://avogadro.cc"),
    ("Online: MolView", "Web-based", "https://molview.org"),
    ("Online: ChemDoodle", "Web-based 3D", "https://web.chemdoodle.com")
]

print("\n🔍 RECOMMENDED VIEWERS:")
for software, description, url in viewing_options:
    print(f"  • {software}: {description}")
    print(f"    {url}")