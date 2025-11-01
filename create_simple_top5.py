# create_simple_top5.py
"""
CREATE SIMPLE TOP 5 COMPOUNDS FILE
"""

print("=== CREATING TOP 5 COMPOUNDS FILE ===")

# Your top 5 compounds in simple format
data = """ZINC_ID,SMILES,Prediction_Probability,MW,LogP,NumHDonors,NumHAcceptors,Priority,Action
ZINC000000008265,C1=CN=CC=C1(CCl),0.514,127.57,1.82,0,1,HIGHEST,ORDER_FIRST
ZINC000000007630,C(=O)OC1CCCCC1CC,0.489,156.23,2.13,0,2,HIGH,ORDER_SECOND
ZINC000000009036,C1CC2=CC=CC=C2C1(CCl),0.486,166.65,2.96,0,0,HIGH,ORDER_THIRD
ZINC000000001170,C1CSCC1(C#N),0.484,113.19,1.26,0,2,HIGH,TEST_IN_LAB
ZINC000000004603,C1CC2=CC=CC=C2C1(C#N),0.479,143.19,2.24,0,1,HIGH,TEST_IN_LAB"""

# Write to file
with open('TOP_5_COMPOUNDS.csv', 'w') as f:
    f.write(data)

print("✅ FILE CREATED: TOP_5_COMPOUNDS.csv")
print("\n🎯 YOUR TOP 5 COMPOUNDS:")
print("1. ZINC000000008265 - Score: 0.514 - ORDER FIRST")
print("2. ZINC000000007630 - Score: 0.489 - ORDER SECOND") 
print("3. ZINC000000009036 - Score: 0.486 - ORDER THIRD")
print("4. ZINC000000001170 - Score: 0.484 - TEST IN LAB")
print("5. ZINC000000004603 - Score: 0.479 - TEST IN LAB")

print("\n🚀 NEXT STEPS:")
print("1. Open TOP_5_COMPOUNDS.csv in Excel")
print("2. Order compounds from MolPort.com")
print("3. Begin laboratory testing!")