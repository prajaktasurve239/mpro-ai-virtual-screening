import sys
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

def evaluate(smiles, name):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return f"{name},{smiles},INVALID,,,,,"

    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)

    violations = sum([
        mw > 500,
        logp > 5,
        hbd > 5,
        hba > 10
    ])

    verdict = "PASS" if violations <= 1 else "FAIL"

    return f"{name},{smiles},{verdict},{mw:.2f},{logp:.2f},{hbd},{hba}"

if __name__ == "__main__":
    input_file = sys.argv[1]
    print("name,smiles,verdict,mol_weight,logp,h_donors,h_acceptors")
    with open(input_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            smiles, name = parts[0], parts[1]
            print(evaluate(smiles, name))
