import sys
import pickle
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski

def compute_features(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=512)
    fp_arr = np.array(fp)
    extra = np.array([
        Descriptors.MolWt(mol),
        Descriptors.MolLogP(mol),
        Lipinski.NumHDonors(mol),
        Lipinski.NumHAcceptors(mol),
        Descriptors.NumRotatableBonds(mol),
        Descriptors.TPSA(mol),
        Lipinski.NumAromaticRings(mol),
    ])
    return np.concatenate([fp_arr, extra]).reshape(1, -1)

def main():
    model_path = sys.argv[1]
    name = sys.argv[2]
    smiles = sys.argv[3]

    with open(model_path, "rb") as f:
        model = pickle.load(f)

    feat = compute_features(smiles)
    if feat is None:
        print(f"{name},{smiles},INVALID,")
        return

    pred_pic50 = model.predict(feat)[0]
    print(f"{name},{smiles},{pred_pic50:.3f}")

if __name__ == "__main__":
    main()
