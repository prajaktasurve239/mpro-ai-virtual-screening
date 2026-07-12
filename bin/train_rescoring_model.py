import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import cross_val_score, KFold
from sklearn.metrics import r2_score, mean_absolute_error
import pickle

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

    return np.concatenate([fp_arr, extra])

def main():
    df = pd.read_csv("data/training/moonshot_data.csv")
    df = df[df["Semiquant"] == "Quant"].copy()
    df["IC50_(µM)"] = pd.to_numeric(df["IC50_(µM)"], errors="coerce")
    df = df.dropna(subset=["IC50_(µM)", "suspected_SMILES"])
    df["pIC50"] = -np.log10(df["IC50_(µM)"] * 1e-6)

    X_list, y_list = [], []
    for _, row in df.iterrows():
        feat = compute_features(row["suspected_SMILES"])
        if feat is None:
            continue
        X_list.append(feat)
        y_list.append(row["pIC50"])

    X = np.array(X_list)
    y = np.array(y_list)

    print(f"Usable training compounds: {len(X)}")
    print(f"Feature vector size: {X.shape[1]} (512 fingerprint bits + 7 descriptors)")

    model = RandomForestRegressor(n_estimators=300, max_depth=8, min_samples_leaf=3, random_state=42, n_jobs=-1)

    cv = KFold(n_splits=5, shuffle=True, random_state=42)
    scores = cross_val_score(model, X, y, cv=cv, scoring="r2")
    mae_scores = -cross_val_score(model, X, y, cv=cv, scoring="neg_mean_absolute_error")

    print(f"5-fold CV R2 scores: {[round(s,3) for s in scores]}")
    print(f"Mean CV R2: {scores.mean():.3f} (+/- {scores.std():.3f})")
    print(f"Mean CV MAE: {mae_scores.mean():.3f}")

    # Fit final model on all data for saving
    model.fit(X, y)
    with open("bin/rescoring_model.pkl", "wb") as f:
        pickle.dump(model, f)
    print("Model saved to bin/rescoring_model.pkl")

if __name__ == "__main__":
    main()
