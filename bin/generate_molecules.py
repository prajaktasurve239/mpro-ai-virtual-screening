import sys
import random
import selfies as sf
from rdkit import Chem
from rdkit.Chem import Descriptors, DataStructs
from rdkit.Chem.Fingerprints import FingerprintMols

def mutate_selfies(selfies_str, alphabet):
    """Randomly mutate one symbol in a SELFIES string."""
    chars = list(sf.split_selfies(selfies_str))
    if not chars:
        return selfies_str
    idx = random.randint(0, len(chars) - 1)
    action = random.choice(["replace", "insert", "delete"])

    if action == "replace":
        chars[idx] = random.choice(alphabet)
    elif action == "insert":
        chars.insert(idx, random.choice(alphabet))
    elif action == "delete" and len(chars) > 1:
        chars.pop(idx)

    return "".join(chars)

def similarity(mol1, mol2):
    fp1 = FingerprintMols.FingerprintMol(mol1)
    fp2 = FingerprintMols.FingerprintMol(mol2)
    return DataStructs.FingerprintSimilarity(fp1, fp2)

def main(seed_smiles, n_generations, population_size):
    seed_mol = Chem.MolFromSmiles(seed_smiles)
    seed_selfies = sf.encoder(seed_smiles)
    full_alphabet = list(sf.get_semantic_robust_alphabet())
    allowed_elements = {"C", "N", "O", "S", "F", "Cl", "Br"}
    alphabet = [a for a in full_alphabet if any(f"[{el}" in a or a.strip("[]=#/\\") == el for el in allowed_elements) or a in ("[Branch1]", "[Branch2]", "[Ring1]", "[Ring2]", "=", "#")]
    if not alphabet:
        alphabet = full_alphabet  # fallback safety

    population = [seed_selfies] * population_size
    best_overall = []

    for gen in range(n_generations):
        scored = []
        for s in population:
            mutant = mutate_selfies(s, alphabet)
            try:
                mutant_smiles = sf.decoder(mutant)
                mol = Chem.MolFromSmiles(mutant_smiles)
                if mol is None or mol.GetNumAtoms() == 0:
                    continue
                sim = similarity(seed_mol, mol)
                mw = Descriptors.MolWt(mol)
                scored.append((sim, mutant_smiles, mw))
            except Exception:
                continue

        scored.sort(key=lambda x: x[0], reverse=True)
        survivors = scored[:population_size] if scored else []
        if survivors:
            population = [sf.encoder(s[1]) for s in survivors]
            best_overall.extend(survivors)

    # Deduplicate and take top unique candidates by similarity
    seen = set()
    unique = []
    for sim, smi, mw in sorted(best_overall, key=lambda x: x[0], reverse=True):
        if smi not in seen and smi != seed_smiles:
            seen.add(smi)
            unique.append((sim, smi, mw))
        if len(unique) >= 10:
            break

    print("candidate_id,smiles,similarity_to_seed,mol_weight")
    for i, (sim, smi, mw) in enumerate(unique):
        print(f"gen_{i+1},{smi},{sim:.3f},{mw:.2f}")

if __name__ == "__main__":
    seed_smiles = sys.argv[1]
    n_generations = int(sys.argv[2]) if len(sys.argv) > 2 else 15
    population_size = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    main(seed_smiles, n_generations, population_size)
