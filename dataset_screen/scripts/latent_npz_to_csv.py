"""Flatten <stamp>_latent_corrected_pcs.npz to a long CSV for plotting."""
import sys, numpy as np, pandas as pd
f = sys.argv[1]
z = np.load(f, allow_pickle=True)
names = {"raw": "Uncorrected", "authors": "Authors' correction", "batchmix": "PCA + batchmix"}
rows = []
for key in z.files:
    if key in ("batch", "cls"):
        continue
    label = names.get(key, "Latent model, d = " + key[1:].replace("_semi", "").replace("_unsup", " (unsupervised)"))
    if key.endswith("_unsup"):
        label = "Latent model, d = " + key[1:].split("_")[0] + " (unsupervised)"
    df = pd.DataFrame(z[key], columns=[f"PC{j}" for j in range(1, 6)])
    df["version"], df["batch"], df["cls"] = label, z["batch"] + 1, z["cls"]
    rows.append(df)
pd.concat(rows).to_csv(f.replace(".npz", ".csv"), index=False)
