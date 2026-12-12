import sys, numpy as np, pandas as pd
f = sys.argv[1]
d = pd.read_excel(f, sheet_name="data", index_col=0)
m = pd.read_excel(f, sheet_name="meta")
if "Batch" not in m: m["Batch"] = m["Batches (original)"]
m.index = d.index
print("data shape", d.shape, "NaN", int(d.isna().sum().sum()))
print("\nClass x Batch\n", pd.crosstab(m.Class, m.Batch, margins=True))
print("\nBiological individuals (Class2) per batch, first 6 rows:")
ct = pd.crosstab(m.Class2, m.Batch)
print(ct[~ct.index.str.startswith("QC")].head(6))
bio = ct[~ct.index.str.startswith("QC")]
print("individuals:", bio.shape[0], "| present in all 8 batches:", int((bio > 0).all(1).sum()),
      "| replicates per individual per batch range:", int(bio.values.min()), "-", int(bio.values.max()))
# variance share on PCs: eta^2 of batch and class (biological samples only, centred, unscaled)
X = d[m.Class != "QC"].values; mm = m[m.Class != "QC"]
X = X - X.mean(0)
U, s, Vt = np.linalg.svd(X, full_matrices=False)
pcs = U * s; ve = s**2 / (s**2).sum()
def eta2(y, g):
    g = pd.Series(g.values); y = pd.Series(y)
    return y.groupby(g).transform("mean").var() / y.var()
print("\nPC  var%  eta2(batch)  eta2(species)")
for k in range(6):
    print(k+1, f"{100*ve[k]:5.1f}", f"{eta2(pcs[:,k], mm.Batch):.2f}", f"{eta2(pcs[:,k], mm.Class):.2f}")
