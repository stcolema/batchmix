import sys, glob, os, numpy as np, pandas as pd, rdata, warnings, flowio
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__)); from rda_flowframe import to_np
base = sys.argv[1]
rng = np.random.default_rng(1)

def summarise(frames, meta, markers, label):
    # frames: dict sample -> DataFrame (arcsinh/5), meta: DataFrame sample->batch, individual
    print(f"\n#### {label}")
    print(pd.crosstab(meta.individual, meta.batch))
    rows = []
    for m in markers:
        eta = []; shift = []
        for ind, g in meta.groupby('individual'):
            vals = [frames[s][m].values for s in g.index]
            b = np.concatenate([np.full(len(v), meta.loc[s, 'batch']) for s, v in zip(g.index, vals)])
            y = np.concatenate(vals)
            means = pd.Series(y).groupby(b).transform('mean').values
            eta.append(means.var() / y.var() if y.var() > 0 else np.nan)
            meds = [np.median(v) for v in vals]
            shift.append(max(meds) - min(meds))
        rows.append((m, np.nanmean(eta), np.mean(shift)))
    r = pd.DataFrame(rows, columns=['marker', 'eta2_batch_within_ind', 'median_shift_arcsinh']).sort_values('eta2_batch_within_ind', ascending=False)
    print(r.head(8).round(3).to_string(index=False))
    print("markers with within-individual batch eta2 > 0.05:", int((r.eta2_batch_within_ind > 0.05).sum()), "of", len(r))

# --- CytoNorm bundled subset
fr, meta = {}, []
for f in sorted(glob.glob(f"{base}/cytonorm/*.fcs")):
    fd = flowio.FlowData(f); n = fd.channel_count
    X = fd.as_array(); names = [fd.text.get(f'p{i}s') or fd.text.get(f'p{i}n') for i in range(1, n+1)]
    s = os.path.basename(f); fr[s] = pd.DataFrame(np.arcsinh(X / 5), columns=names)
    meta.append((s, s.split('_')[1], 'volunteer' + s[-5]))
meta = pd.DataFrame(meta, columns=['sample', 'batch', 'individual']).set_index('sample')
skip = {'Time', 'Event_length', 'beadDist', 'DNA1', 'DNA2'} | {f'BC{i}' for i in range(1, 7)}
mk = [c for c in fr[meta.index[0]].columns if c not in skip and not c.endswith('Di')]
summarise(fr, meta, mk, "CytoNorm GitHub subset (FR-FCM-Z247 excerpt)")

# --- CytofRUV bundled example
md = rdata.read_rda(f"{base}/cytofruv/md.rda")['md']; panel = rdata.read_rda(f"{base}/cytofruv/panel.rda")['panel']
fr, raw = {}, {}
for _, r in md.iterrows():
    X, cols = to_np(f"{base}/cytofruv/{r.file_name.replace('.fcs', '.rda')}")
    raw[r.sample_id] = X
    fr[r.sample_id] = pd.DataFrame(np.arcsinh(X / 5), columns=cols).rename(columns=dict(zip(panel.fcs_colname, panel.antigen)))
print("\nCytofRUV duplicate check:")
for a, b in [('HC1_B1', 'HC1_B2'), ('HC2_B1', 'HC2_B2')]:
    A, B = raw[a], raw[b]
    same_shape = A.shape == B.shape
    print(f"  {a} vs {b}: shapes {A.shape} {B.shape}; identical arrays: {same_shape and np.array_equal(A, B)};",
          f"identical after row sort: {same_shape and np.array_equal(np.sort(A, 0), np.sort(B, 0))}")
meta = md.assign(batch=md.batch.astype(int), individual=md.patient_id).set_index('sample_id')[['batch', 'individual']]
summarise(fr, meta, panel.antigen[panel.marker_class == 'type'].tolist(), "CytofRUV GitHub example (FR-FCM-Z2L2 excerpt), type markers")
