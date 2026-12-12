# Batch-structure screen of four candidate datasets

12 December 2026. Downloads and analysis run in a cloud session; scripts in `scripts/`.

## Summary

| Dataset | Obtained | Batch variable present | Labels | Class × batch | Verdict |
|---|---|---|---|---|---|
| MTBLS79 (DIMS metabolomics) | Full processed matrices | Yes, explicit `Batch` column (8) | Species (cow/sheep), individual, QC | Balanced, no confounding | Usable now; one labelling inconsistency (below) |
| CytoNorm, FR-FCM-Z247 | 6-file excerpt only (GitHub) | Yes, in file names (3 batches) | None in the files | 2 volunteers × 3 batches, fully crossed | Full deposit unreachable; excerpt has no gates |
| CytofRUV, FR-FCM-Z2L2 | 4-file excerpt only (GitHub) | Yes, metadata table (2 batches) | Condition (HC only in excerpt) | 2 donors × 2 batches | One "replicate" is a byte-identical copy |
| multiSero | Nothing | Not checked | Not checked | Not checked | Data folder gone (Google Drive 404) |

## Access

- **FlowRepository is unreachable.** HTTPS fails because the site's certificate has expired; plain HTTP returns a Rails 500 page for every experiment page tried (FR-FCM-Z247, FR-FCM-Z2L2, experiment 1). This looks like the service, not the session's proxy, but I cannot rule out a proxy contribution. Both cytometry analyses below use the small excerpts the authors bundle in their GitHub packages, fetched from raw.githubusercontent.com.
- **multiSero.** The preprint's data link (bit.ly/34ZjdtQ) redirects to a Google Drive folder that now returns 404. The deposit was raw plate images in any case, not a table of optical densities, so using it would have meant rerunning the multiSero image pipeline. I found no tabular deposit.
- **MTBLS79** came from the EBI MetaboLights FTP without trouble (after transient connection resets).

## MTBLS79

File used: `Dataset10a__SFPM_PQN_KNN_GLOG.xlsx`, which is PQN-normalised, KNN-imputed and glog-transformed but **not** batch-corrected: 172 spectra × 2,488 m/z peaks, no missing values. The `meta` sheet carries `Batch`, `Class` (C = cow, S = sheep, QC = pooled QC) and `Class2` (individual).

Class × batch:

| Class | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Total |
|---|---|---|---|---|---|---|---|---|---|
| Cow | 8 | 10 | 10 | 7 | 7 | 8 | 8 | 8 | 66 |
| Sheep | 8 | 10 | 10 | 9 | 5 | 7 | 9 | 10 | 68 |
| QC | 7 | 4 | 4 | 4 | 5 | 5 | 5 | 4 | 38 |

There are 20 individuals (10 per species), each measured at most once per batch. After the authors' sample filtering, only one individual is present in all eight batches; most miss one or two.

Principal components of the biological spectra (QCs excluded, centred, unscaled), with the share of each PC's variance explained by batch and by species (η²):

| PC | % variance | η² batch | η² species |
|---|---|---|---|
| 1 | 37.8 | 0.01 | 0.95 |
| 2 | 12.9 | 0.93 | 0.00 |
| 3 | 7.9 | 0.02 | 0.01 |
| 4 | 4.9 | 0.06 | 0.01 |
| 5 | 3.5 | 0.19 | 0.00 |

Batch is strong (PC2, about 13% of total variance, is almost purely batch) and orthogonal to species. The class problem is trivially easy (PC1), so the dataset tests batch estimation rather than classification. Running the same calculation on the authors' batch-corrected file (`Dataset10b`) leaves visible batch structure on PCs 2–5 (η² 0.25, 0.61, 0.25, 0.71), which suggests their QC-based correction was incomplete. I have not checked whether that is drift within batch rather than a shift between batches.

**Labelling inconsistency.** In `Dataset10a`, `Batch` always matches the batch prefix of the sample name. In `Dataset10b`, the column `Batches (original)` puts the last six run-order samples named `batch03_*` (`batch03_S04`, `S08`, `C04`, `S10`, `C09`, `QC15`; run order 66–71) into batch 4. This is either a deliberate split of batch 3 at a run break or an error; the deposit does not say which. It also contains a coarser 4-level `Batches (for batch correction algorithm)` grouping (1–4 together, then 5, 6, 7–8). Decide which definition to use before fitting, and check Kirwan et al. (2014) for the reason.

**Dimension.** At 2,488 features, MTBLS79 needs dimension reduction before batchmix. Reducing with PCA on uncorrected data puts batch into PC2, which is useful for a demonstration but means the reduced coordinates are themselves a function of batch.

## CytoNorm excerpt

Six FCS files, 1,000 cells each: volunteers 1 and 2 in batches PTLG021, PTLG028 and PTLG034, fully crossed. The 40 markers are labelled by antigen (37 used after dropping barcodes, DNA, time and bead distance). The files have no gate or cell-type column despite the `Gates_` prefix in their names, so this excerpt supports only unsupervised use.

Batch effect within volunteer, on arcsinh(x/5), was measured as the mean η² of batch per marker. Four of 37 markers exceed 0.05: CD19 (0.19), CD25 (0.18), CD45RA (0.07) and CD66 (0.05). Median shifts between batches reach 0.6–0.7 arcsinh units for several markers (CD19, CD25, CD45RA, CD66, CD45). With 1,000 cells per file, sampling noise contributes roughly 0.001 to η², so these are real shifts. The excerpt confounds nothing (same volunteer in every batch), but n = 2 individuals is too few to say anything beyond "the batch effect is marker-specific".

## CytofRUV excerpt

Four files plus a metadata table with `file_name`, `sample_id`, `condition`, `patient_id` and `batch`. The excerpt has healthy controls HC1 and HC2 in batches 1 and 2 (no CLL samples), with 202,610–525,811 cells per file and 31 panel markers (19 "type", 12 "state").

**HC1's batch 2 file (`Run3_A1`) is byte-identical to its batch 1 file (`A1`).** HC2's two files differ (525,811 vs 202,610 cells). The package's own example therefore carries no batch contrast for HC1. This may be a packaging shortcut, but anyone using the example to demonstrate correction would see half the replicated design show zero batch effect. Whether the full FR-FCM-Z2L2 deposit has the same problem is unknown until FlowRepository is reachable.

For the type markers, mean within-donor η² of batch is at most 0.07 (CD45RA, CD11c, CD4). Because HC1 contributes exactly zero, the HC2-only values are twice these: about 0.15 for CD45RA, 0.14 for CD11c and 0.11 for CD4.

## What this means for batchmix

- MTBLS79 is the only one of the four ready to use: balanced, strong batch, unambiguous labels, full data. Pre-define the batch variable, given the inconsistency.
- The cytometry excerpts are design-checks only. The full deposits, which carry the gates (CytoNorm FR-FCM-Z246/Z247) and the CLL samples (CytofRUV), are needed for the supervised comparison and cannot be obtained from FlowRepository at present. Possible routes: e-mail the authors, or check whether the data are mirrored on Cytobank or ImmPort (not checked).
- Drop multiSero unless the authors re-share the images or an OD table.

## Confidence

High for the tabulations and the byte-identity finding, which follow directly from the files. Moderate for the η² summaries: they depend on transform choice (glog as deposited; arcsinh cofactor 5 for CyTOF) and, for the cytometry excerpts, on two individuals. Low for any reading of why the MTBLS79 batch labels differ, or why FlowRepository fails.
