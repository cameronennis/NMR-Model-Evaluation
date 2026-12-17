# NMR prediction evaluation

Benchmark of NMR chemical shift predictors (currently ACD/Labs and the nmrshiftdb2 HOSE-code predictor) against measured shifts for 28 small molecules, with a focus on how reliable the comparison is: per-compound scoring, bootstrap uncertainty, and removal of predictions that are lookups of stored data.

Status: ¹³C is scored. ¹H has measured shifts for some compounds but no predictions yet, so it is not scored.

## Quick start

```bash
pip install -r requirements.txt
python analyze.py      # prints all tables (13C, then 1H)
python plots.py        # saves figures to figures/ (asks which compounds for the per-compound plot; Enter skips)
```

`plots.py` imports its data preparation from `analyze.py`, so tables and figures use identical peaks.

## Files

| File | Contents |
|---|---|
| `compounds.csv` | One row per compound: name, SMILES, CAS, tier, group, solvent, source, notes |
| `peaks.csv` | One row per unique atom environment: measured shift, predictions, flags, provenance notes |
| `analyze.py` | Scoring and statistics |
| `plots.py` | Figures |

## Data dictionary

`compounds.csv`

| Column | Meaning |
|---|---|
| `compound_id` | `C01` to `C28`, the key linking both files |
| `tier` | 1 simple, 2 drug-like, 3 harder, `iso` isomer-ranking set |
| `group` | `common`, `drug`, `harder`, `isomer_nitrotoluene`, `isomer_picoline` |
| `solvent` | Solvent of the primary measured record where the database states one |
| `source` | `nmrshiftdb2`, or `not in nmrshiftdb2` |
| `notes` | Record choices, exclusions, and why |

`peaks.csv`

| Column | Meaning |
|---|---|
| `peak_id`, `compound_id` | `<compound_id>_C<n>` for ¹³C and `_H<n>` for ¹H |
| `nucleus` | `13C` or `1H` |
| `atom_label` | Environment label. `dbN` is the database's own atom number. Symmetric atoms are one row. |
| `measured_shift` | Value as published by the source record |
| `measured_override` | Optional corrected value, used instead of `measured_shift` when an assignment looks wrong |
| `integration`, `multiplicity`, `J_Hz` | Mostly blank; the database rarely gives them |
| `solvent`, `source_url` | Solvent as stated (`unreported` if not) and the molecule/spectrum IDs |
| `pred_acd`, `pred_hose` | Predictions stored on the nmrshiftdb2 entry. `pred_mnova`, `pred_cascade`, `pred_baseline` are reserved and empty. |
| `swap_group` | Rows with the same compound, nucleus and letter have ambiguous assignment (see below) |
| `notes` | Off-resonance multiplicity, other records, flags |

Blank `measured_shift` rows are placeholders to fill from another source.

## Method and decision rules

- **Primary measured record:** the solvent-labelled record when one exists; otherwise the first listed. Records that look offset by several ppm (some BMRB D₂O records) are excluded and noted.
- **Unit of analysis:** the compound. Each compound's MAE is the mean absolute error over its peaks, and the headline MAE is the mean of those per-compound MAEs.
- **Shared peaks only:** a peak is scored only if every tool has a prediction for it.
- **Signed error (bias):** predicted minus measured. MAE uses its absolute value.
- **Ambiguous assignments (`swap_group`):** within a group, predictions are rank-matched to the measured values before errors are computed. This can only lower errors, so it is applied in memory only and should be reported as a caveat.
- **`measured_override`:** keeps the published value in `measured_shift` and the corrected value alongside it.
- **Lookup removal:** a prediction equal to the measured value (within 1e-6 ppm) is treated as a database lookup rather than a prediction. A peak is dropped for all tools if any tool matches it exactly, so tools stay on the same peaks. Results are reported with and without this step.
- **Uncertainty:** bootstrap over compounds (10,000 resamples, seed 0). Peaks are not resampled, because peaks within a molecule are not independent.
- **Thresholds:** fraction of peaks within 1 ppm (¹³C) or 0.1 ppm (¹H), and the 90th percentile of absolute error.

## Data collection

Shifts and predictions were collected from [nmrshiftdb2](https://nmrshiftdb.nmr.uni-koeln.de) with a browser agent. Each compound's carbon and hydrogen counts were checked against its molecular formula before it was added. Three compounds (benzocaine, lidocaine, diphenhydramine) were not found in nmrshiftdb2, and propranolol has predictions but no measured spectrum.

## Known limitations

- About 16 to 19 compounds are scorable for ¹³C, so only fairly large differences between tools are detectable.
- HOSE predictions are built from nmrshiftdb2, so scores on compounds from that database are optimistic. The lookup-removal step only catches matches against the primary measured record, not other records of the same atom.
- Many records have no stated solvent, field or temperature, and the database often lacks J values and integration.
- Assignments are ambiguous for some near-degenerate carbons; see `swap_group` and `measured_override`.
- Group labels such as "ring CH" are inferred from shifts and multiplicities, not taken from the database.
- Some spectrum IDs were inferred where the database page could not be read; see `notes`.
- SMILES and CAS numbers in `compounds.csv` have not yet been verified against PubChem.

## Data sources and licensing

Measured shifts and predictions come from nmrshiftdb2 entries, which in turn cite other sources (for example SDBS, the Köln and Mainz in-house databases, dkfz, BMRB, and Speclib; see `source_url` and `notes`). Check each source's terms before redistributing the data.
