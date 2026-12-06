# Step 1. Preprocessing and PTM quantification

This folder turns peptidoform identifications and PSM counts into the PTM-by-MS-run matrix that
the VAE is trained on. The scripts in `psm_counts/` run in a fixed order. Each one writes a file
that the next one reads, so the order cannot be changed.

## Folder layout

| Path | Content |
| --- | --- |
| `quant_pipeline_executable.py` | runs the steps of the pipeline in order |
| `psm_counts/` | the step scripts of the pipeline |
| `MoDPA.py` | the `MoDPA` class used by step 4 |
| `n_runs_per_ptm.py` | counts the MS runs in which each PTM event is detected (`N-runs-per-ptm.csv.gz`) |
| `*.fasta.gz`, `PTMs-of-interest*.csv` | reference inputs (see below) |
| `fraction_groups_per_file*.csv` | fraction groups of the MS runs, the input of step 1b |
| `v0113-*/` | data folders |

Run the orchestrators from this folder. The step scripts can also be run on their own, as shown
below.

## Inputs

| Input | Description |
| --- | --- |
| Peptidoform IDs file | one row per identified peptidoform, with its modifications |
| Peptidoform counts file | PSM counts per peptidoform and per MS run |
| Target FASTA | proteins to keep. `Human_2026_01_canonical.fasta.gz` is included |
| Contaminant FASTA | proteins to remove. `MQcontaminants_2023_11_14.fasta.gz` is included |
| PTMs of interest | the modifications to extract, as a CSV (see below) |

The PTMs of interest file has three columns, one row per residue and modification pair:

| AA | unimod_id | ptm_name |
| --- | --- | --- |
| C | 4 | Carbamidomethyl |
| M | 35 | Oxidation |

Two lists are provided:

| File | Contents |
| --- | --- |
| `PTMs-of-interest-submission.csv` | the 20 residue and modification pairs used in the manuscript |
| `PTMs-of-interest.csv` | carbamidomethylation and oxidation, a minimal example of the format and the `-m` default of every script |

## Steps

### 1. Map peptidoforms to proteins and count them

```bash
python psm_counts/Map_and_count_peptides.py <peptidoform_ids.csv.gz> <peptidoform_counts.csv.gz> <target.fasta.gz> -p <prefix>
```

Maps every peptide to the proteins that contain it, assigns a lead protein, groups the
identifications into peptidoforms, and joins the PSM counts. Peptides are kept when they are 7 to
30 residues long and their precursor m/z is between 500 and 6000.

Writes `<prefix>_Peptidoforms_counts_mapped.parquet` next to the counts file, or in its parent
folder when the counts file is in a folder called `unprocessed`. The later steps write their
output next to their input.

Use `-t` to cap the number of Polars threads. Polars scales its memory use with the thread count,
so lowering it is the first thing to try if the step runs out of memory.

### 1b. Merge the fractions of one sample (optional)

```bash
python psm_counts/Group_fractions.py <prefix>_Peptidoforms_counts_mapped.parquet -g <fraction groups .csv>
```

Replaces the `file_name` of every peptidoform count with the `group_id` of its fraction group, so
that the fractions of one sample count as one MS run in the later steps. The groups file has the
columns `PXD`, `file_name` and `group_id`; runs without a group keep their name.

Two groups files cover the 18,900 MS runs of the 407 projects:

| File | Contents |
| --- | --- |
| `fraction_groups_per_file.csv` | every inferred fraction group, with the file name pattern, the fraction number, the group size and the confidence of the inference (`high`, `medium`, `low` or `none`), its evidence and notes |
| `fraction_groups_per_file_confident.csv` | the file used for the manuscript and the `-g` default of `Group_fractions.py`: runs grouped with `high` or `medium` confidence keep their group (`<PXD>_G<n>`); every other run is its own group (`<PXD>_F<n>`), so it is not merged |

Writes `<prefix>_FRA_Peptidoforms_counts_mapped.parquet`, which step 2 takes in place of the
step 1 output.

### 2. Compute relative PTM counts

```bash
python psm_counts/Relative_counts.py <prefix>_Peptidoforms_counts_mapped.parquet
```

Expresses the PSM count of each modified site as a fraction of the counts observed at that position
in the same MS run. N-terminal modifications, semi-tryptic peptides and ragging products are
removed, and a peptidoform needs at least 2 PSMs to be counted.

The step processes the data one MS run at a time and keeps only the aggregated result of each run
in memory.

Writes `<prefix>_PTMs_counts_relative.parquet`.

### 3. Extract one matrix per modification

```bash
python psm_counts/Generate_PTM_matrices.py <prefix>_PTMs_counts_relative.parquet \
    -t Human_2026_01_canonical.fasta.gz \
    -c MQcontaminants_2023_11_14.fasta.gz \
    -m PTMs-of-interest-submission.csv
```

Keeps the PTM events on target proteins, drops the ones on contaminants, and pivots the remaining
relative counts into one PTM-by-MS-run matrix per modification.

Writes `MoDPA_matrices_<prefix>/MoDPA_Rel_[<unimod_id>]<ptm_name>_<AA>.pkl.gz`, one file per row of
the PTMs of interest file. A modification with no usable data is skipped.

### 4. Combine the matrices

```bash
python psm_counts/Combine_PTM_matrices.py MoDPA_matrices_<prefix> -p <prefix> -m PTMs-of-interest-submission.csv -s 0.05 -t 5
```

Concatenates the per-modification matrices, drops PTM events whose relative counts vary less than
`-s` (standard deviation, default 0.05), and applies the `-t` observation threshold through the
`MoDPA` class in `MoDPA.py`: a column is kept when it holds at least `-t` non-zero values, then a
row is kept when it holds at least `-t` non-zero values among the surviving columns. Each column is
finally divided by its maximum.

Writes two files into the same folder:

| File | Content |
| --- | --- |
| `<prefix>-PTMs-thresh<t>r<t>c-std<s>.pkl.gz` | the MoDPA matrix, the input of step 2 |
| `<prefix>-PTMs-thresh<t>r<t>c-std<s>-analyzed-ptms.csv` | one row per retained PTM event |

Matrix rows are PTM events identified as `UniProtAccession|Position|Residue|[UnimodID]Name`, and
columns are MS runs.

## Running all steps in one go

`quant_pipeline_executable.py` calls the step functions in order, passing each step's output to the
next. It takes the same arguments as the individual scripts; fraction grouping (step 1b) runs only
when a groups file is passed with `-g/--groups`:

```bash
python quant_pipeline_executable.py \
    ./v0113-2026/unprocessed/20260220_Peptidoforms_IDs_v0113.csv.gz \
    ./v0113-2026/unprocessed/20260220_Peptidoforms_counts_v0113_breast_cancer.csv.gz \
    ./Human_2026_01_canonical.fasta.gz \
    -p Validation-20260812 \
    -m ./PTMs-of-interest-submission.csv \
    -c ./MQcontaminants_2023_11_14.fasta.gz     -g ./fraction_groups_per_file_confident.csv
```

The FASTA positional is used twice, once to map peptidoforms to proteins in step 1 and once to
prefilter the matrices in step 3. `-c/--contaminants` is optional; without it no contaminant
filtering is applied. In this script `-t` is the observation threshold of step 4; use `--threads`
to cap the number of Polars threads. Run `python quant_pipeline_executable.py -h` for the full list.

Every step script can also be imported, for example in a notebook: each one exposes the function
that `quant_pipeline_executable.py` calls.

## Detection frequency per PTM event

```bash
python n_runs_per_ptm.py <prefix>_FRA_Peptidoforms_counts_mapped.parquet -o N-runs-per-ptm.csv.gz
```

Counts, for every PTM event, the MS runs in which it passes the filters of step 2, with the mean
and median PSM count over those runs. It reuses `<prefix>_PTMs_counts_relative.parquet` next to the
input if it exists, and runs step 2 otherwise. `../3-PTM-pairs-annotation` can read the result as
the detection frequency of its matched null.

## `MoDPA.py`

Holds the `MoDPA` class used by step 4 for filtering, naming and column normalisation.
`psm_counts/Combine_PTM_matrices.py` imports it from this folder. The class
also carries a column and row shuffled copy of the matrix and a pseudo-Jaccard correlation
implementation. Neither is used by the current pipeline, which measures association in the VAE
latent space instead (see `../2-VAE-code`).
