# Literature search on the network of the manuscript

This folder holds the UniProt literature search on the network chosen for the manuscript and on
its two reference networks without the VAE.

`20261128-literature-results-draft.md` is the draft of the Results subsection, with its tables and
notes for the replies to the reviewers. Every number in it comes from the files of this folder.
`20261207-phosphositeplus-results-draft.md` is the draft of the PhosphoSitePlus benchmark (step 10);
its numbers come from the outputs of step 10, which are not in the repository.

Steps 1 to 9 make the UniProt literature search. Steps 10 and 11 are separate validations added in
the revision: the shared-kinase benchmark from PhosphoSitePlus (Tables 4 and 5 of the manuscript),
and the comparison of co-detection with cosine similarity (Supplementary Methods, Section 5).

## The three networks

| Network | What it is | Association list | Network files |
| --- | --- | --- | --- |
| reference | MoDPA: cosine between the VAE latent vectors of model wonderful_greider | `2-VAE-code/2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider/20261127-2238-wonderful_greider-cosine-gaussian-snr1.parquet` | `20261127-cosine-filtered-distances.csv`, `20261127-cosine-Leiden-clusters.csv` in the same folder |
| baseline | cosine between the rows of the input matrix itself, no VAE | `2-VAE-code/2026-11-27-noffpe2/20261128-1043-baseline-original-cosine-zero-gaussian.parquet` | `From-baseline-cosine-*.csv` in the same folder |
| detection-only | cosine on the binary detection matrix (1 = measured), no VAE; shows how much co-detection alone explains | `2-VAE-code/2026-11-27-noffpe-detection-only/20261128-1615-baseline-detection-cosine-zero-gaussian.parquet` | `detection-only-cosine-*.csv` in the same folder |

The model: cos+KL loss, hidden layers 1,024 and 256, latent dimension 64, reconstruction weight
10⁴, dropout 0.25, `replicate_idx` 1. The input is `2-VAE-code/2026-11-27-noffpe2/original.pkl.gz`
(fractions combined, 7,398 PTM events × 1,924 runs).

All three association lists use the same Gaussian null and Benjamini–Hochberg q-values, and all
three networks keep every positive association with q < 0.05 (`build_modpa_network.py`,
cosine > 0 and q < 0.05; Leiden resolution 2, 2 iterations, seed 42). They were built on
2026-11-28 with the earlier default threshold of cosine ≥ 0.6, which removes no significant
positive pair (the smallest cosine at q < 0.05 is 0.666, 0.641 and 0.633 in the three lists): a
rebuild of the MoDPA network with the new default (0) gives identical edges and clusters. Either
threshold removes the 107 significant negative pairs of the MoDPA list.

## How to rerun, step by step

Paths are relative to the repository root. All Python steps run in the `MoDPA-env` conda
environment, except the training, the encoding and the cosine scoring of the model (steps 2, 4 and
the first command of step 5), which need the TensorFlow environment (WSL). `run_literature.py`
sets the paths to `2-VAE-code` and to Swiss-Prot (`VAE`, `GRID`, `REF`, `DET`, `SPROT` at the top
of the file) relative to the repository root, and expects `uniprot_2026_03_sprot.dat.gz` there.

**1. Input matrix.** Built by the quantification pipeline (`1-quant-pipeline-latest`) with
fractions of one sample combined, and filtered to PTM events seen in at
least 10 runs (`2026-11-27-PTMs-thresh10r10c-std0.05.pkl.gz`). The grid folder keeps a copy as
`2-VAE-code/2026-11-27-noffpe2/original.pkl.gz`, which every later step reads.

**2. Train the grid** (see `2-VAE-code/README.md`, step 1). The grid that was run is in
`2-VAE-code/2026-11-27-noffpe2/grid-search-params.json`: cos+KL, 1024-256, latent dimension 16,
32, 64, 96, 128 or 192, reconstruction weight 10⁴, dropout 0.25, and five replicates of latent
dimension 64. The split into training, validation and test proteins is `split.csv`
(`split-params.json`).

```
cd 2-VAE-code
python VAE_gridsearch_train_test_val.py <input matrix .pkl.gz> -f 2026-11-27-noffpe2 -p <grid JSON>
```

**3. Select the model.** The models were evaluated with `2-VAE-code/VAE_validation.py`
(`models_summary_v3.csv`, `models_summary_by_cell_v3.csv`, `models_per_dimension_v3.csv` in the grid
folder). The chosen model was moved to `64d-REF/`, the other latent-64 replicates to `64d/`.

**4. Encode** the chosen model (writes `Latent-space.pkl.gz` into the model folder):

```
python VAE_encode.py 2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider 2026-11-27-noffpe2/original.pkl.gz
```

**5. Score the PTM pairs.** Cosine with a Gaussian null for the model (defaults: SNR threshold 1,
seed 42), and the two reference association lists:

```
python calculate_cosine_null.py 2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider 2026-11-27-noffpe2/original.pkl.gz
python calculate_cosine_null_baseline.py 2026-11-27-noffpe2/original.pkl.gz --out-dir 2026-11-27-noffpe2
python make_detection_matrix.py 2026-11-27-noffpe2 --skip-sdcorr
```

`make_detection_matrix.py` checks the input against the model's `provenance.json`, writes the
binary matrix `detection.pkl.gz` and runs `calculate_cosine_null_baseline.py` on it. It writes into
`2026-11-27-noffpe2-detection-only/`. The folder used here, `2026-11-27-noffpe-detection-only/`, was
made by hand with the same steps; its `detection.pkl.gz` matches the measured entries of the input
exactly. If you rerun step 5, either rename the new folder or change `DET` in `run_literature.py`.
The signed distance correlation files (`*-signed-distances.csv.gz`) are not used here.

**6. Build the networks** (positive associations with q < 0.05, the default of
`build_modpa_network.py`; Leiden clustering):

```
M=2026-11-27-noffpe2/64d-REF/20261127-1955-s546501087-wonderful_greider
python build_modpa_network.py $M/20261127-2238-wonderful_greider-cosine-gaussian-snr1.parquet --prefix 20261127-cosine -o $M --score-col cosine
python build_modpa_network.py 2026-11-27-noffpe2/20261128-1043-baseline-original-cosine-zero-gaussian.parquet --prefix From-baseline-cosine -o 2026-11-27-noffpe2 --score-col cosine
python build_modpa_network.py 2026-11-27-noffpe-detection-only/20261128-1615-baseline-detection-cosine-zero-gaussian.parquet --prefix detection-only-cosine -o 2026-11-27-noffpe-detection-only --score-col cosine
```

**7. Literature search** (in this folder; about 7 to 11 minutes per network):

```
cd 3-PTM-pairs-annotation/work_noffpe
python run_literature.py reference
python run_literature.py baseline
python run_literature.py detection-only
```

`run_literature.py` calls `uniprot_literature_search.run_network` (one folder up) with Swiss-Prot
2026_03 (`uniprot_2026_03_sprot.dat.gz` in the repository root, parsed once into `_shared/`), detection
counts from the grid's `original.pkl.gz` for the matched null, 1,000 permutations, at most 200,000
pairs per test and seed 42. A run whose `summary.json` exists is not repeated; delete that file to
force it.

**8. Follow-up tables** (about 5 minutes each; run them one at a time, two in parallel ran out of
memory):

```
python reference_extras.py reference
python reference_extras.py baseline
python reference_extras.py detection-only
```

**9. Support by co-detection** of the three networks (needs step 7 for all three; about 10 minutes):

```
python codetection.py > codetection.log
```

Part 1 gives the tier 1 to 4 support of the edges by Jaccard index of the runs where both PTM
events are measured (`codetection.csv`). Part 2 asks whether co-detection explains the tier 4
support of the edges between different proteins. Every tested different-protein pair is put in a
co-detection cell (12 Jaccard bins × 10 deciles of the detection of the less-detected event), and
each edge is replaced by a random tested pair of its own cell, 1,000 times (seed 42). The p-values
compare the observed number of tier 4 edges with these 1,000 counts: `p` is one-sided (null at
least as large), `p_lo` the other tail, and `p_two_sided` twice the smaller of the two
(`codetection-tier4.csv`; by Jaccard bin in `codetection-tier4-by-bin.csv`). Pairs are drawn
independently, so this null controls co-detection but not PTM events that take part in many edges.

Part 2 then checks whether protein-level enrichment projects (AP-MS, immunoprecipitation of
proteins and similar) carry the tier 4 support, because interactors pulled down together are
measured in the same runs. The class of each project is the `Enrichment_broad_category` column of
`SuppData1-Reprocessed-projects-20261202.csv` (repository root); "Protein-level enrichment" covers 23
projects and 208 of the 1,924 runs of the input. Projects are read from the run names
(`PXD…_…`), and the script stops if a project has no class in SuppData1. For every
different-protein pair, the script counts the shared runs (runs where both PTM events are
measured) and the share of them that come from protein-level enrichment projects; "mostly" means
more than 50% (`MOSTLY` in the script). It writes:
- `codetection-tier4-projects.csv`: for tier 4 and other edges of each network, and for all tested
  different-protein pairs, the mean protein-level share, the percentage of pairs mostly from
  protein-level projects, the percentage whose shared runs come mostly from one single project,
  and the median share of the largest project. For tier 4 edges it adds the protein-level values
  of the other edges in the same co-detection cells. Pairs without a shared run have share 0.
- `codetection-tier4-top-projects.csv`: for each network, how many tier 4 edges and other edges
  have each project as the largest source of their shared runs, with the project's class.
- `codetection-tier4-no-protein-level.csv`: the tier 4 test repeated after removing, from the
  edges and from the background, every pair whose shared runs come mostly from protein-level
  projects (same cells, same seed, continuing the same random stream).

To change the threshold or the class tested, edit `MOSTLY` or `PROTEIN_LEVEL` at the top of
`codetection.py`; a changed SuppData1 changes part 2 only.

Part 3 applies the same test to tier 3: for every network, the same-protein edges with both sites
annotated (tiers 1 to 3) are compared with random tested same-protein pairs of the same
co-detection cell (Jaccard bins as above, deciles of detection computed over the same-protein
pairs), 1,000 times, continuing the same random stream (`codetection-tier3.csv`). A ratio near 1
means that how often both sites are annotated is explained by detection and co-detection.

Part 4 applies the same test to tier 2 (both sites attributed to the same enzyme), which joins
sites on the same protein or on different proteins. The background is every tested pair; the cell
is the co-detection cell (deciles of detection over all tested pairs) split into same-protein and
different-protein pairs (`codetection-tier2.csv`, with the expected number of tier 2 edges). Tier 2
is rare (316 tested pairs), so each network has only 2 to 6 tier 2 edges and the test has little
power.

**10. Shared kinase from PhosphoSitePlus** (about 10 minutes; needs steps 7 and 9). Tier 2 from
Swiss-Prot has only 316 tested pairs. `psp_shared_kinase.py` uses the PhosphoSitePlus
`Kinase_Substrate_Dataset` (release 05/2024, file dated 051724) as a larger benchmark for
phosphorylation. The file is not part of the repository: download it from PhosphoSitePlus and set
`PSP` at the top of the script to its path.

The script keeps human kinases and human substrates on canonical accessions, groups kinases by gene
symbol, and maps each site to a phosphorylation event of the input matrix by accession (after the
Swiss-Prot secondary-to-primary mapping), position and residue. On the stored run, 630 of the
6,641 phosphorylation events map, with no residue mismatch, and the tested pairs include 16,386
shared-kinase pairs (two sites with at least one kinase in common). These pairs are tested as in
part 4 of step 9, for three sets:
- all shared-kinase pairs;
- without SRC, whose substrates form one dense tyrosine module in the MoDPA network;
- without SRC and the 10 other kinases with the most mapped substrates (`TOP_KINASES`).

When kinases are removed, a pair counts only if its two sites share another kinase.

```
python psp_shared_kinase.py > psp-shared-kinase.log
```

It writes the files below into this folder. They are not part of the repository (see the note
below), so run the script to make them:
- `psp-shared-kinase-pairs.csv`: every shared-kinase pair among the tested events, with its
  kinases and whether it is an edge of each network;
- `psp-shared-kinase-test.csv`: the test for each network and set of pairs;
- `psp-shared-kinase-per-kinase.csv`: for each kinase, the mapped substrates, the tested pairs and,
  for the MoDPA network, the observed and expected edges with a one-sided Poisson p-value;
- `psp-shared-kinase-table-networks.csv`: Table 4 of the manuscript (shared-kinase edges per
  network, and the enrichment of MoDPA relative to each control network, as in Table 1);
- `psp-shared-kinase-table-codetection.csv`: Table 5 of the manuscript (ratio to pairs of the same
  co-detection, two-sided p, as in Table 2);
- `psp-shared-kinase-table-cosine.csv` and `psp-shared-kinase-cosine-details.csv`: the MoDPA edges
  by cosine bin (0.6–0.7, 0.7–0.8, 0.8–0.9, 0.9–1.0) against pairs of the same co-detection, for
  all shared-kinase pairs and without SRC. This table is not in the manuscript.

The two manuscript tables are built from `psp-shared-kinase-test.csv` alone, so
`python -c "import psp_shared_kinase as p; p.write_tables()"` rebuilds them without rerunning the
test.

This benchmark is kept separate from the UniProt tiers: steps 7 to 9 use Swiss-Prot alone, and no
tier changes.

**Note on PhosphoSitePlus data.** PhosphoSitePlus data are licensed CC BY-NC-SA 3.0; cite
Hornbeck et al. (2015). The repository holds neither the `Kinase_Substrate_Dataset` nor the
`psp-shared-kinase-*.csv` files derived from it. To reproduce Tables 4 and 5 of the manuscript,
download the dataset from PhosphoSitePlus under its own licence and run `psp_shared_kinase.py`.

**11. Co-detection against cosine similarity** (Supplementary Methods, Section 5; about 6 minutes
and 15 GB of memory). `jaccard-vs-cosine.ipynb` asks whether the latent space does more than
record which PTM events are detected in the same runs. It compares the Jaccard index of the
detection profiles of every PTM pair with three cosine similarities: MoDPA latent space, occupancy
matrix (baseline) and detection matrix (detection-only). It does this first over all runs, then
within the projects in which both events are detected. It needs the association lists of step 5
and `detection.pkl.gz` of the detection-only folder.

```
jupyter nbconvert --to notebook --execute --inplace jaccard-vs-cosine.ipynb
```

It writes:
- `jaccard-vs-cosine-summary.csv` and `jaccard-vs-cosine-bins.csv`: correlations and cosine by
  Jaccard bin, over all runs;
- `shared-projects-measures-summary.csv` and `shared-projects-measures-bins.csv`: the same within
  shared projects, also for the overlap coefficient, the smaller conditional detection rate and
  the log odds ratio;
- `shared-projects-identical-by-runs.csv`: pairs always detected together, by number of runs;
- the figures `jaccard-vs-cosine`, `shared-projects-vs-cosine` and `codetection-vs-cosine-supp`
  (Supplementary Fig. 10), each as `.svg` and `.png`.

Supplementary Table 10 takes its Spearman correlations from the two summary files.

## Files

| File | What it is |
| --- | --- |
| `run_literature.py` | step 7: runs the literature search on one of the three networks |
| `reference_extras.py` | step 8: tiers among all, significant and non-significant pairs and network edges (Table 1); same- and different-protein edges against their own backgrounds; support without tier 3 by cosine stratum; every tier 1 and 2 edge; cluster capture by tier; modification types |
| `codetection.py` | step 9: support of the network edges by the Jaccard index of the runs where both PTM events are measured; tier 4 support of different-protein edges against random pairs of the same co-detection; the share of shared runs from protein-level enrichment projects, and the tier 4 test without the pairs that depend on them |
| `20261127_noffpe_wonderful_greider_cosine/`, `20261128_noffpe_baseline_cosine/`, `20261128_noffpe_detection-only_cosine/` | outputs of step 7: `summary.json`, `tiers.csv`, `strata.csv`, `clusters.csv`, `network_edges.csv`; `pairs.parquet` and `nodes.parquet` are a cache, about 150 MB each, not tracked in git and rebuilt by a rerun |
| `extras/` (reference), `extras-baseline/`, `extras-detection-only/` | tables of step 8 |
| `codetection.csv`, `codetection-tier2.csv`, `codetection-tier3.csv`, `codetection-tier4.csv`, `codetection-tier4-by-bin.csv`, `codetection-tier4-projects.csv`, `codetection-tier4-top-projects.csv`, `codetection-tier4-no-protein-level.csv` | tables of step 9 |
| `psp_shared_kinase.py` | step 10: shared-kinase benchmark from PhosphoSitePlus; its `psp-shared-kinase-*.csv` outputs are not in the repository (see the note in step 10) |
| `jaccard-vs-cosine.ipynb`, `jaccard-vs-cosine-*.csv`, `shared-projects-*.csv`, `jaccard-vs-cosine.*`, `shared-projects-vs-cosine.*`, `codetection-vs-cosine-supp.*` | step 11: co-detection against cosine similarity, tables and figures |
| `run_literature-<network>.log`, `extras-<network>.log`, `codetection.log`, `psp-shared-kinase.log` | printed output of each step |
| `_shared/` | Swiss-Prot 2026_03 human entries parsed to JSON lines |
| `20261128-literature-results-draft.md` | draft of the Results subsection and notes for the replies |
| `20261207-phosphositeplus-results-draft.md` | draft of the PhosphoSitePlus benchmark (step 10) |

The reference run was made on 2026-11-28 with an earlier copy of the same code (`run_reference.py
noffpe` in the former `work_final/`); the settings and the run name are identical to
`run_literature.py reference`.
