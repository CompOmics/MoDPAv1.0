# Mapping MoDPA edges to known PTM associations: draft for the Results section and the replies

**Network:** model wonderful_greider of the grid trained on 2026-11-27 without the ten projects
that contain formalin-fixed, paraffin-embedded (FFPE) samples (fractions-combined input, 7,398 PTM
events × 1,924 runs; cos+KL; hidden layers 1,024 and 256; latent dimension 64; reconstruction
weight 10⁴), with every positive association at q < 0.05 as an edge.

**Reference networks without the VAE**, built and tested the same way:
- **baseline:** cosine between the rows of the input matrix itself;
- **detection-only:** cosine on the binary detection matrix (1 = measured), which contains only
  which runs detected each PTM event.

**Sources:** every number below comes from this folder:
- `20261127_noffpe_wonderful_greider_cosine/`, `20261128_noffpe_baseline_cosine/` and
  `20261128_noffpe_detection-only_cosine/` (`summary.json`, `tiers.csv`, `strata.csv`,
  `clusters.csv`, `network_edges.csv`);
- `extras/`, `extras-baseline/`, `extras-detection-only/` and the matching `extras-*.log`;
- `codetection.csv`, `codetection-tier4.csv`, `codetection-tier4-by-bin.csv`,
  `codetection-tier4-projects.csv`, `codetection-tier4-top-projects.csv`,
  `codetection-tier4-no-protein-level.csv` and `codetection.log`.

**p-values** are empirical and two-sided (the smaller tail, doubled, with the add-one
correction), as in the manuscript's Methods. With 1,000 permutations the smallest attainable value
is 0.002. The exception is the tier 4 test against co-detection (Table 5), which is one-sided
(observed count at least as large as the null; smallest attainable value 0.001).

---

## Draft text

To test whether the recovered associations correspond to documented relationships, we compared all
27,361,503 PTM event pairs, between 7,398 PTM events on 2,071 proteins, against UniProtKB/Swiss-Prot
release 2026_03. Each pair was classified without reference to its score (Table 1). In decreasing
order of evidence strength, the tiers were:
- both sites cited in the same UniProt PTM comment (tier 1, 111 pairs);
- both sites attributed to the same enzyme (tier 2, 316 pairs);
- two annotated modified residues on the same protein (tier 3, 23,196 pairs);
- two proteins annotated as interactors or as members of the same complex (tier 4, 130,084 pairs).

The cosine similarity with a matched Gaussian null is selective. Only 20,950 pairs (0.077%) reach
q < 0.05, and these carry association-level support (tiers 1 to 4) about ten times as often as the
rest: 5.73% against 0.56% of non-significant pairs.

The network contains every significant pair with positive cosine similarity: 20,843 edges between
5,138 PTM events on 1,731 proteins. Of these edges, 1,200 (5.76%) carry tier 1 to 4 support: 19
tier 1, 6 tier 2, 926 tier 3 and 249 tier 4. Endpoints were permuted within strata matched on
modification type, detection frequency and protein annotation density. Under this null, the
expected support is 1.01%, so the network is enriched 5.7-fold (p = 0.002, 1,000 permutations).
The enrichment is 8.0-fold for tiers 1 and 2 alone (p = 0.002).

Retention is highest for the most explicit evidence and lowest for unsupported pairs. The network
keeps:
- 17.1% of all tier 1 pairs (19 of 111);
- 4.0% of tier 3 pairs;
- 1.9% of tier 2 pairs;
- 0.19% of tier 4 pairs (1 in 522);
- 0.072% of unsupported pairs (1 in 1,385).

Support also rises with the score itself (Table 2). Across the ten positive cosine strata, the rate
of tier 1 to 4 support increases monotonically (Spearman ρ = 1.000, p = 5.0·10⁻⁶). It goes from
1.06-fold below 0.25 to 2.8-fold at 0.60–0.70 and 6.8-fold at 0.70 and above. Every stratum from
0.25 upward is individually significant (p = 0.002). Negative similarity carries no such signal.
The negative strata down to −0.50 are slightly depleted relative to their matched null (ratios
0.78 to 0.91, p ≤ 0.006), and support shows no trend with the magnitude of negative similarity
(ρ = −0.13, p = 0.74).

Two features of the benchmark need separate treatment.

The first is the same-protein tier. Two PTM events on the same protein are over-represented among
the edges: 1,935 edges (9.3%), against 0.18% of all tested pairs. Of these 1,935 edges, 1,761
(91%) join two sites that can be covered by a single tryptic peptide. Within same-protein pairs,
however, network edges are no more likely to have both sites annotated than any same-protein pair
tested: 49.0% against 48.1% (ratio 1.02), and against 50.5% after matching on detection frequency
(ratio 0.97). Tier 3 therefore records that the network links sites on the same protein, without
showing that it selects the annotated ones. We therefore base our conclusions on tiers 1, 2 and 4.

Without tier 3, the enrichment is smaller but persists:
- **Whole network:** tiers 1, 2 and 4 cover 1.32% of network edges, against 0.73% under the
  matched null (1.8-fold, p = 0.002).
- **Edges between different proteins:** 1.33% against 0.66% (2.0-fold, p = 0.002), with the null
  restricted to different-protein pairs.
- **By score:** the rate still rises monotonically with cosine similarity (ρ = 1.000,
  p = 5.0·10⁻⁶), from 1.16-fold at 0.25–0.30 to 1.8-fold at 0.60–0.70 and 1.7-fold at 0.70 and
  above (Table 2).
- **Same-peptide pairs removed:** tier 1 to 4 support is 1.87% against 0.85% under the null
  (2.2-fold, p = 0.002), and tier 1, 2 and 4 support is 1.34% against 0.68% (2.0-fold, p = 0.002).

The second feature is the tier 1 pairs, the pairs UniProt documents most explicitly. All 19
significant tier 1 pairs are in the network, but 17 of them can fall on a single tryptic peptide.
They include:
- HSF1 Ser-319 and Ser-320 (cosine 0.994), and Ser-314 with Ser-319 and Ser-320;
- RB1 Ser-807 and Ser-811 (0.791);
- histone H4 Lys-13 and Lys-17 acetylation (0.912);
- the EPHA2 juxtamembrane tyrosines Tyr-588 and Tyr-594 (0.857).

The two tier 1 pairs that cannot share a peptide are ZAP70 Tyr-292 and Tyr-493 (0.792) and HSP90AB1
Ser-226 and Ser-255 (0.765).

Tier 2 adds five edges between sites attributed to the same enzyme that cannot share a peptide.
Three join different proteins:
- the MAP2K1/MAP2K2 activation-loop sites MAPK3 Tyr-204 and MAPK1 Tyr-187 (0.752);
- the CDK1 sites DNM1L Ser-616 and STMN1 Ser-38 (0.678);
- the METTL21A sites HSPA5 Lys-585 and HSPA8 Lys-561, both trimethylated (0.669).

The other two lie far apart on one protein: the LATS1/LATS2 sites YAP1 Ser-61 and Ser-164 (0.823)
and the PRMT1 sites TAF15 Arg-206 and Arg-570 (0.713).

**Comparison with networks built without the VAE.** The same benchmark was applied to two
networks built with the same null and thresholds but without the VAE (Table 3): one on the input
matrix itself (baseline) and one on the binary detection matrix, which records only which runs
detected each PTM event (detection-only). Both are larger than the MoDPA network (53,059 and
101,859 edges) and less often supported (2.10% and 2.19%; 3.8- and 3.6-fold over their matched
nulls). Without tier 3 and with same-peptide pairs removed, the MoDPA network reaches 2.0-fold,
against 1.4-fold for both reference networks. The MoDPA network is also the only one whose tier 1,
2 and 4 support rises steadily with the score (ρ = 1.00, against 0.16 and 0.61).

**Co-detection.** Because missing values enter the model as zeros, two PTM events measured in the
same runs could be linked for that reason alone, and co-detection also follows protein abundance.
We measured the co-detection of each edge as the Jaccard index of the runs in which its two PTM
events were measured (median 0.016 for random pairs). At the same level of co-detection, MoDPA
edges are about three times as often supported as detection-only edges (same-peptide pairs
removed): 2.31% against 0.90% at a Jaccard index of 0.25–0.50, and 2.81% against 0.86% at
0.50–0.75 (Table 4). The advantage disappears only for pairs that are almost always measured
together (Jaccard > 0.75: 0.59% against 0.76%). The MoDPA edges between PTM events with little or
no co-detection (Jaccard ≤ 0.1, 3,858 edges, including the 11.4% of all edges whose events never
share a run) are the least supported (1.01%).

**Interactions and affinity-purification data.** Tier 4 records interactions and complex
membership, which affinity-purification experiments detect by measuring interactors in the same
runs. We therefore tested whether co-detection explains the tier 4 support of the edges between
different proteins (Table 5). Each edge was replaced by a random tested pair between different
proteins with the same co-detection (the same Jaccard bin and the same decile of the detection of
the less-detected event; 108 cells), 1,000 times. MoDPA edges are tier 4 2.3 times as often as
these matched pairs (1.32% against 0.58%, p = 0.001), and the excess holds at every level of
co-detection except the highest (Jaccard > 0.75). Co-detection explains the tier 4 support of
both networks built without the VAE (baseline 1.02-fold, p = 0.39; detection-only 1.14-fold,
p = 0.002).

The 23 projects with protein-level enrichment (affinity purification, immunoprecipitation and
similar; Supplementary Data 1) hold 10.8% of the runs. Among all tested pairs, those of interacting
proteins do share more runs from these projects than other pairs (0.37% against 0.08% of pairs
whose shared runs come mostly from them). In the MoDPA network, however, these projects supply only
1.6% of the shared runs of tier 4 edges, as for other edges with the same co-detection (1.7%), and
only 2 of the 249 tier 4 edges take most of their shared runs from them. Removing every pair whose
shared runs come mostly from protein-level enrichment projects, from the edges and the background
alike, leaves the result unchanged (2.26-fold, p = 0.001).

Leiden clustering preserves what the threshold retains. The network splits into 624 clusters.
87.5% of all edges fall within a single cluster, and so do 95.8% of supported edges, including:
- 17 of 19 tier 1 edges and 3 of 6 tier 2 edges;
- 915 of 926 tier 3 edges;
- 214 of 249 tier 4 edges.

Of the 35 clusters with at least 20 internal edges, 4 are enriched for supported edges (clusters
23, 14, 29 and 10, 3.8- to 4.7-fold) and 7 are depleted (binomial test, FDR < 0.05). The largest
cluster (cluster 1, 4,516 internal edges) is the most depleted (0.14-fold).

Finally, the benchmark is carried by phosphorylation, the modification with the densest Swiss-Prot
annotation. Phosphorylation accounts for:
- 86.9% of network nodes;
- 1,011 of the 1,200 supported edges (84%).

Phosphosite–phosphosite edges are supported at 8.5%, citrullination–citrullination edges at 4.6%
and acetylation–acetylation edges at 2.3%.

---

## Table 1. Annotation support among all, significant and non-significant pairs, and network edges

Significance is q < 0.05 under the Gaussian null. Percentages are within-column.

| Tier | All tested | Significant | Not significant | Network edges | Network, same peptide |
| --- | --- | --- | --- | --- | --- |
| 1 Explicit crosstalk | 111 | 19 (0.091%) | 92 | 19 (0.091%) | 17 |
| 2 Shared enzyme | 316 | 6 (0.029%) | 310 | 6 (0.029%) | 1 |
| 3 Same protein | 23,196 | 926 (4.42%) | 22,270 | 926 (4.44%) | 826 |
| 4 Complex or interaction | 130,084 | 249 (1.19%) | 129,835 | 249 (1.19%) | 0 |
| Unsupported | 27,207,796 | 19,750 (94.3%) | 27,188,046 | 19,643 (94.2%) | 917 |
| **Supported, tiers 1–4** | 153,707 (0.562%) | 1,200 (5.73%) | 152,507 (0.558%) | 1,200 (5.76%) | 844 |
| Supported, tiers 1, 2 and 4 | 0.477% | 1.31% | 0.476% | 1.32% | |

All significant pairs with positive cosine similarity are network edges. The 107 significant pairs
not in the network have negative cosine similarity. Unsupported pairs have no tier 1 to 4
support.

## Table 2. Support by positive cosine stratum against the matched null (MoDPA network)

Exact rate is over every pair in the stratum. The ratio is the observed rate over the null mean,
on at most 200,000 sampled pairs. 1,000 permutations.

| Cosine | Pairs | In network | Tiers 1–4 exact (%) | Ratio | p | Tiers 1, 2, 4 exact (%) | Ratio | p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| < 0.25 | 10,615,265 | 0 | 0.59 | 1.06 | 0.026 | 0.50 | 1.05 | 0.10 |
| 0.25–0.30 | 952,148 | 0 | 0.73 | 1.17 | 0.002 | 0.58 | 1.16 | 0.002 |
| 0.30–0.35 | 652,071 | 0 | 0.78 | 1.24 | 0.002 | 0.60 | 1.20 | 0.002 |
| 0.35–0.40 | 421,992 | 0 | 0.86 | 1.34 | 0.002 | 0.64 | 1.23 | 0.002 |
| 0.40–0.45 | 262,266 | 0 | 0.97 | 1.48 | 0.002 | 0.69 | 1.30 | 0.002 |
| 0.45–0.50 | 155,234 | 0 | 1.12 | 1.61 | 0.002 | 0.77 | 1.38 | 0.002 |
| 0.50–0.55 | 88,245 | 0 | 1.32 | 1.79 | 0.002 | 0.83 | 1.41 | 0.002 |
| 0.55–0.60 | 48,735 | 0 | 1.56 | 2.00 | 0.002 | 0.90 | 1.46 | 0.002 |
| 0.60–0.70 | 38,230 | 7,614 | 2.30 | 2.76 | 0.002 | 1.16 | 1.77 | 0.002 |
| ≥ 0.70 | 13,229 | 13,229 | 7.40 | 6.80 | 0.002 | 1.32 | 1.73 | 0.002 |

The p-values for tiers 1, 2 and 4 are the one-sided values in `extras/strata-without-tier3.csv`,
doubled. In the 0.60–0.70 stratum only the pairs with q < 0.05 are in the network.

**Monotonicity of the exact rates (Spearman ρ, permutation p):**
- tiers 1–4: ρ = 1.000, p = 5.0·10⁻⁶;
- tiers 1, 2 and 4: ρ = 1.000, p = 5.0·10⁻⁶ (the ratio to the null dips slightly at ≥ 0.70);
- negative strata, tiers 1–4: ρ = −0.13, p = 0.74.

## Table 3. MoDPA network against the two networks built without the VAE

All three use the same input, null, edge filter (positive associations at q < 0.05) and Leiden
settings.
Ratios are to the matched null; every p = 0.002.

| | MoDPA (VAE) | Baseline (input matrix) | Detection-only |
| --- | --- | --- | --- |
| Edges | 20,843 | 53,059 | 101,859 |
| PTM events / proteins | 5,138 / 1,731 | 3,743 / 1,390 | 4,723 / 1,513 |
| Tier 1 / 2 / 3 / 4 edges | 19 / 6 / 926 / 249 | 15 / 2 / 808 / 289 | 19 / 4 / 1,600 / 603 |
| Same-peptide edges | 8.4% | 2.8% | 2.9% |
| Tiers 1–4 supported | 5.76% (5.7×) | 2.10% (3.8×) | 2.19% (3.6×) |
| Tiers 1, 2 and 4 | 1.32% (1.8×) | 0.58% (1.3×) | 0.62% (1.3×) |
| Different-protein edges, tiers 2 and 4 | 2.0× | 1.4× | 1.4× |
| Same-peptide removed, tiers 1–4 | 1.87% (2.2×) | 0.77% (1.5×) | 0.85% (1.5×) |
| Same-peptide removed, tiers 1, 2 and 4 | 1.34% (2.0×) | 0.57% (1.4×) | 0.61% (1.4×) |
| Same-protein edges, both sites annotated vs detection-matched expectation | 0.97 | 1.00 | 0.97 |
| Tiers 1, 2, 4 by stratum, Spearman ρ (p) | 1.00 (5·10⁻⁶) | 0.16 (0.66) | 0.61 (0.066) |
| Clusters | 624 | 511 | 615 |
| Edges within a cluster | 87.5% | 62.6% | 95.0% |

## Table 4. Support by co-detection of the two PTM events (same-peptide pairs removed)

Co-detection is the Jaccard index of the runs in which each PTM event is measured. The networks
without the VAE contain no edge below 0.25 (detection-only) or few (baseline).

| Jaccard index | MoDPA edges | Supported | Baseline edges | Supported | Detection-only edges | Supported |
| --- | --- | --- | --- | --- | --- | --- |
| ≤ 0.10 | 3,858 | 1.01% | 109 | 0.92% | 0 | |
| 0.10–0.25 | 2,379 | 2.44% | 579 | 1.04% | 0 | |
| 0.25–0.50 | 4,626 | 2.31% | 12,054 | 0.68% | 15,079 | 0.90% |
| 0.50–0.75 | 4,662 | 2.81% | 29,483 | 0.85% | 72,262 | 0.86% |
| > 0.75 | 3,557 | 0.59% | 9,348 | 0.62% | 11,598 | 0.76% |

Random pairs of PTM events: median Jaccard 0.016; 44.8% share no run. MoDPA edges: median 0.48;
11.4% share no run.

## Table 5. Tier 4 support of different-protein edges against pairs of the same co-detection

Null: each edge replaced by a random tested different-protein pair of the same co-detection cell
(12 Jaccard bins × 10 deciles of the detection of the less-detected event), 1,000 times, seed 42.
p is one-sided. "Without protein-level" removes, from the edges and the background, every pair
whose shared runs come mostly (> 50%) from the 23 protein-level enrichment projects.

| | MoDPA (VAE) | Baseline (input matrix) | Detection-only |
| --- | --- | --- | --- |
| Different-protein edges | 18,908 | 51,395 | 98,555 |
| Tier 4 edges | 249 (1.32%) | 289 (0.56%) | 603 (0.61%) |
| Expected from co-detection | 0.58% | 0.55% | 0.53% |
| Ratio (p) | 2.28 (0.001) | 1.02 (0.39) | 1.14 (0.002) |
| Ratio by Jaccard bin: ≤ 0.10 / 0.10–0.25 / 0.25–0.50 / 0.50–0.75 / > 0.75 | 2.25 / 3.77 / 2.83 / 2.46 / 0.76 | 2.16 / 1.23 / 1.16 / 1.03 / 0.82 | – / – / 1.67 / 1.09 / 1.00 |
| Shared runs from protein-level projects, tier 4 edges (mean) | 1.6% | 0.6% | 0.2% |
| Tier 4 edges mostly from protein-level projects | 2 (0.8%) | 1 (0.3%) | 0 |
| Without protein-level: edges removed | 202 | 31 | 48 |
| Without protein-level: ratio (p) | 2.26 (0.001) | 1.01 (0.43) | 1.15 (0.002) |

All tested different-protein pairs: tier 4 0.476%; pairs whose shared runs come mostly from
protein-level projects, 0.37% of tier 4 pairs against 0.08% of the others.

---

## Notes for the authors

1. **Input and model description for the Methods.**
   - Ten projects with FFPE samples were removed before training (list and reasons in
     `6-check-enrichment/FFPE-projects-to-exclude.csv`). The input is 7,398 PTM events × 1,924 runs.
   - The model is wonderful_greider (cos+KL, 1024-256-64, reconstruction weight 10⁴, dropout 0.25,
     `replicate_idx` 1) from `2-VAE-code/2026-11-27-noffpe2/64d-REF/`. The Methods should say how it
     was chosen among the five replicates of this setting and the other latent sizes of the grid
     (`models_summary_v3.csv` in the grid folder).
   - The literature section of the Methods: 27,361,503 pairs, 7,398 events on 2,071 proteins,
     cosine strata from 0.25 to 0.70, 1,000 permutations, Swiss-Prot 2026_03.
2. **Statements of the current manuscript that must change.**
   - Every number of the literature section (pairs, tiers, fold changes, examples).
   - Methylation results: monomethylation has almost disappeared from the input (54 events of
     7,398) because most of it came from the FFPE projects. Phosphorylation is 86.9% of the network
     nodes.
   - The tier 1 examples are now those listed above. HSF1, RB1, H4 and ZAP70 remain; XRCC4
     Ser-327/Ser-328 and NIBAN2 are no longer tier 1 network edges. YAP1 Ser-61/Ser-164 is a new
     tier 2 edge.
3. **Reply to Reviewer 2, major point 1 (Tier 3 and protein abundance).**
   - Same-protein edges are no more often annotated than same-protein pairs of the same detection
     frequency (ratio 0.97), so tier 3 is not used as evidence any more.
   - Without tier 3 the network is still enriched (1.8-fold; 2.0-fold for different-protein edges
     and with same-peptide pairs removed), and the enrichment rises monotonically with the score.
   - Abundance acts on the model mainly through which runs detect each event. At the same level of
     co-detection, MoDPA edges are about three times as often supported as those of a network built
     on detection alone (Table 4), and the overall enrichment over the detection-only network is
     2.2-fold with same-peptide pairs removed (1.87% against 0.85%).
   - The reviewer's "26 of 28 tier 1 pairs from the same peptide" is now 17 of 19. Two tier 1 pairs
     and five tier 2 pairs link sites that cannot share a peptide.
   - Tier 4 is the tier most exposed to affinity-purification data, so it was tested separately
     (Table 5). Against different-protein pairs of the same co-detection, MoDPA edges are tier 4
     2.3 times as often (p = 0.001, one-sided), while co-detection explains tier 4 in the baseline
     (1.02-fold) and detection-only (1.14-fold) networks. The 23 protein-level enrichment projects
     supply 1.6% of the shared runs of MoDPA tier 4 edges, no more than for other edges of the same
     co-detection, and removing the pairs that depend mostly on them leaves 2.26-fold (p = 0.001).
   - Caveat for the reply: this controls which runs measure the two events, not how the model
     learned its latent space. A protein-level enrichment project could still shape the latent
     space; only retraining without these projects would exclude that.
   - Most edges, tier 4 or not, take more than half of their shared runs from a single project
     (79% of MoDPA tier 4 edges, 77% of other edges), mostly phosphopeptide-enriched projects. Two
     projects are the largest source more often for tier 4 edges than for other edges: PXD009041
     (lung, immunoprecipitation at peptide level; 14% of tier 4 edges against 2.9%) and PXD009924
     (lung cancer cell lines, non-enriched; 9.6% against 2.1%), in
     `codetection-tier4-top-projects.csv`.
4. **Reply to Reviewer 2, the 97% of significant pairs.** Now 0.077% of pairs are significant
   (20,950 of 27,361,503), and they are about ten times as often supported as the rest.
5. **Reply to Reviewer 2, minor point on a baseline on the occupancy matrix.** Table 3. The VAE
   network is smaller, more often supported, and the only one where support rises with the score.
6. **Reply to Reviewer 1 on zero imputation and enriched samples.** Edges between PTM events that
   are never or rarely measured in the same run exist (Jaccard ≤ 0.1: 3,858 of the 19,082 edges
   without same-peptide pairs; 11.4% of all edges share no run), but they are the least supported
   (1.0%). These edges arise from the zero filling. Say so rather than
   hide them.
7. **Reply to Reviewer 2, major point 3 (datasets driving clusters).** The literature search does
   not answer this. It needs the per-project shares of the clusters of this network
   (`6-check-enrichment`), and the FFPE finding of the previous network: the methylation clusters
   were driven by FFPE projects, which is why these projects were removed. The numbers of that
   analysis come from the previous network, whose results are kept on the server backup only.
8. **Cluster numbering.** The cluster IDs are those of `20261127-cosine-Leiden-clusters.csv` in the
   model folder. The enriched clusters 23 (TCOF1 and others), 14 (BAZ1B, CHERP, HDGFL2, TOP2A,
   CBX5, DEK), 29 and 10 (SRRM2, BCLAF1, MFAP1, NOP56) are mostly nuclear phosphoproteins; check
   them against the pathway analysis before citing them.
9. **Tier 2 enzyme names** come from the Swiss-Prot notes of both sites:
   - YAP1 Ser-61 and Ser-164: "by LATS1 and LATS2" on both.
   - MAPK3 Tyr-204 and MAPK1 Tyr-187: "by MAP2K1 and MAP2K2" on both.
   - HSPA5 Lys-585 and HSPA8 Lys-561: "by METTL21A". The HSPA5 note says "in vitro".
   - DNM1L Ser-616: "by CDK1 and PINK1". STMN1 Ser-38: "by CDK1, MAPK1 and MAPK3".
   - The other two tier 2 edges are on one protein: DEK Ser-243/Ser-244 (CK2, same peptide) and
     TAF15 Arg-206/Arg-570 (PRMT1).
10. **Edge filter for the Methods.** Edges are the positive associations (cosine > 0) with
    q < 0.05; there is no other cosine threshold. The networks were first built with cosine ≥ 0.6,
    but that threshold removes no significant positive pair: the smallest cosine among the
    positive pairs at q < 0.05 is 0.666 (MoDPA), 0.641 (baseline) and 0.633 (detection-only), while
    many pairs above 0.6 are not significant (30,616 of 51,459 for MoDPA). Rebuilding the MoDPA
    network with cosine > 0 gives identical edges and clusters. The positive-only condition removes
    the 107 significant negative pairs of the MoDPA list (cosine −0.67 to −0.73; the two reference
    lists have none). In the Methods: "every positive association with q < 0.05".
11. **Enrichment classes in Supplementary Data 1.** Table 5 takes the protein-level class from
    `Enrichment_broad_category`. Two rows to check before publication: PXD007740 is "Peptide-level
    enrichment" with no `Enrichment_method`, and PXD009041 is "Peptide-level enrichment" with
    method "Immunoprecipitation" (correct if it is a phosphotyrosine peptide immunoprecipitation).
    A change of class only changes the protein-level rows of Table 5 (rerun `codetection.py`).
