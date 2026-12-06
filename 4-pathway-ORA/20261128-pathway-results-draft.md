# Pathway analysis and data sources of the clusters: draft for the manuscript and the replies

**Network:** model wonderful_greider of grid `2-VAE-code/2026-11-27-noffpe2`
(`64d-REF/20261127-1955-s546501087-wonderful_greider`), positive associations with q < 0.05
(20,843 edges, 5,138 PTM events on 1,731 proteins), weighted Leiden partition
`20261127-cosine-Leiden-clusters.csv` (624 clusters).

**Sources:** every number below comes from
`2026-11-28-wonderful_greider-noffpe-Reactome-local-v97-detected-background/`:

- `cluster-summary.csv`, `cluster-sizes.csv` and `cluster-composition-*.csv`: cluster size and PTM
  composition;
- `enrichment-all-clusters.csv` (Supplementary Data 5) and `ora-run.log`: pathways;
- `cluster-dataset-shares.csv`, `cluster-top-projects.csv` and `cluster-dataset-shares.log`: data
  sources.

The data-source files were re-run on 2026-12-01 with the revised Supplementary Data 1, which no
longer has the class Other: every project is now non-enriched, peptide-level enriched or
protein-level enriched. Only the enrichment-class columns changed; project shares, numbers of
projects and p-values are unchanged.

This draft replaces `20261126-pathway-results-draft.md`, which describes the earlier network.

---

## 1. Methods paragraphs

**Pathway over-representation.** For each Leiden cluster with at least 20 distinct proteins, the
proteins carrying its PTM events were tested for over-representation of Reactome pathways (release
97, human). The background was the set of proteins detected in the input matrix, that is, every
protein with at least one PTM event (2,071 proteins, of which 1,460 are annotated in Reactome). We
used a one-sided hypergeometric test in which every count is a number of distinct proteins,
restricted to proteins annotated in Reactome. Pathways with at least one cluster protein were
tested, and p-values were corrected with the Benjamini–Hochberg procedure within each cluster.
Pathways with FDR < 0.01 are reported (Supplementary Data 5). Redundant pathways were removed with
the Reactome hierarchy, keeping the most specific significant pathway of each branch.

**Data sources of the clusters.** For each tested cluster, we counted the detections of its PTM
events in each project, that is, the number of runs of the project in which each PTM event was
measured. We report the share of the largest project, the number of projects needed to cover half
of the detections, the effective number of projects (inverse Simpson index of the project shares)
and the share of each enrichment class of Supplementary Data 1. Detections are concentrated in a
few large projects across the whole network, so any set of PTM events has a dominant project.
Each cluster was therefore compared with 1,000 random sets of network PTM events with the same
size and the same composition by modification type and detection-frequency tertile (one-sided
empirical p-values with add-one correction).

## 2. Results text

**Overview.** The network contains 5,138 PTM events on 1,731 proteins in 624 clusters.
Phosphorylation accounts for 4,466 PTM events (86.9%). Twenty-seven clusters contain at least 20
proteins and were tested, and 21 of them are dominated by phosphorylation (at least 50% of their
PTM events). Nine clusters are enriched for at least one Reactome pathway (197 pathway–cluster
pairs, 107 after removing redundant pathways), and 18 are not. Only 5 of the 21
phosphorylation-dominated clusters are enriched. Against a background that is itself mostly
phosphoproteins, most phosphorylation clusters are not distinctive at the pathway level.

**Data sources.** Detections are concentrated across the whole network: the largest project
supplies 30% of all detections of the network PTM events, three projects supply half, and the
effective number of projects is 7.5. Compared with random sets of PTM events of the same
composition, 18 of the 27 tested clusters draw more of their detections from their largest
project than expected (p ≤ 0.05). In 10 clusters, one project supplies at least half of the
detections. Twenty of the 21 phosphorylation-dominated clusters draw 83% to 98% of their
detections from phosphopeptide-enriched projects, as expected for a modification measured mostly
after enrichment. The exception is cluster 13, which draws 49% of its detections from PXD010271,
a non-enriched project. Protein-level enrichment projects, such as affinity purification, supply
at most 14% of the detections of any tested cluster. We therefore report the
data sources of each enriched cluster together with its pathways (Table P1), and interpret only
clusters supported by many projects.

**Clusters supported by many projects.**

*Cluster 17: tyrosine kinase signalling.* All 78 PTM events are phosphorylation, 60 of them on
tyrosine, and 51 of the 61 proteins carry a phosphotyrosine. The cluster is enriched for 85
pathways (44 non-redundant). These are led by "PI5P, PP2A and IER3 regulate PI3K/AKT signaling"
(FDR 3.2·10⁻⁶; EGFR, MET, GAB1, IRS2, PIK3R2, LCK, MAPK1, MAPK3) and "Constitutive signaling by
aberrant PI3K in cancer" (6.1·10⁻⁵). They also include the VEGFA–VEGFR2 pathway (7.8·10⁻⁴; PTK2,
BCAR1, PXN, PRKCD, MAPK14) and the RAF/MAP kinase cascade (1.2·10⁻³; EGFR, MET, SHC1, PTK2,
PTPRA). Its detections come from 78 projects. The largest project supplies 22%, which is no more
than expected for random sets of the same composition (p = 0.91), and 92% come from
phosphopeptide-enriched projects. Cluster 17 therefore groups receptor and adaptor tyrosine
phosphorylation measured consistently across many phosphotyrosine studies.

*Cluster 10: RNA processing.* Of its 118 PTM events, 116 are phosphorylation (113 on serine), on 49
proteins. It is enriched for "mRNA splicing – major pathway" (FDR 4.6·10⁻³; SRRM1, SRRM2, MFAP1,
PRP4K, DDX41, DDX42, DHX16, RBM10, HNRNPU, YBX1) and "rRNA modification in the nucleus and cytosol"
(8.7·10⁻³; NOP56, DKC1, UTP18, MPHOSPH10, THUMPD1). Its detections are spread over 80 projects.
The largest supplies 20%, which is less concentrated than random sets (p = 1.0).

*Cluster 2: cerebrospinal fluid and nervous-tissue proteins with non-phosphate modifications.* This
is the only tested cluster with all eleven modification types: citrullination (38.7%),
phosphorylation (24.1%), dehydration (16.6%) and others. It holds nine citrullinated sites of
myelin basic protein (MBP) and modified sites of GFAP, NEFM, VIM and CNP, together with plasma
proteins. This mixture is typical of cerebrospinal fluid, and the two largest sources of the
cluster are cerebrospinal fluid projects (PXD009624 and PXD010690, together 18% of its
detections). It is enriched for 74 pathways (42 non-redundant), led by platelet degranulation (FDR
1.4·10⁻¹⁰; fibrinogen α, β and γ, A2M, APOA1, SERPINA1, TF, KNG1, CLU, FN1). Other enriched
pathways are regulation of IGF transport by IGFBPs, post-translational protein phosphorylation and
the complement cascade (4.3·10⁻⁵ each). It is the least concentrated cluster: 143 projects, the
largest supplying 9%, an effective number of projects of 29.5 against 19.1 for random sets, and
67% of its detections from non-enriched projects. The pathways reflect abundant extracellular and
tissue proteins detected in many studies rather than a shared regulatory process.

**Clusters supported by many projects with a dominant one.** Cluster 12 (111 PTM events:
citrullination 41%, dehydration 25%, mono-, di- and trimethylation together 26%) is enriched for
aggrephagy (FDR 3.8·10⁻⁵) and the HSP90 chaperone cycle (1.1·10⁻³), through HSP90AA1, HSPA8,
tubulins, dynein and vimentin. Cluster 21 (62 PTM events, acetylation 29%) is enriched for aerobic
respiration (1.7·10⁻³; ATP5F1A, ATP5PO, UQCRC1, ETFB, LDHB, PKM) and RNA metabolism pathways. Both
clusters draw on many projects (11 and 6 projects supply half of the detections), and most of
their detections come from non-enriched projects (66% and 61%). However, their largest project
supplies more of their detections than expected (PXD008178 18%, PXD009924 25%; p = 0.001 each).

**Clusters driven by one project.** Four enriched clusters draw about half or more of their
detections from a single project, and we do not interpret them biologically:

- cluster 13 (phosphorylation; miscellaneous transport and binding events: ADD1, ADD2, ADD3,
  DMTN): 49% from PXD010271 (brain and other tissues);
- cluster 16 (phosphorylation; ESCRT: CHMP2B, MVB12B, VPS4A, VPS4B): 45% from PXD007898;
- cluster 18 (phosphorylation; senescence-associated heterochromatin foci and apoptotic DNA
  fragmentation, through histone H1 and RB1): 72% from PXD007740;
- cluster 19 (ubiquitination 36%; "AUF1 binds and destabilizes mRNA", proteasome subunits): 71%
  from PXD006201.

**Figure 4b legend (draft).** Reactome pathways over-represented in the MoDPA clusters (FDR < 0.01,
Benjamini–Hochberg within each cluster), tested against the 2,071 proteins detected in the input
matrix. Colour: −log10 FDR. Only clusters with at least 20 proteins were tested. Clusters marked
with a dagger (†) draw about half or more of their detections from one project (Table P1).

## Table P1. Enriched clusters: pathways and data sources

The share of the largest project, the effective number of projects and the shares of the
enrichment classes refer to the detections of the cluster's PTM events. p: one-sided, against 1,000
random sets of PTM events of the same size and composition (modification type × detection-frequency
tertile).

| Cluster | PTM events / proteins | Dominant PTM | Pathways (non-redundant) | Top pathway (FDR) | Projects | Largest project (share, p) | Effective projects (random) | Non-enriched / peptide-level / protein-level |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 17 | 78 / 61 | Phospho 100% (pY 77%) | 85 (44) | PI3K/AKT regulation (3.2·10⁻⁶) | 78 | PXD009041 22% (0.91) | 9.8 (7.4) | 7% / 92% / 1% |
| 10 | 118 / 49 | Phospho 98% | 4 (2) | mRNA splicing (4.6·10⁻³) | 80 | PXD009560 20% (1.0) | 9.7 (5.3) | 4% / 94% / 2% |
| 2 | 253 / 171 | Citrullination 39% | 74 (42) | Platelet degranulation (1.4·10⁻¹⁰) | 143 | PXD009624 9% (1.0) | 29.5 (19.1) | 67% / 23% / 10% |
| 12 | 111 / 79 | Citrullination 41% | 14 (6) | Aggrephagy (3.8·10⁻⁵) | 147 | PXD008178 18% (0.001) | 20.1 (27.4) | 66% / 25% / 9% |
| 21 | 62 / 51 | Acetylation 29% | 8 (5) | Aerobic respiration (1.7·10⁻³) | 97 | PXD009924 25% (0.001) | 11.7 (24.7) | 61% / 26% / 14% |
| 13† | 107 / 54 | Phospho 95% | 1 (1) | Misc. transport and binding (7.0·10⁻⁴) | 57 | PXD010271 49% (0.001) | 3.6 (7.4) | 61% / 39% / 0% |
| 16† | 82 / 57 | Phospho 98% | 2 (2) | ESCRT (6.0·10⁻³) | 51 | PXD007898 45% (0.001) | 4.3 (7.2) | 5% / 94% / 1% |
| 18† | 75 / 61 | Phospho 92% | 2 (2) | SAHF formation (1.8·10⁻³) | 51 | PXD007740 72% (0.001) | 1.9 (6.6) | 3% / 96% / 1% |
| 19† | 66 / 60 | Ubiquitination 36% | 7 (3) | AUF1 destabilizes mRNA (7.4·10⁻⁴) | 72 | PXD006201 71% (0.001) | 2.0 (9.3) | 17% / 80% / 2% |

† About half or more of the detections come from one project. The class shares add up to 100%
apart from rounding.

## 3. Discussion and Abstract

- Replace the methylation and translation statements of the previous version. Monomethylation has
  almost disappeared from the input (54 of 7,398 PTM events).
- Suggested Discussion sentence: "Tracing each cluster back to the projects that measured it showed
  that several clusters reflect a single study. The clusters supported by many studies describe
  receptor tyrosine kinase signalling (cluster 17) and RNA processing (cluster 10), together with
  a cluster of cerebrospinal fluid and nervous-tissue proteins carrying citrullination and other
  non-phosphate modifications (cluster 2)."
- Abstract: name tyrosine kinase signalling as the example of a pathway-level grouping.

## 4. Reply to Reviewer 2 (to be finalised from the manuscript text)

**Background of the enrichment analysis.**

> We agree. The enrichment analysis is now performed against the proteins detected in our data
> rather than the whole human proteome. We reimplemented the Reactome over-representation analysis
> on the flat files of Reactome release 97, so that the background could be set to the 2,071
> proteins carrying at least one PTM event in the input matrix (1,460 of them annotated in
> Reactome). The test is hypergeometric on distinct proteins, with Benjamini–Hochberg correction
> within each cluster. As the reviewer expected, the restricted background removes most
> enrichments: of 27 tested clusters, 9 remain enriched (197 pathway–cluster pairs), and only 5 of
> the 21 phosphorylation-dominated clusters. The Methods, Results and Supplementary Data 5 are
> updated.

**Point 3: datasets driving the clusters.**

> We thank the reviewer for this suggestion, which we followed and which changed the
> interpretation. For every tested cluster, we now report which projects supply the detections of
> its PTM events, compared with random sets of PTM events of the same size and composition
> (Methods; Table P1; Supplementary Table X). In the previous version, this analysis showed that the
> methylation clusters were driven by projects with formalin-fixed, paraffin-embedded (FFPE)
> samples, in which formalin can create methylation-like adducts. We therefore removed the ten
> projects that contain FFPE samples and retrained the model; all results in the revised
> manuscript are based on this input. In the new network, several clusters still reflect a single
> project, and we no longer interpret them biologically (clusters 13, 16, 18 and 19).
> Phosphorylation clusters draw most of their detections from phosphopeptide-enriched projects, as
> expected. Protein-level enrichment projects, such as affinity purification, supply at most 14% of
> the detections of any tested cluster. The clusters we discuss are supported by many projects:
> tyrosine kinase signalling (cluster 17; 78 projects, the largest supplying 22%), RNA processing
> (cluster 10; 80 projects, 20%) and a cluster of cerebrospinal fluid and nervous-tissue proteins
> (cluster 2; 143 projects, 9%). We agree that this view is more informative than pathway
> enrichment alone, and we report both.

---

## 5. Notes for the authors

1. **Counts.** Significant and non-redundant (keep-specific) pathways per enriched cluster: 2:
   74/42, 10: 4/2, 12: 14/6, 13: 1/1, 16: 2/2, 17: 85/44, 18: 2/2, 19: 7/3, 21: 8/5.
2. **Stale reply in the comments file.** The current Reactome reply to Reviewer 2 in
   `MoDPA-reviewers-comments-3.docx` describes the earlier network: 2,533 background proteins
   (1,808 in Reactome), 7 of 26 enriched clusters, 689 pathway–cluster pairs, and methylation
   clusters with ribosome, translation, histone and collagen pathways. Replace it with section 4.
3. **FFPE numbers in the reply.** The statement that the methylation clusters of the previous
   network were driven by FFPE projects rests on the analysis of the earlier network (kept on the
   server backup). Check the numbers you want to quote there (for example, PXD009868 supplied
   80–85% of the detections of two methylation clusters, and the three first FFPE projects 71% of
   all monomethylation detections). Keep FFPE out of the Results text; mention it in the Methods
   and in the reply only.
4. **Tissue labels in Supplementary Data 1.** Corrected on 2026-11-28: PXD009624 and PXD010690
   (the two largest sources of cluster 2) are cerebrospinal fluid, PXD007592 is skin (integument)
   and PXD007873 brain. The thirteen other rows with the wrong tissue "insect adult cerebral
   ganglion" were corrected the same day.
5. **Cluster 2 and the abundance concern.** Cluster 2 is the least dataset-driven cluster, but its
   pathways (platelet degranulation, complement, IGFBPs) are carried by abundant plasma proteins,
   which cerebrospinal fluid also contains. Citrullination has the same mass shift as deamidation,
   and dehydration can arise during sample preparation. Describe it cautiously, as above, or leave
   it out.
6. **Cluster 17 is the strongest result.** It is pathway-coherent, phosphotyrosine-specific and not
   more concentrated than random sets of the same composition. The literature search also finds
   tier 1 phosphotyrosine pairs there (EPHA2 Tyr-588/Tyr-594, PTK2 Tyr-576/Tyr-577, PRKCD
   Tyr-313/Tyr-334) and the tier 2 pair MAPK3 Tyr-204 / MAPK1 Tyr-187.
7. **Supplementary Table X** would be `cluster-dataset-shares.csv` (all 27 tested clusters) and
   `cluster-top-projects.csv` (five largest projects per cluster).
8. **Supplementary Data 4** is `SuppData4-Clustered-network-min-cosine-0.6-noffpe.cys` (built
   2026-11-28 from the same network, partition and pathway results). Its subnetworks are the nine
   enriched clusters, and a star marks the five interpreted in the text (2, 10, 12, 17 and 21). The
   Figure 4b legend and Table P1 therefore use a dagger, not a star, for single-project clusters.
   The network is filtered at q < 0.05 (smallest cosine 0.666); the caption should say so.
9. **Two cluster-source analyses.** `6-check-enrichment/cluster-dataset-shares.ipynb` does a
   similar analysis with a simpler null (random network PTM events, not matched for modification
   type and detection frequency) on the 33 clusters with at least 20 PTM events. Its conclusions
   agree, but quote this script's numbers in the manuscript, because they come from the matched
   null and the same 27 clusters as the pathway analysis.
