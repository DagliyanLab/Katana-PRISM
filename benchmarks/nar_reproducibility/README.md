# Katana-PRISM (`v1.0.9`) — Manuscript Benchmark & Reproducibility Suite

[← Back to Katana-PRISM Root](../../README.md) · [Interactive Documentation & Live Portal](https://taratype0.github.io/Katana-PRISM/) · [Zenodo Archival DOI (`10.5281/zenodo.25289495`)](https://doi.org/10.5281/zenodo.25289495)

This directory contains the standalone verification script (`reproduce_nar_benchmarks.py`), cryptographic provenance manifest (`PROVENANCE_MANIFEST_v107.tsv`), and all **`52` pre-computed benchmark summary tables** (`tables/*.tsv`) accompanying the *Nucleic Acids Research* manuscript:

> **Katana-PRISM: an integrated framework for alternative splicing analysis across bulk and full-length single-cell RNA-seq**

---

## 1. Quick Integrity Check (10 Seconds)

Verify that all `52` bundled `.tsv` tables match their expected schemas, statistical invariants, and manuscript summary metrics:

```bash
python benchmarks/nar_reproducibility/reproduce_nar_benchmarks.py --verify-bundled
```

---

## 2. Full Re-Execution from Public Raw Datasets

Recompute the primary ENCODE/GEO benchmark tables directly from raw public `rMATS` outputs and an indexed `GRCh38` reference genome:

```bash
python benchmarks/nar_reproducibility/reproduce_nar_benchmarks.py \
  --splicetools-dir /path/to/public_encode_rmats \
  --hg38-fasta /path/to/GRCh38.primary_assembly.genome.fa \
  --out-dir benchmarks/nar_reproducibility/tables
```

---

## 3. Map of Bundled Tables (`tables/*.tsv`) to Manuscript Figures & Supplementary Tables

| Manuscript Figure / Table | Bundled Reproducibility Tables (`tables/`) | Benchmark Scope & Key Endpoints |
| :--- | :--- | :--- |
| **Figure 1 & Table S1**<br>*Platform & `SpliceManifold` (`PS-DAS`)* | `fig1_ps_das_rescued_eclip_validation.tsv`<br>`fig1_ps_das_downstream_splicetrace_utility.tsv`<br>`fig1_ps_das_same_condition_pure_null.tsv`<br>`tableS1_zero_resort_bam_concordance.tsv` | Jeffreys `SE ≤ 0.16` + asymmetric rescue across ENCODE knockdowns & `GSE206660` (`PTBP2` / `NegA`): `-69.5%` background noise reduction with `74.6%` asymmetric switch retention, binomial depth-thinning concordance (`50%` & `25%` depth), physical HepG2 eCLIP enrichment on rescued exons, pure replicate-swap nulls, and `744/744` (`r = 1.000000`) coordinate-BAM vs FASTQ equivalence. |
| **Figure 2, Fig. S1 & Table S2**<br>*`SpliceTrace` 13-Channel Map, CLIP & Proteome* | `fig2c_splicetrace_exact_and_ablations.tsv`<br>`fig2d_44pwm_ptb_retrieval_summary.tsv`<br>`fig2e_hepg2_eclip_locus_and_event_validation.tsv`<br>`tableS2a_native_rmaps3_all18_cohorts.tsv`<br>`tableS2a_untruncated_rmaps2_169rbp_all18.tsv`<br>`tableS2_bulk_heteroskedastic_null_calibration.tsv`<br>`tableS2_bulk_real_design_heteroskedastic_stress.tsv` | 18 bulk RBP knockdown & negative-control cohorts across `169` human / `168` mouse RBPs (`621` PWMs): `0 / 0 / 0` false positives on negative controls under continuous 13-channel FWL + gene-block `maxT` (vs `21 / 27 / 3` unadjusted No-FWL and `10 / 26 / 29` native `rMAPS3`), shared 44-PWM PTB retrieval vs `MAPP` & `tappAS`, physical HepG2 IDR eCLIP & neuronal `PTBP2` CLIP odds ratios, heteroskedastic Rademacher stress tests, and bilateral ENCODE ORF/`50-nt EJC` NMD/Swiss-Prot benchmarks vs `SpliceTools` & `SpliceImpactR`. |
| **Figure 3, Figs. S2–S3 & Table S3**<br>*`SpliceLink` Multi-Donor Co-Splicing Networks* | `fig3d_gse122380_fair_wgcna_and_djexpress.tsv`<br>`fig3d_gse122380_per_donor_5000.tsv`<br>`fig3e_gse122380_crossfold_stability.tsv`<br>`fig3f_longitudinal_ar_calibration.tsv`<br>`fig2_gse62669_splicelink_vs_wgcna_mantel.tsv` | 5-fold whole-donor cross-validation across `297` human iPSC cardiogenesis libraries from `19` donors (`GSE122380`) comparing `SpliceLink` (`R/WGCNA` reference & default `Python` excess-variance backends) against standard `WGCNA` and `DJExpress` on held-out trajectory `r`, cross-gene module coherence gap, and 5-fold partition ARI, plus `GEUVADIS` (`N = 464`), `GSE62669` (`N = 60`, vs `WGCNA` & `Mantel-CoSplicEx`), and `AR(1)`-calibrated dropout manifold benchmarks. |
| **Figure 4 & Tables S4–S5**<br>*Cross-Module RBP Bridge & Proteome Remodeling* | `fig4a_gse122380_module_rbp_bridge_distal500.tsv`<br>`fig4a_multigeometry_sensitivity.tsv`<br>`fig4_causal_alluvial_flows.tsv`<br>`fig4c_bridged_vs_orphan_coding_flows.tsv`<br>`fig4d_deconvolution_vs_competitors.tsv`<br>`fig4_deconvolution_vs_competitors.tsv`<br>`fig4_splicelink_module_eigengenes_297samples.tsv`<br>`fig4_splicelink_module_proteome_consequences.tsv` | Within-network 12-window FWL module-to-RBP motif enrichment across `4,310` strictly GENCODE-paired `M1–M4` junctions (`15` study-wide `FWER ≤ 0.05` pairs in cardiogenic `M1/M2`, `0` false positives in donor-baseline `M3/M4`), 50-trial null calibration (`0.0%` null FWER vs `22%–52%` unadjusted MWU), and `625` coding module switches (`GABBR1`, `TPM1`, `SETD5`, `SNRNP70`). |
| **Figure 5, Fig. S4 & Table S6**<br>*Single-Cell `Smart-seq2/3` Suite* | `fig5a_*` through `fig5f_*`<br>`fig5e_gse270928_scsplicelink_modules.tsv`<br>`fig5e_tasic_71mice_scsplicelink_vs_pooled_acorde.tsv`<br>`tableS6_event_coordinate_mapping_audit.tsv`<br>`tableS6_missing_coverage_null_check.tsv`<br>`tableS6_semisynthetic_sigma_het_sweep.tsv` | Human `CD4+` T-cell `Smart-seq3` (`GSE270928`: `4.0×` higher state PERMANOVA `R²` than `MARVEL` mean imputation, expression-silent switching, `SLAMF1` / `PTPRC` domain remodeling, `CASREL`/`MRAS`/`Psix` comparisons), `Tabula Muris` (`D = 7` mice: `2.86%` heart / `0.00%` brain null FWER & `σ_het` sweep vs `70.0%` cell-pooled Wilcoxon), `Tasic` `71`-mouse cortical holdout (`6.3×` higher held-out co-usage `r` than `acorde`), and `Longcell` `N = 1` CRISPR queries. |
| **Supplementary Fig. S5 & Table S7**<br>*Hyperparameter & Component Ablations* | `tableS7a_ps_das_tau_sensitivity.tsv`<br>`tableS7b_splicetrace_exon_gc_ablation.tsv`<br>`tableS7b2_splicetrace_component_and_vif_ablations.tsv`<br>`tableS7c_splicelink_biweight_tail_sensitivity.tsv`<br>`tableS7d_manifold_and_treecut_sensitivity.tsv` | Systematic one-factor and grid sweeps across `SpliceManifold` (`τ_SE`, `min N_eff`, prior `κ`, `kNN k`), `SpliceTrace` (exonic GC inclusion, mature-RNA channel removal, event- vs gene-block permutation, 6-covariate `VIF ≤ 3.35`), and `SpliceLink` (Tukey biweight floor `c`, reference scaling `u₀`, and Dynamic Tree Cut `deepSplit × mergeCutHeight`). |

---

## 4. Primary Public Data Accessions

All benchmark cohorts are publicly available without access restrictions:
- **ENCODE RBP Knockdowns & HepG2 IDR eCLIP:** [encodeproject.org](https://www.encodeproject.org/)
- **Human iPSC Neuronal `PTBP2` Knockdown / `NegA` Controls & CLIP:** `GSE206660`, `GSE206650`
- **Human Longitudinal Cardiomyocyte Differentiation (`297` libraries, `19` donors):** `GSE122380`
- **GEUVADIS Lymphoblastoid Cohort (`464` donors):** `ERP001942`
- **Mouse Striatal Allelic Series (`60` libraries):** `GSE62669`
- **Human `CD4+` T-Cell Full-Length `Smart-seq3`:** `GSE270928`
- **Mouse Multi-Organ `Tabula Muris` `Smart-seq2`:** `GSE109774`
- **Mouse Adult Visual Cortex `Smart-seq` (`71` mice):** `GSE71585`
- **Single-Cell CRISPR RBP Perturbation (`Longcell`):** `GSE295932` (`GSM8961554`)
