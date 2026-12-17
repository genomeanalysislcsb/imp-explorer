# Changelog

## unreleased

- `fraction`: abundance of the fraction's reads in the MAGs of the main run (IMP3 remap:
  `remapping/Stats/<omic>/<omic>.bin_abundance.tsv`) as `bin_abundance` of `<omic>_<suffix>_remap`, with the main
  run's bin ids (e.g. which intracellular MAGs are found in the extracellular DNA / RNA); `cohort` adds the layer
  `mag.genus.<omic>_<suffix>_remap` when present.
  Documented in docs/fractions.md, data-model.md and imp3-files.md (tested on Expobiome: mg_ext_remap and
  mt_ext_remap with the 282 MAGs of BHC01, BHC02, KPC27).
- `export` and `fraction` write each sample's tables to disk as soon as they are read (new module `stream.py`)
  and assemble every table at the end piece by piece, instead of keeping all samples in memory (COVALUX P9). Memory
  of the main process is then about one sample (Expobiome v0.5 with smORFs and contig taxonomy: killed with ~14 GB
  before). `fraction` reads the release's existing tables in batches. Column types that differ between samples
  (int / float / text / empty) are unified when the Parquet file is written.
- `cohort`: default layers include `contig.species.mt` (contig taxonomy at species level for the metatranscriptome;
  only `contig.genus.mt` was in the defaults, while mg and the fractions had genus and species).
- **smORFs** (`imp3 smorf`): new table `smorfs`, one row per smORF and sample (`Analysis/smORF/<sample>.smorf_table.tsv`):
  protein id `<prefix>_<16 hex of the protein's MD5>` (the same protein has the same id in every sample, as in the
  study's protein database; `--protein-prefix`, e.g. EXPO), MAG (`bin_id`), start / RBS status, metaproteomics status,
  Pfam, closest GMSC sequence, mg / mt reads and support. `--smorfs all|supported|validated|none` (default all).
  Reads per GMSC family (`gmsc_class` family) and per Pfam domain of the smORFs go to `functions` as databases
  `smorf_gmsc_family` and `smorf_pfam`, so the Functions page and cohort layers (`smorf_gmsc_family.mg` ...) work
  for smORFs. `fraction` adds the smORFs of a fraction's own assembly with `fraction` = suffix.
- **Contig taxonomy from IMP3** (`imp3 contigtax`): `export` and `fraction` read each sample's
  `Analysis/taxonomy/mmseqs2/<assembly>.mmseqs2.contig.lca.tsv.gz` without a pattern (`--contig-taxonomy auto`, the
  new default; `none` switches it off; a pattern still reads older runs). The classified share of contigs and bp,
  overall and per rank (`<assembly>.mmseqs2.contig.stats.tsv`), goes to the qc table (omic = assembly, metrics
  `contigtax:<level>:contigs_pct` / `bp_pct`).
- QC fixes from the COVALUX comparison (Amar Cosic): the lineage of rare genera (plants, eukaryotic microbes in a
  few samples) is read from the reports of samples that have them, and a genus still without a lineage is a suspect,
  not a contaminant, by `rna_no_dna`; `batch` alone makes no suspect when the batch column is confounded with the
  group (V ≥ 0.5); sourmash sketches next to the release (`<release>.qc_sourmash`), not inside it; `environment.yml`
  has the bioconda channel (sourmash); `cohort` release tables convert types after joining the designs (ArrowInvalid
  with a column numeric in one design and object in another). Docs: sample / participant ids in QC reasons.
- `imp-explorer fraction`: remap mapping share also from older IMP3 runs without flagstat (featureCounts CDS
  summaries in `remapping/annotation/`). `map_low` needs a drop of at least 0.05 below the median besides z ≤ −3.5
  (tight distributions such as mt at ~0.97 flagged 0.94).
- `imp-explorer fraction --remap-only` (e.g. mt_ext after mg_ext, same `--suffix`) no longer removes the bins of the
  earlier fraction run; bins are replaced only by a run that reads bins.
- **Identity of the further libraries in `imp-explorer qc`**: extracellular mg / mt and sRNA-Int / sRNA-Ext libraries
  are checked against every mg like the mt (rarity-weighted shared taxa; sRNA: taxa of the rRNA reads, genus level
  gives checks only), and by the share of their reads mapped to the assembly of their sample (mt, IMP3 remap of the
  ext fractions, sRNA-IMP), which drops for a library of another person (robust z, `map_low`). Table
  `qc_identity_libraries`; flags in `sample_qc` of those layers; card on the QC page, section in the cohort report.
  `imp-explorer fraction` reads the remap flagstat (`<omic>_<suffix>_remap`: `mapped_fraction`).

- **Subgroups: several group columns in one cohort run** (`--group-col group,subgroup_pd,...`): one analysis per
  column on the samples with a value in it (samples without a value are not part of that column's analysis; also
  with one column), results in `cohort/<column>/`, `--group-order` / `--reference` per column
  (`column:value; ...`); release tables with `group_col` and the settings per column in the manifest
  (`cohort_designs`); a group-column selector on the Cohort page. Covers sample subsets and several designs per
  release (COVALUX feedback, P3 / P4) without workaround columns.
- app: group columns that only the cohort run had (`cohort --metadata`, e.g. a subgroup column) are added to the
  samples, so they appear in 'group by' on every page.
- `environment.yml`: sourmash (optional, `imp-explorer qc --sourmash`); pyproject extra `qc`.

- **Provenance**: the release manifest (`provenance`) and `cohort.settings.json` record which code made them: version,
  git commit of the imp-explorer checkout (`-dirty` with local changes), Python and package versions, command line,
  host, time (before: only the version, 0.5.0). New command `imp-explorer doctor`: the same, plus the optional packages
  each command finds.
- cohort: missing optional packages (scipy; matplotlib for the report) are reported before any work; before, the run
  failed at the report step after the statistics and left an incomplete folder.
- cohort models: samples in a level with fewer than 3 samples are left out of that model (and named in the models
  overview) instead of skipping the model for the whole layer (COVALUX: no fit by visit because one visit had 2
  samples).
- cohort: the layer matrices in `tables/` are written gzipped (`cohort.<layer>.counts.tsv.gz`): most of a cohort
  folder, written again for every design.
- **Study checks in `imp-explorer qc`** (after the QC of the COVALUX analysis, A. Cosic): MG-MT identity check
  (rarity-weighted shared species, z per mg, margin own vs other person; check -> WARN, strong check -> FAIL of the mt
  layer), contaminant genera without blanks (mt RNA without DNA, library batch, Salter et al. 2014 kit list minus the
  habitat's genera, low input) with the contaminant load per sample, QC metrics compared between groups (per
  participant with `--participant`) and group vs batch (Cramér's V). New options `--group-col` (as in `cohort`), `--participant`,
  `--batch`, `--confound`, `--conc`, `--habitat`, `--kit-list`, `--identity-*`, `--no-checks`; tables `qc_identity`,
  `qc_contaminant_rules`, `qc_contaminant_load`, `qc_balance`, `qc_confounding`; new cards on the QC page.
- cohort: contaminant genera of `imp-explorer qc` are removed from the Kraken2 genus / species layers of their omic
  (`--contaminants auto`, default; `off` keeps them).
- qc contaminants: lineage from the Kraken2 reports; plants and animals left out (`non_microbial`); RNA without DNA
  of eukaryotic microbes or of genera resident in the gut of other samples (cross-talk) only makes a suspect;
  `--exempt`. Report section *Study QC checks* (identity, contaminants, balance, group vs batch).
- qc `--sourmash` (optional): the flagged mt libraries are checked with k-mer sketches of the preprocessed reads
  (containment of the mt in its own and in the matched mg, unflagged controls for scale); `sm_own`, `sm_other`,
  `sm_shift`, `sm_verdict` in `qc_identity` (verdict calibrated on the controls: shift >= 0.5 of the typical own vs
  cross-person difference); a strong check the reads do not confirm becomes WARN. The lineage is also read from
  Bracken's Kraken-style reports and other `*kraken*report*` files of the IMP3 folder.
- qc `--imp-root` for releases with relative `imp_dir` (the default of export); export records the root in the
  manifest (`sources.imp_root`), which qc uses when the option is not given.

- cohort: **read processing** section in the report (every sample, flags not applied): read pairs after trimming and
  after all filters, share of the trimmed reads removed per filter (`mg_host_fraction` / `mt_host_fraction`: human
  genome and transcriptome steps together; `*_phix_fraction`; from the IMP3 read numbers per step), rRNA share,
  overlapping mates, insert size peak and duplication (fastp; read by `export` from now on), mapping; median [IQR]
  and range overall and per group (`stats/cohort.read_processing.tsv`). New WARN rules `--max-host-fraction`
  (0.05), `--max-rrna-fraction` (0.9), `--min-mapped-fraction` (0.5); `tables/cohort.sample_qc_metrics.tsv` lists
  every sample with its metrics, `qc_level` and `qc_reasons` for exclusion downstream.

- cohort: mt/mg ratio layers are missing where a feature has < 10 metagenome reads in a sample (before: CLR(0) − CLR(0), i.e. the sample's mt vs mg offset, which turned sparse features into presence/absence tests); features are compared on the samples with a ratio, with >= `--ratio-min-n` (10) per side. Changes the results of all `ratio.*` layers.

- **Taxon-resolved activity**: `imp-explorer networks --activity` imports IMP-metabolic's `taxon_activity` (genus ×
  KEGG pathway metaG / metaT) as `met_taxon_activity`; the cohort analysis tests it as layers `met.taxon.mg`,
  `met.taxon.mt` and `ratio.met.taxon` (by default when present).

- modules: Mantis' `kegg_modules.tsv` of other Mantis versions (other column names, completeness in %) are read;
  an unknown layout no longer fails the sample (86 of 180 Expobiome samples): the community is then scored from
  `sample_kos` with the KEGG definitions, and the log lists the columns found.

- **Help** link in the top bar: opens the documentation section of the page shown; documentation of the Modules and
  Networks pages and of the metabolic layers of the cohort analysis.
- Top-bar filter: identifier columns of the metadata (unique per sample, e.g. run accessions) are no longer offered.
- Networks page: properties as floating-point values before the adjustment for genes (integer columns could fail
  with recent pandas, leaving the plots unchanged).

- **KEGG modules** (`imp-explorer modules`, page *Modules*): community completeness of every KEGG module from
  Mantis (`kegg_modules.tsv`) and the same score for each MAG from the KOs of its genes (Mantis `sample_kos.tsv`,
  gene → contig from the annotation GFF, contig → bin); module definitions downloaded from KEGG REST
  (`--download`). The page shows the most variable modules, group tests, which taxa carry a module in which sample,
  and the module profiles of the taxa across the cohort (share of their MAGs with the module). Tables `modules` and
  `module_info`. First step of the network module. With definitions, the community is scored with the same
  current KEGG definitions as the MAGs (`source` kegg); Mantis' own scores (older definitions of its installation,
  about 10 % of the modules differ) are used only without them (`source` mantis).
- **Metabolic networks** (`imp-explorer networks`, page *Networks*): results of
  [IMP-metabolic](https://github.com/genomeanalysislcsb/IMP-metabolic) in the release (`met_topology`, `met_hubs`,
  `met_mag_coverage`, `met_pan_summary`, `met_community_reactions`, `met_reactions`): network properties of the
  communities by group with tests, MAG coverage, reactions present more often in one group (with equations and
  ECs), pan-reactomes per rank (core share vs number of MAGs), hub metabolites; for the specific, all or active
  (expressed, metaT) reactions; keystone reactions (Roume et al. 2015: load points with high metaT / metaG) per
  group when IMP-metabolic wrote them (`met_keystones`). Network size against the genes of the sample (scatter,
  Spearman) and group tests adjusted for the number of genes (residuals of a fit on log10 genes).
- **cohort** analyses the IMP-metabolic results of a release by default: reaction groups as layers
  `met.reactions.mg`, `met.reactions.mt` and `ratio.met.reactions` (CLR mt − CLR mg, as the other ratio layers),
  and the properties of the community networks (reactions, largest component, degree, path length, scope; share
  of the reactions in MAGs) per reaction set as metrics (`net_<set>_<property>`), with the same tests and models
  as the other layers.

## 0.5.0 (2026-11)

Effect sizes and group colours on the Cohort page, and exports of IMP3 3.0 runs; the release used in the IMP3 /
IMP-explorer technical note.

- **Effect sizes tab** on the Cohort page: forest plot of the covariate-adjusted models per layer and term (estimate
  ± 1.96 HC3 standard errors), the groups of the focus term side by side in their group colours; filled markers for
  q below the threshold.
- **Volcano plots** of the Cohort page: significant features coloured by the group they are higher in; dotted line at
  the q threshold.
- **Group colours** on the Cohort page and in the report follow the sorted group names, as on every other page.
- export: IMP3 3.0 runs without `read_stats.tsv`: trimmed pairs from `all_stats` (also without header), raw pairs and
  read quality from fastp's JSON; omic detected from the fastp report.
- cohort: a report without ordination (no analysed layer) no longer fails and says why no layer was analysed.
- Paper model: a PERMANOVA whose distances are all 0 is skipped; `test_paper_model` accepts measures without values.
- **Intra vs extra: effect-size threshold** (`cohort --fraction-min-r`, default 0.5; selector on the page): a
  feature counts as enriched with q < `--sig-q` and |rank-biserial r| ≥ the minimum, since with ~180 paired samples
  almost any shift is significant. The page's summary, volcano (dotted lines), strongest differences and table
  (enriched features by default, or all with the column *enriched*) follow it.
- Intra vs extra page: summary plot drawn; volcano point size = median abundance; p and q shown with 3 significant
  digits. A test checks every `%`-formatted string of the package.
- **PERMANOVA as `adonis2(by = "margin")`**: one implementation for the app and the paper analysis, with
  several terms, marginal sums of squares and permutations under the reduced model (per term the residuals of the
  model without it: distance-based Freedman–Lane, vegan's default). Before, the paper analysis permuted whole samples,
  which mixes the term with correlated covariates (e.g. group and site); the app tested a single grouping only.
  `app.stats.permanova_terms` gives the adonis2 table for any terms.
- **Jaccard distance** (presence / absence; quantitative form as an option) next to Bray-Curtis: selector on the
  Taxonomy page; additional PERMANOVA rows (`distance` Jaccard) and a Jaccard measure on the Variance page in the
  paper analysis. Bray-Curtis stays the default everywhere.
- Labels: the metagenome and metatranscriptome of the main export are called *intracellular* once the release has an
  extracellular fraction (as the protein fractions already were).

## 0.4.0 (2026-11)

The analyses of a multi-omics cohort paper (Expobiome, cross-sectional part) in the explorer: QC flags per sample and
layer, extracellular fractions, a paper's linear models, agreement between the layers and intracellular vs
extracellular differences, each with its page in the app.

Data

- **Sample QC per layer** (`imp-explorer qc`, table `sample_qc`): every sample keeps its place in the release and
  gets a status (PASS, WARN, FAIL, missing) in each layer, from automatic rules, the sRNA-IMP verdicts and a manual
  flags file (e.g. a paper's exclusions with their reasons; `sample_id` `*` = every sample of a layer; tabs or
  spaces). The app has a QC switch in the top bar (all samples / without FAIL / PASS only) that every page applies
  per layer, and the Overview shows the sample x layer grid and the flagged samples.
- **Fractions** (`imp-explorer fraction`): a second fraction of the same samples (e.g. extracellular) as omics of its
  own: its IMP3 run (`mg_ext`: taxa, MAGs, functions, QC) and its reads remapped to the main assembly
  (`mt_ext_remap`: functions); QC layers and default cohort layers include them.
- **Kraken2 database reruns** (`--kraken-db <db>` for `export` and `fraction`): read the Bracken profiles of a rerun
  (`Analysis/taxonomy/bracken_<db>/<omic>/<omic>.combined.<rank>.bracken`, domain from `R1`) instead of IMP3's own,
  so all fractions use the same database; only that database is read (no mixing). `fraction` takes the release's
  database by default and also reads the rerun of a fraction without an IMP3 run (`--remap-only`, e.g. the single-end
  extracellular mt -> `mt_ext`). The manifest records the database (`sources.kraken_db`, per fraction) and which
  tables a fraction has, and the cohort adds only those layers.
- **Contig taxonomy** (`--contig-taxonomy PATTERN` for `export` and `fraction`): the MMseqs2 `easy-taxonomy` LCA
  table of each sample's contigs against GTDB (`<prefix>_lca.tsv`), weighted by the reads on the contigs
  (`Stats/<omic>/*.assembly.contig_read_count.txt`), as taxonomy source `mmseqs2_gtdb`; cohort layers
  `contig.<rank>.<omic>`. Names in GTDB spelling (`Blautia_A`), so they match the Kraken2 GTDB profiles; the log
  reports per sample how many contigs matched the read counts.

Analyses (`imp-explorer cohort`)

- **Paper analysis** (`--paper-model`): one multivariable linear model per layer as in a paper's Methods, next to
  the default analysis: type II ANOVA per term for Shannon, Pielou and every feature, variance explained per term,
  PERMANOVA with all terms (marginal R², Bray–Curtis or Euclidean on CLR), the layer's flagged samples left out
  (`sample_qc`). Tables `cohort_paper_anova`, `cohort_paper_permanova`, `cohort_paper_variance`.
- **Agreement between layers** (`--concordance`): overlap and sparsity of the features, top features, Spearman of
  Shannon diversity, Mantel tests and per-feature Spearman between every two layers of a set (e.g. genera in mg, mt,
  mg_ext, contigs, proteins and sRNA; Pfam in mg, mt, mg_ext and proteins; `auto` leaves out the extracellular
  metatranscriptome), and within each sample (profiles of the same sample vs other samples: individuality).
- **Intracellular vs extracellular** (`--fraction-pairs auto|pairs`, tables `cohort_fraction_diff` /
  `cohort_fraction_summary`): per feature a paired Wilcoxon on CLR, matched-pairs rank-biserial r and median log2
  ratio, BH-FDR per pair.
- **Contig taxonomy filter** (`--contig-min-share`, default 1e-5): rare taxa of single short contigs left out of the
  `contig.*` layers.

App

- **Variance page**: variance explained per layer and term (beta diversity, Shannon, features), terms ranked across
  layers, unexplained variance per layer, significant features per term.
- **Concordance page**: UpSet of the layers, top features (percentile within each layer), sparsity, Shannon and
  Mantel heatmaps, same feature in two layers, within each sample, features of one pair.
- **Intra vs extra page**: features enriched per fraction, volcano, strongest differences, table.
- Dropdowns with long names no longer overlap.

## 0.3.0 (2026-11)

Optional data layers next to the IMP3 metagenome (mg) and metatranscriptome (mt), each imported into a release by
its own command and shown in the app and the cohort analysis:

- **sRNA** (`imp-explorer srna`): results of the sRNA-IMP cohort analysis; sRNA page, sRNA in Cohort, Search and
  Overview; sRNA compared with the metaproteome and with metabolites.
- **Metaproteomics** (`imp-explorer proteomics`): taxa and functions per protein fraction (e.g. extracellular /
  intracellular) as `mp_<fraction>` next to mg and mt on the Taxonomy, Functions and Search pages; protein
  catalogue; Proteomics page; cohort layers `prot.*` (CLR, Bray-Curtis).
- **Metabolomics** (`imp-explorer metabolomics`): generic assay / feature / value tables for any platform;
  Metabolomics page, Search and Overview; cohort layers `metab.*` (autoscaled log2, Euclidean).
- **Pfam and COG** for mg / mt and proteins (links, names, cohort layers), besides KEGG.

Cohort analysis (`imp-explorer cohort`):

- study settings file (`--config`, `--write-config`), also the `COHORT_*` block of an sRNA-IMP config;
- NMDS for chosen or all layers (`--nmds all`, `--nmds-starts`), settings saved with the results;
- `--threads`: beta diversity (PCoA, NMDS, PERMANOVA) per layer in parallel processes; PERMANOVA reproducible
  (permutations independent of string hash order);
- `--dictionary`: column types and missing codes from a metadata dictionary.

Sample metadata (`imp-explorer metadata`): dictionary and template, check of a metadata table (ids, types, units,
categories, missing values, group sizes), clean copy.

App: clustered heatmaps on the Taxonomy and Functions pages (colour bar below the heatmap), Cohort page (model list,
feature plot of the top hit), Overview with key numbers of every layer.

Export: worker processes are spawned (Python 3.12), plotly < 6 with dash 2, generic sample ids and id translation
(`--id-map`, `--id-regex`, `--id-case`).

## 0.1.1 (2026-11)

Generic sample ids, paths and examples; id translation tested; mOTUs ranks; docs.

## 0.1.0 (2026-10)

Export of IMP3 results into a release (Parquet / TSV tables + manifest) and the interactive Dash app.
