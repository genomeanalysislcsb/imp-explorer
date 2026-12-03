# imp-explorer: to do

Open points that are known but not scheduled. Remove an item when it is done (the commit says so).

## Configuration

- **Config designer for IMP3, imp-explorer and sRNA-IMP.** A small tool (command-line questions or a web form) that
  writes the configuration files of a study for all three, with two kinds of settings kept apart:
  - method parameters (what is computed: filter method, thresholds, assembler, Kraken2 database name, binners,
    sRNA module settings, cohort groups / blocks / models): per study, versioned and stored with the results, defaults
    visible, the same on every site;
  - inputs, outputs and site settings (where: sample sheet and read paths, output and temporary folders, database and
    environment paths, Slurm / container settings): per project and site, from one site profile that all three tools
    read (e.g. ULHPC: /work/projects/imp/db, /work/projects/imp/envs, scratch).
  It checks the values (IMP3 schemas, sRNA-IMP --check, imp-explorer cohort settings), shows which ones differ from
  the defaults, and both parts go into the provenance of a run. Today both kinds are mixed in one file (IMP3 config
  template, sRNA-IMP srna_pipeline.config.sh, which needed a site override file for Expobiome; imp-explorer
  cohort --config).

## Cohort

- **Interactive group comparison in the app** (Compare page): define 2 or more groups by metadata filters or by
  picking samples (table, lasso on the PCoA), quick statistics per layer (alpha, PCoA + PERMANOVA, Wilcoxon /
  Kruskal-Wallis with BH, volcano, boxplots), and save the selection as a group column in an overlay table next to
  the release (sample id + column), so it appears in the group selectors and can be run with `cohort --group-col`.
- **Block per group column** (Amar, COVALUX): `--block` per design (e.g. `design_LC:site,design_age:`), so each
  group column can have its own block, as the group columns already have their own reference.
- **Count tables once per release**: the cohort count / relative abundance matrices are written per design; they
  depend only on the samples and filters, so write them once per release (and per design only the sample subset).
- **Longitudinal designs** (COVALUX): participant and time columns declared once, trajectories per participant and
  change from baseline in the app, paired tests, PERMANOVA with participant strata, participant effect in the models.

- **Read processing, left over**: record the host filter method of each run (IMP3 config `filtering.method`;
  `bwa_any` before 3.1.0) next to the host share and mark host shares of `bwa_any` runs in the report; a rule for an
  extreme metatranscriptome / metagenome library ratio; Deacon's per-step summaries once IMP3 keeps them in the logs.
- **smORFs across samples** (moved here from the IMP3 smORF module): read `imp/<sample>/Analysis/smORF/` of the
  cohort (smORF faa / table / read counts), cluster all smORFs with MMseqs2 at 100 % and 95 % identity and coverage,
  presence per sample and group, core / singleton numbers, length distributions per group, read support (MG only /
  MT only / MG+MT) and metaP status per cluster; add to `cohort.html` and as tables; test cluster presence and
  expression between groups like the other features.
