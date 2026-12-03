# Sample QC per layer

A release keeps every sample. `imp-explorer qc` gives each sample a status in each layer, the app marks the flagged
samples, and a switch in the top bar leaves them out of the plots of that layer. A paper and its explorer can then
show the same sample sets, while readers can still look at all samples.

```bash
imp-explorer qc --data release_v0.4 --list-layers                 # the layers of the release
imp-explorer qc --data release_v0.4 --flags paper_exclusions.tsv  # write the table sample_qc
```

## Layers

One layer per omic and fraction, named as in the release tables:

| layer | from |
| --- | --- |
| `mg`, `mt` | IMP3 export (metagenome, metatranscriptome) |
| `srna_int`, `srna_ext`, ... | [sRNA layer](srna.md), one per sRNA-IMP fraction |
| `mp_extra`, `mp_intra`, ... | [proteomics layer](proteomics.md), one per protein fraction |
| `metab.<assay>` | [metabolomics layer](metabolomics.md), one per assay |

## Status and where it comes from

| status | meaning |
| --- | --- |
| PASS | data present, no flag |
| WARN | kept by default; left out with the switch at "PASS only" |
| FAIL | left out with the switch at "without FAIL" or "PASS only" |
| missing | no data in this layer for the sample |

The flags are collected in this order:

1. **auto**: no data in a layer is `missing`; mg / mt read pairs after trimming below `--min-mg-pairs` /
   `--min-mt-pairs` (default 1 M) are FAIL; outliers of the mg / mt metrics found by
   [`imp-explorer cohort`](cohort.md) (table `cohort_qc`) are WARN.
2. **identity**: the [MG-MT identity check](#mg-mt-identity) below: an mt library that looks more like another
   person's mg is WARN (*check*), a likely mix-up FAIL (*strong check*).
3. **srna**: the QC verdict of sRNA-IMP for each library (PASS, WARN, FAIL with its rules).
4. **manual**: `--flags FILE`, a TSV or CSV with the columns `sample_id`, `layer`, `status`, `reason`. A manual row
   replaces the automatic status of that sample and layer, so it can also clear a flag with PASS. `layer` `*` means
   every layer of that sample, `sample_id` `*` every sample in that layer (a row for one sample overrides it). A
   sample without data in a layer stays `missing`.

```text
sample_id	layer	status	reason
KPL16	metab.bile_acids	FAIL	measured twice, labels to confirm
BRC27	*	WARN	outlier in the paper's QC
BHC22	mt	FAIL	RNA quality too low (paper)
*	mt_ext_remap	FAIL	extracellular mt: single-end, too shallow to use
*	mt_ext	FAIL	extracellular mt: single-end, too shallow to use
```

Use the manual file for the exclusions of a paper, with the paper's reasons, so the explorer and the paper agree.
Status and reason per sample and layer are written to the table `sample_qc` (`sample_id`, `layer`, `status`,
`reasons`, `source`); the counts per layer and the flags file go to the manifest under `sample_qc`. Run
`imp-explorer qc` again after adding a layer or changing the flags.

## Study checks

`imp-explorer qc` also runs four checks of the whole study (`--no-checks` skips them). They follow the QC of the
COVALUX microbiome analysis (A. Cosic, 2026) and use the Kraken2/Bracken genus and species profiles of the release;
human reads (*Homo*) are left out first.

```bash
imp-explorer qc --data release_v0.4 --group-col cohort --participant subject \
    --batch mt=mt_plate,mg=mg_flowcell --conc mg=dna_ng_ul,mt=rna_ng_ul --habitat gut
```

| option | used for |
| --- | --- |
| `--group-col` (default `group`, as in `imp-explorer cohort`) | balance and confounding checks; batch rule within each group |
| `--participant` | repeated samples of one person: identity across visits, balance on one median per person |
| `--batch layer=column,...` | contaminant rule *batch*; group vs batch |
| `--confound col,...` | more columns to check against the group (extraction date, sequencing run) |
| `--conc layer=column,...` | contaminant rule *low input* (DNA / RNA concentration of the extract) |
| `--habitat gut\|oral\|none` | kit-list genera native to the habitat are not contaminants (gut: *Escherichia*, *Enterobacter*, *Streptococcus*; oral: *Streptococcus*, *Kingella*, *Abiotrophia*, *Corynebacterium*) |
| `--kit-list FILE` | replaces the kit-contaminant list (first column: genus) |

### MG-MT identity

Does each metatranscriptome come from the same person as its metagenome? For each mt library the most similar mg of
the whole release is searched:

- score(mt *i*, mg *j*) = sum over the species present in both (≥ `--identity-min-rel`, 1e-4) of −ln(*p*ₛ), with
  *p*ₛ the share of all mg samples that carry species *s*: a species few people carry counts more;
- the score is z-standardised per mg over all mt libraries, which removes the advantage of species-rich mg samples;
- margin = best z of the own person (the own sample, or any visit with `--participant`) − best z of any other person.

| category | meaning | sample QC (mt) |
| --- | --- | --- |
| `own_sample` | the own mg is the most similar | PASS |
| `own_participant` | another visit of the same person is the most similar | PASS |
| `check` | another person scores at least as high (margin ≤ 0) | WARN |
| `strong_check` | margin ≤ `--identity-strong` (−1.5) and, with `--participant`, two samples of that other person among the five most similar: a likely mix-up | FAIL |
| `not_assessable` | mt below `--identity-min-pairs` (5 M), no species, or no own mg | – |

In COVALUX this score put the own person first for 93 % of the mt libraries (Bray-Curtis on species: 76 %) and
found three plate mix-ups. Taxonomy cannot prove a mix-up; read-level fingerprints (Mash, sourmash) or strain
profiles can. Table `qc_identity`.

### Contaminants without blanks

Studies without extraction or library blanks find contaminant genera from the data, per layer:

| rule | flags a genus when | why |
| --- | --- | --- |
| `rna_no_dna` (mt) | ≥ 1e-4 in the mt of ≥ 5 samples, while the mg of the same samples has it (≥ 1e-5) in < 10 % of them; genera named *…virus* exempt | a living organism that makes RNA also leaves DNA in the same stool; reagent RNA does not |
| `batch` | abundance depends on the library batch (`--batch`) within a group: Kruskal-Wallis BH q < 0.01 and η² ≥ 0.10 | gut taxa do not depend on the plate; contaminants of one reagent lot do |
| `kit_list` | genus on the list of Salter et al. 2014 (BMC Biology 12:87), minus the habitat's own genera | found again and again in blank extractions |
| `low_input` | share rises as the extract concentration falls (`--conc`): Spearman ρ ≤ −0.3, BH q < 0.05 | the decontam frequency idea; stool is high biomass, so it rarely fires |

A genus is a **contaminant** in mt with `rna_no_dna` alone or with `kit_list` + one data rule (`batch`,
`low_input`); in mg with `kit_list` + one data rule. A data rule without the kit list makes it a **suspect**: kept,
for a sensitivity analysis. Tables `qc_contaminant_rules` (every tested genus with every rule) and
`qc_contaminant_load` (share of each sample's genus profile in contaminant genera). The cohort analysis removes the
contaminant genera, and their species, from the Kraken2 layers of their omic (`--contaminants auto`, the default
when the table exists).

The kit list (`impexplorer/data/salter2014_kit_contaminants.tsv`) was transcribed from Salter et al. 2014, Table 1;
check it against the paper before citing it.

### Balance and confounding

- `qc_balance`: every QC metric (read pairs, host and rRNA share, mapping, high-quality MAGs, contaminant load,
  identity margin) compared between the groups: Mann-Whitney for two groups, Kruskal-Wallis for more, with
  `--participant` on one median per person. A small p means the groups were not sequenced or processed alike.
- `qc_confounding`: the group against each batch column, Cramér's V (0 = independent, 1 = one batch per group) and
  chi-square p. V ≥ 0.5 is flagged: there a group difference and a batch effect cannot be told apart, so report
  results with and without the batch term.

## In the app

- **QC switch** (top bar, shown when the release has `sample_qc`): *all samples* (default), *without FAIL*,
  *PASS only*. Every page follows it, per layer: a sample that fails in `mt` is left out of the mt plots but stays
  in the mg plots. Views with several layers (Taxonomy *Across omics*, Functions by omic, Search) filter each layer
  on its own.
- **Overview**: *Data and QC per layer*, a grid of every sample in every layer coloured by status (reasons on
  hover), and the table of flagged samples.
- **QC page**: after the study checks, the identity plot (own vs best other person, one point per mt library) with
  the libraries to check, the contaminant genera with their rules, the contaminant load by group, the QC balance and
  the group vs batch table.

The precomputed [cohort statistics](cohort.md) do not follow the switch; they use the sample set of the cohort
run.
