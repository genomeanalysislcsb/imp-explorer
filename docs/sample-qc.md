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
| `--imp-root DIR` | base of relative `imp_dir` paths (the `--imp-root` of `export`), for the Kraken2 reports and `--sourmash`; releases exported from now on record it in the manifest |
| `--exempt genus,...` | genera never called contaminants (e.g. dietary organisms, known residents) |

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
found three plate mix-ups. Taxonomy cannot prove a mix-up; read-level fingerprints or strain profiles can. Table
`qc_identity`.

#### Confirmation with the reads (`--sourmash`, optional)

```bash
micromamba install -c conda-forge -c bioconda sourmash     # once, in the active imp-explorer environment
imp-explorer qc --data release_v0.4 --group-col group --sourmash --threads 8
```

For every flagged mt library (check, strong check) sourmash sketches the preprocessed R1 reads of the mt, of its own
mg and of the mg it matched (`Preprocessing/{mg,mt}.r1.preprocessed.fq.gz` in the IMP3 folders, so run it where
they are reachable; k 31, scaled 1000), plus `--sourmash-controls` (5) unflagged samples for scale. The containment
of the mt k-mers in each mg is written to `qc_identity`:

| column | meaning |
| --- | --- |
| `sm_own` / `sm_other` | share of the mt k-mers found in the own mg / in the matched mg |
| `sm_shift` | (sm_other − sm_own) / (control own − control cross): how far the library moves toward the other person, in units of the typical difference between an own and another person's mg |
| `sm_verdict` | `confirmed` (sm_shift ≥ 0.5), `not_confirmed` (sm_shift ≤ 0), `unclear`, `no_reads`; without controls: confirmed with sm_other ≥ 2 × sm_own |

Containment levels depend on depth, diversity and the share of the genome that is transcribed, so the verdict is
calibrated on the controls of the same release rather than on a fixed ratio. In Expobiome the controls gave 0.44
(own) and 0.14 (another person); the two swapped pairs had 0.37–0.55 in the partner's mg and 0.11–0.27 in their own
(sm_shift 0.5–1.2).

A strong check the reads do not confirm becomes WARN instead of FAIL; the reasons in `sample_qc` carry both
containments. The log also gives the median own and cross-person containment of the controls. Sketches are kept in
`<release>.qc_sourmash` next to the release (`--sourmash-dir`; they can be ~10x the release, so they are not part
of it; an existing `<release>/qc_sourmash` is still used, move it out before copying the release) and reused while newer than the reads, so a second run is fast. Without
sourmash installed the option is skipped with a warning.

### Identity of the further libraries

The same question for the other libraries of a sample: extracellular metagenome and metatranscriptome (fractions of
`imp-explorer fraction`), sRNA-Int and sRNA-Ext (`imp-explorer srna`). Two signals per library, table
`qc_identity_libraries` (one row per library and sample):

| signal | how | flag |
|---|---|---|
| profile | the rarity-weighted shared-taxa score of the MG-MT check against every mg: species for `mg_ext` / `mt_ext`, the taxa of the rRNA reads for sRNA (species, else genus); fewer than 20 taxa shared with the mg profiles (different taxonomies) → `not_assessable` | `check` → WARN, `strong_check` → FAIL (species profiles only; genus profiles give checks) |
| mapping | share of the library's reads mapped to the assembly of its sample: mt (co-assembly), `mg_ext` / `mt_ext` (IMP3 remap onto the intracellular assembly, `remapping/Stats/<omic>/<omic>.flagstat.txt`, read by `imp-explorer fraction`; older IMP3 runs without flagstat: 1 − Unassigned_Unmapped / all alignments of the featureCounts CDS summaries in `remapping/annotation/`), sRNA (`assembly_mapped_fraction` of sRNA-IMP). Strains and contigs are personal: a library of another person maps much worse. Robust z of the logit within the library type | `map_low` (z ≤ −3.5 and at least 0.05 below the median) → WARN |

The flags go to the layer of the library in `sample_qc` (`mg_ext`, `srna_int`, …). The mt has only the mapping row
here (its profile check is `qc_identity`). Run it once on the final release, after all fractions and the sRNA
cohort are added. A flagged library is confirmed by mapping its reads onto the assemblies of the samples next to it
on the extraction / library plates.

### Contaminants without blanks

Studies without extraction or library blanks find contaminant genera from the data, per layer:

| rule | flags a genus when | why |
| --- | --- | --- |
| `rna_no_dna` (mt) | ≥ 1e-4 in the mt of ≥ 5 samples, while the mg of the same samples has it (≥ 1e-5) in < 10 % of them; genera named *…virus* exempt | a living organism that makes RNA also leaves DNA in the same stool; reagent RNA does not |
| `batch` | abundance depends on the library batch (`--batch`) within a group: Kruskal-Wallis BH q < 0.01 and η² ≥ 0.10 | gut taxa do not depend on the plate; contaminants of one reagent lot do |
| `kit_list` | genus on the list of Salter et al. 2014 (BMC Biology 12:87), minus the habitat's own genera | found again and again in blank extractions |
| `low_input` | share rises as the extract concentration falls (`--conc`): Spearman ρ ≤ −0.3, BH q < 0.05 | the decontam frequency idea; stool is high biomass, so it rarely fires |

Before the rules each genus gets its lineage (domain, kingdom) from the Kraken2 reports in the IMP3 folders of
the samples (`imp_dir`, so run `qc` where those folders are reachable). Plants and animals (Viridiplantae,
Metazoa) are left out (status `non_microbial`): dietary RNA such as *Cucumis* is not a reagent contaminant.
Rare genera (a plant or protist in a few samples) are looked up in the reports of the samples that have them; the
log names genera still without a lineage. Without reachable reports the lineage is unknown and the log says so;
`--exempt` covers such genera. When some genera have a lineage, a genus without one is never a contaminant by
`rna_no_dna` alone (it could be a eukaryote): it is a suspect with the reason `lineage unknown`.

A genus is a **contaminant** in mt with `rna_no_dna` alone or with `kit_list` + one data rule (`batch`,
`low_input`); in mg with `kit_list` + one data rule. It is only a **suspect** (kept, for a sensitivity analysis)
with a data rule without the kit list, or with `rna_no_dna` when it is

- a eukaryotic microbe (fungi such as *Candida*, protists such as *Blastocystis*): many transcripts next to little
  DNA, so the rule does not separate them from reagents; or
- a gut resident of other samples (mg ≥ 1e-3 in ≥ 2 samples, column `mg_resident`): RNA without DNA in the other
  samples then points to cross-talk between libraries (e.g. index hopping from the carriers), not to a reagent;
  removing the genus would remove it from its carriers too.

When the batch column is confounded with the group (Cramér's V ≥ 0.5, as in `qc_confounding`), a batch effect
cannot be told from biology even within the groups, so `batch` alone makes no suspect there (a common gut taxon
such as *Adlercreutzia* on group-sorted plates); with the kit list it still makes a contaminant. The rules column
says `batch (confounded with the group, V …: no flag alone)`.

The `reason` texts of `qc_identity`, `qc_identity_libraries` and `sample_qc` name the other sample and participant
(e.g. `most similar mg: P07_V1`). Keep that in mind before sharing these tables outside the study. Tables `qc_contaminant_rules` (every tested genus with every rule) and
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
