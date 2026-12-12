"""Release data model of the IMP explorer.

Every table is long format and joins on the same keys, so a study portal can add its own layers
(proteomics, metabolomics, immune, sRNA) without changing the IMP core:

  sample_id   one stool / environmental sample (the IMP3 run)
  omic        mg (metagenome), mt (metatranscriptome); optional layers add their own (srna_int, srna_ext, ...)
  feature     taxon, bin, KO, module, ... (with its namespace: rank or db)

Tables (one file each in the release directory, Parquet or TSV.gz):
"""
TABLES = {
    "samples": {
        "doc": "one row per sample: id, IMP3 directory, which omics exist, plus every metadata column given",
        "keys": ["sample_id"],
        "columns": ["sample_id", "imp_dir", "has_mg", "has_mt"],
    },
    "qc": {
        "doc": "per sample and omic: read numbers per preprocessing step, read quality, mapping to the assembly, "
               "Nonpareil diversity, assembly statistics (omic = mgmt)",
        "keys": ["sample_id", "omic", "metric"],
        "columns": ["sample_id", "omic", "metric", "value"],
    },
    "taxonomy": {
        "doc": "read-based taxonomic profiles: Kraken2/Bracken per rank and mOTUs, reads and relative abundance",
        "keys": ["sample_id", "omic", "source", "rank", "taxon"],
        "columns": ["sample_id", "omic", "source", "rank", "taxon", "taxid", "reads", "rel_abundance"],
    },
    "bins": {
        "doc": "MAGs / bins of each sample (MetaWrap refined): CheckM2 quality, MIMAG tier, GTDB-Tk taxonomy, GRiD",
        "keys": ["bin_id"],
        "columns": ["bin_id", "sample_id", "bin", "completeness", "contamination", "quality", "contig_n50",
                    "genome_size", "gc", "domain", "phylum", "class", "order", "family", "genus", "species",
                    "classification", "closest_genome_reference", "closest_genome_ani", "grid", "coverage"],
    },
    "bin_abundance": {
        "doc": "reads of each omic on the contigs of each bin; share of the reads mapped to the assembly and "
               "reads per kb per million mapped (RPKM); mt/mg ratio is computed in the app",
        "keys": ["sample_id", "bin_id", "omic"],
        "columns": ["sample_id", "bin_id", "omic", "reads", "length_bp", "mean_depth", "share_mapped", "rpkm"],
    },
    "functions": {
        "doc": "reads per functional term (featureCounts on the Mantis annotation; paired + single reads), "
               "per omic and database (kegg_ko, kegg_module, kegg_pathway, cazy, enzyme_ec, ...)",
        "keys": ["sample_id", "omic", "db", "feature"],
        "columns": ["sample_id", "omic", "db", "feature", "reads"],
    },
    "modules": {
        "doc": "KEGG module completeness per sample: of the community (scope community: all genes of the sample) and "
               "of each MAG (scope bin: the KOs of the bin's genes); best path through the module, share of its KOs "
               "present; KOs present and missing; source kegg (current KEGG definitions, 'imp-explorer modules "
               "--definitions') or mantis (Mantis' scores, community only)",
        "keys": ["sample_id", "scope", "bin_id", "module"],
        "columns": ["sample_id", "scope", "bin_id", "module", "completeness", "kos", "missing", "source"],
    },
    "module_info": {
        "doc": "KEGG modules: name, class and definition (from KEGG REST or Mantis' names)",
        "keys": ["module"],
        "columns": ["module", "name", "class", "definition"],
    },
    "sample_qc": {
        "doc": "QC status per sample and layer (mg, mt, srna_<fraction>, mp_<fraction>, metab.<assay>): PASS, WARN, "
               "FAIL or missing, reasons and source (auto, srna, manual); written by 'imp-explorer qc'",
        "keys": ["sample_id", "layer"],
        "columns": ["sample_id", "layer", "status", "reasons", "source"],
    },
    "qc_identity": {
        "doc": "MG-MT identity check per sample with an mt profile: rarity-weighted shared species, z per mg, margin "
               "own vs best other person, category; written by 'imp-explorer qc'",
        "keys": ["sample_id"],
        "columns": ["sample_id", "participant", "mt_pairs", "mt_species", "own_z", "own_best", "other_z",
                    "other_best", "other_participant", "margin", "other_in_top5", "category", "reason", "sm_own", "sm_other",
                    "sm_shift", "sm_verdict"],
    },
    "qc_identity_libraries": {
        "doc": "identity of the further libraries of a sample (extracellular mg / mt, sRNA-Int / sRNA-Ext; mt: mapping "
               "only): taxa profile against every mg as for the mt (category), share of reads mapped to the own "
               "assembly with a robust z within the library type (map_low); written by 'imp-explorer qc'",
        "keys": ["library", "sample_id"],
        "columns": ["library", "rank", "sample_id", "participant", "taxa", "shared_taxa", "own_z", "own_best",
                    "other_z", "other_best", "other_participant", "margin", "category", "reason", "map_fraction",
                    "map_median", "map_z", "map_low"],
    },
    "qc_contaminant_rules": {
        "doc": "contaminant rules per layer and genus (rna_no_dna, batch, low_input, kit_list), lineage and the "
               "status (contaminant, suspect, non_microbial, exempt); written by 'imp-explorer qc'",
        "keys": ["omic", "genus"],
        "columns": ["omic", "genus", "domain", "kingdom", "prevalence", "mean_rel", "mt_samples", "mg_share",
                    "mg_resident", "rna_no_dna", "batch_q", "batch_eta2", "batch", "input_rho", "input_q", "low_input",
                    "kit_list", "rules", "status"],
    },
    "qc_contaminant_load": {
        "doc": "share of each sample's genus profile in contaminant genera, per layer; written by 'imp-explorer qc'",
        "keys": ["sample_id", "omic"],
        "columns": ["sample_id", "omic", "share", "genera", "top_genus"],
    },
    "qc_balance": {
        "doc": "QC metrics compared between the groups (per sample or per participant); written by 'imp-explorer qc'",
        "keys": ["metric"],
        "columns": ["metric", "unit", "groups", "n", "medians", "test", "p", "q"],
    },
    "qc_confounding": {
        "doc": "group against batch columns: Cramer's V, chi-square p, flag (V >= 0.5); written by 'imp-explorer qc'",
        "keys": ["batch"],
        "columns": ["batch", "levels", "n", "cramers_v", "p", "flag"],
    },
    "smorfs": {
        "doc": "small ORFs of each sample's assembly (imp3 smorf, Analysis/smORF/<sample>.smorf_table.tsv): IMP3 CDS "
               "<= 100 aa (set imp3) and new ones in intergenic regions; protein_id = <prefix>_<16 hex of the MD5 of "
               "the protein> (the same protein has the same id in every sample, as in the study's protein database); "
               "bin_id when the contig is in a MAG; start / RBS status, metaproteomics status (predicted / validated), "
               "Pfam, closest GMSC sequence (gmsc_class family / homolog); reads of the sample's mg / mt on the smORF "
               "(featureCounts, fragments) and the support class. fraction = '' for the main release, the suffix "
               "for a fraction's own assembly (imp-explorer fraction). GMSC families and Pfam domains of the smORFs "
               "also go to the functions table (db smorf_gmsc_family, smorf_pfam)",
        "keys": ["sample_id", "fraction", "smorf_id"],
        "columns": ["sample_id", "fraction", "smorf_id", "protein_id", "bin_id", "contig", "start", "end", "strand",
                    "length_aa", "set", "region", "start_status", "rbs_status", "rbs_motif", "status",
                    "unique_peptides", "pfam", "gmsc_class", "gmsc_family", "gmsc_identity", "gmsc_quality",
                    "mg_reads", "mt_reads", "support"],
    },
}

MIMAG = (("high", 90, 5), ("medium", 50, 10))      # (tier, min completeness, max contamination)
GTDB_RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
KRAKEN_RANKS = {"D": "domain", "P": "phylum", "C": "class", "O": "order", "F": "family", "G": "genus",
                "S": "species"}


def mimag_tier(completeness, contamination):
    try:
        c, x = float(completeness), float(contamination)
    except (TypeError, ValueError):
        return "unknown"
    for tier, cmin, xmax in MIMAG:
        if c >= cmin and x <= xmax:
            return tier
    return "low"
