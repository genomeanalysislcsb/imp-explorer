"""imp-explorer cohort: cohort analysis of an IMP3 release (QC and covariates, taxa and diversity, group comparisons
within blocks, covariate-adjusted models, MAGs, functions, metatranscriptome / metagenome ratios).

Writes <out>/tables/*.tsv, <out>/stats/*.tsv, <out>/cohort.report.pdf + .html and cohort_* tables into the release
for the app's Cohort page. Same statistics and settings as the sRNA-IMP cohort analysis; a study settings file with --config (also the
COHORT_* block of an sRNA-IMP config).
"""
import json
import os
import sys
import time

import pandas as pd

from .. import __version__
from ..release import provenance, read_manifest, read_table, table_path, write_table
from . import settings
from .data import Cohort, METRIC_LABEL
from .engine import Analysis
from .stats import load_term_names

RELEASE_TABLES = {   # cohort result -> release table read by the app
    "models": "cohort_models", "models_overview": "cohort_models_overview", "feature_tests": "cohort_tests",
    "metrics_tests": "cohort_metric_tests", "permanova": "cohort_permanova", "dispersion": "cohort_dispersion",
    "ordination": "cohort_ordination", "sample_metrics": "cohort_samples", "covariates": "cohort_covariates",
    "qc_flags": "cohort_qc", "mag_prevalence": "cohort_mag_prevalence",
    "read_processing": "cohort_read_processing", "sample_qc_metrics": "cohort_sample_qc_metrics",
    "paper_anova": "cohort_paper_anova", "paper_permanova": "cohort_paper_permanova",
    "paper_variance": "cohort_paper_variance", "concord_presence": "cohort_concord_presence",
    "concord_alpha": "cohort_concord_alpha", "concord_mantel": "cohort_concord_mantel",
    "concord_features": "cohort_concord_features", "concord_within": "cohort_concord_within",
    "fraction_diff": "cohort_fraction_diff", "fraction_summary": "cohort_fraction_summary"}


def write_outputs(C, A, res, a):
    tdir, sdir = os.path.join(a.out, "tables"), os.path.join(a.out, "stats")
    os.makedirs(tdir, exist_ok=True)
    os.makedirs(sdir, exist_ok=True)
    meta = C.samples.copy()
    meta.drop(columns=[c for c in ("imp_dir",) if c in meta.columns]).to_csv(
        os.path.join(tdir, "cohort.metadata.tsv"), sep="\t")
    for key, L in C.layers.items():
        # gzip: the layer matrices are most of a cohort folder (written for every design)
        L.M.T.to_csv(os.path.join(tdir, "cohort.%s.%s.tsv.gz" % (key, {"counts": "counts", "metab": "values", "auc": "auc"}.get(L.kind, "log2ratio"))),
                     sep="\t", float_format="%.6g")
    for name, df in res.items():
        if isinstance(df, pd.DataFrame):
            df.to_csv(os.path.join(sdir if name not in ("sample_metrics", "qc_flags", "sample_qc_metrics") else tdir,
                                   "cohort.%s.tsv" % name), sep="\t", index=False, float_format="%.6g")
    with open(os.path.join(sdir, "cohort.findings.tsv"), "w") as fh:
        fh.write("area\tfinding\n")
        for area, txt in res["findings"]:
            fh.write("%s\t%s\n" % (area, txt.replace("\t", " ")))


def settings_dict(C, A, a):
    return {"name": a.name or C.study, "created": time.strftime("%Y-%m-%dT%H:%M:%S"), "impexplorer": __version__,
            "group_col": C.group_col, "groups": C.groups, "reference": C.ref, "block": C.block,
            "covariates": C.covariates, "models": [{k: (sorted(v[1]) if k == "subset" and v else v)
                                                    for k, v in s.items() if k != "terms"}
                                                   for s in A.res["model_specs"]],
            "layers": {k: {"label": L.label, "omic": L.omic, "kind": L.kind, "db": L.db, "samples": int(L.M.shape[0]),
                           "features": int(L.M.shape[1])} for k, L in C.layers.items()},
            "metrics": {m: METRIC_LABEL.get(m, m) for m in C.metric_names},
            "permutations": a.permutations, "sig_q": a.sig_q, "prevalence": a.prevalence, "qc_drop": a.qc_drop,
            "nmds": a.nmds, "nmds_starts": getattr(a, "nmds_starts", None),
            "paper": {"model": a.paper_model, "transform": a.paper_transform, "qc": a.paper_qc}
            if a.paper_model else {},
            "concordance": a.concordance, "fraction_pairs": a.fraction_pairs, "fraction_min_r": a.fraction_min_r,
            "contig_min_share": a.contig_min_share,
            "contaminants": getattr(C, "contaminants_removed", {}),
            "samples": len(C.samples), "kept": len(C.kept), "excluded": C.excluded,
            "not_in_groups": len(getattr(C, "no_group", [])),
            "config": os.path.abspath(a.config) if a.config else "", "from_config": a.from_config,
            "provenance": provenance(), "notes": C.log}


def missing_packages(a):
    """optional packages the cohort run will need, checked before any work (the report used to fail at the end)"""
    import importlib.util
    need = ["scipy"] + ([] if a.no_report else ["matplotlib"])
    return [p for p in need if importlib.util.find_spec(p) is None]


def per_column(spec, col, first):
    """a per-group-column setting: 'col:value; col2:value2' (one per column) or a plain value (the first column)"""
    spec = (spec or "").strip()
    if not spec:
        return spec
    if ":" not in spec:
        return spec if col == first else ""
    for part in spec.split(";"):
        if ":" in part:
            c, v = part.split(":", 1)
            if c.strip() == col:
                return v.strip()
    return ""


def main(argv=None):
    a = settings.parse(argv)
    if a.write_config:
        sys.stderr.write("[cohort] settings template written to %s\n" % a.write_config)
        return 0
    miss = missing_packages(a)
    if miss:
        sys.stderr.write("[cohort] missing Python package(s): %s - install them (pip install 'imp-explorer[cohort]'"
                         ")%s; nothing was run\n" % (", ".join(miss), " or use --no-report" if miss == ["matplotlib"]
                                                       else ""))
        return 2
    cols = [c.strip() for c in (a.group_col or "").split(",") if c.strip()] or [a.group_col or ""]
    if len(cols) == 1:
        a.group_col = cols[0]
        a.group_order = per_column(a.group_order, cols[0], cols[0])
        a.reference = per_column(a.reference, cols[0], cols[0])
        res, st = run_design(a)
        if not a.no_release_tables:
            write_release(a.data, [(cols[0], res, st)])
        return 0
    # several group columns (e.g. group, subgroup_pd): one analysis per column, each on the samples with a value in
    # it, results in <out>/<column>/; the release tables hold all of them (column group_col), the app selects one
    import copy
    base, done = a.out, []
    for col in cols:
        b = copy.copy(a)
        b.group_col = col
        b.group_order = per_column(a.group_order, col, cols[0])
        b.reference = per_column(a.reference, col, cols[0])
        b.out = os.path.join(base, col)
        os.makedirs(b.out, exist_ok=True)
        sys.stderr.write("[cohort] ===== group column %s -> %s\n" % (col, b.out))
        res, st = run_design(b)
        done.append((col, res, st))
    if not a.no_release_tables:
        write_release(a.data, done)
    return 0


def write_release(release, designs):
    """cohort results -> release tables read by the app; with several group columns, one row set per column
    (column group_col) and the settings of every column in the manifest (cohort_designs)"""
    for name, tab in RELEASE_TABLES.items():
        parts = []
        for col, res, _ in designs:
            df = res.get(name)
            if isinstance(df, pd.DataFrame) and len(df):
                d = df.copy()
                d["group_col"] = col
                parts.append(d)
        if parts:
            d = pd.concat(parts, ignore_index=True)   # types after the concat: a column numeric in one design
            for c in d.columns:                       # and object in another must become one type (ArrowInvalid)
                if d[c].dtype == object:
                    d[c] = d[c].astype(str)
            write_table(d, release, tab)
    m = read_manifest(release)
    m["cohort"] = designs[0][2]
    if len(designs) > 1:
        m["cohort_designs"] = {col: st for col, _, st in designs}
    else:
        m.pop("cohort_designs", None)
    with open(os.path.join(release, "manifest.json"), "w") as fh:
        json.dump(m, fh, indent=2, default=str)


def run_design(a):
    """one cohort analysis (one group column) -> (results, settings); tables and report in a.out"""
    t0 = time.time()
    if a.term_names:
        load_term_names(a.term_names)
    C = Cohort(a)
    C.note("%d samples, %d kept; groups %s (reference %s); block %s" % (
        len(C.samples), len(C.kept), ",".join(C.groups) or "–", C.ref or "–", C.block or "–"))
    default = a.layers == settings.DEFAULT_LAYERS
    if default and table_path(a.data, "metab_values"):
        a.layers += ",metab"                  # metabolomics of the release (imp-explorer metabolomics): every assay
    fdbs = read_manifest(a.data).get("sources", {}).get("function_dbs") or []
    if default and read_manifest(a.data).get("sources", {}).get("contig_taxonomy"):
        a.layers += ",contig.genus.mg,contig.genus.mt,contig.species.mg,contig.species.mt"  # contig taxonomy (export)
    if default:                               # Pfam / COG of mg and mt, when exported (--function-dbs)
        a.layers += "".join(",%s.mg,%s.mt" % (d, d) for d in ("pfam", "cog") if d in fdbs)
    fr = read_manifest(a.data).get("fractions", {})
    if default and fr:                        # fractions added with 'imp-explorer fraction'
        for o in fr:
            if o.endswith("_remap"):          # reads on the main assembly: functions, MAGs of the main run
                a.layers += "".join(",%s.%s" % (d, o) for d in ("kegg_module", "kegg_pathway", "cazy", "kegg_ko") +
                                    tuple(x for x in ("pfam", "cog") if x in fdbs))
                if "bin_abundance" in (fr[o].get("tables") or ()):
                    a.layers += ",mag.genus.%s" % o
            else:
                tb = fr[o].get("tables") or ("taxonomy", "bin_abundance", "functions")
                a.layers += "".join(",%s.%s" % (k, o) for k in
                                    (("kraken.genus", "kraken.species") if "taxonomy" in tb else ()) +
                                    (("contig.genus", "contig.species") if fr[o].get("contig_taxonomy") else ()) +
                                    (("mag.genus",) if "bin_abundance" in tb else ()) +
                                    (("kegg_module", "kegg_pathway", "cazy", "kegg_ko") +
                                     tuple(x for x in ("pfam", "cog") if x in fdbs) if "functions" in tb else ()))
    if default and table_path(a.data, "met_community_reactions"):    # IMP-metabolic reaction groups
        mr = read_table(a.data, "met_community_reactions")
        a.layers += ",met.reactions.mg"
        if "mt_reads" in mr.columns and pd.to_numeric(mr["mt_reads"], errors="coerce").notna().any():
            a.layers += ",met.reactions.mt,ratio.met.reactions"
    if default and table_path(a.data, "met_taxon_activity"):         # taxon x pathway activity
        ta = read_table(a.data, "met_taxon_activity")
        a.layers += ",met.taxon.mg"
        if "mt_reads" in ta.columns and pd.to_numeric(ta["mt_reads"], errors="coerce").notna().any():
            a.layers += ",met.taxon.mt,ratio.met.taxon"
    if default and table_path(a.data, "prot_samples"):
        a.layers += ",prot"                   # metaproteomics: genus and KEGG layers of every fraction
    if a.concordance:                         # the layers the concordance sets need
        from .concord import needed_layers, parse
        have = [k.strip() for k in C.expand_metab(a.layers).split(",")]
        extra = [k for k in needed_layers(parse(a.concordance)) if k not in have]
        if extra:
            a.layers += "," + ",".join(extra)
    if a.fraction_pairs:                      # the layers the intra / extra pairs need
        from .fracdiff import needed_layers as fr_needed, parse as fr_parse
        have = [k.strip() for k in C.expand_metab(a.layers).split(",")]
        extra = [k for k in fr_needed(fr_parse(a.fraction_pairs)) if k not in have]
        if extra:
            a.layers += "," + ",".join(dict.fromkeys(extra))
    C.load_layers(a.layers)
    C.note("layers: " + ", ".join("%s (%d x %d)" % (k, L.M.shape[0], L.M.shape[1]) for k, L in C.layers.items()))
    if not C.layers:
        why = C.qc_flags.loc[C.excluded, "reasons"].value_counts().head(3) if C.excluded else None
        C.note("no layer to analyse: %d of %d samples kept by the sample QC (--qc-drop %s)%s; check the release "
               "(imp-explorer export) and the metadata" % (
                   len(C.kept), len(C.samples), a.qc_drop,
                   "; most frequent reasons: " + "; ".join("%s (%d)" % (r, n) for r, n in why.items())
                   if why is not None and len(why) else ""))
    A = Analysis(C)
    res = A.run()
    if a.paper_model:
        from .paper import run as run_paper
        res.update(run_paper(C, a))
    if a.concordance:
        from .concord import run as run_concord
        res.update(run_concord(C, a))
    if a.fraction_pairs:
        from .fracdiff import run as run_fracdiff
        res.update(run_fracdiff(C, a))
    write_outputs(C, A, res, a)
    st = settings_dict(C, A, a)
    with open(os.path.join(a.out, "cohort.settings.json"), "w") as fh:
        json.dump(st, fh, indent=2, default=str)
    if not a.no_report:
        from .report import write_report
        write_report(C, A, res, st, a.out)
    C.note("done in %.0f s -> %s" % (time.time() - t0, a.out))
    return res, st




if __name__ == "__main__":
    sys.exit(main())
