"""imp-explorer fraction: add a second fraction of the same samples to a release, e.g. the extracellular DNA / RNA
next to the intracellular IMP3 runs that the release was exported from.

  imp-explorer fraction --data release_v0.3 --imp-root /path/imp_ext_mg --suffix ext
  imp-explorer fraction --data release_v0.3 --imp-root /path/imp_ext_mt --suffix ext --remap-only

Per sample folder (named like the release's sample ids, translated with --id-map / --id-regex / --id-case):

  IMP3 run of the fraction (Stats/, Analysis/, Binning/)   -> omics <omic>_<suffix>: mg_ext (read QC, Kraken2 /
      Bracken and mOTUs taxa, MAGs and their abundance, Mantis functions), as for the main export
  Analysis/taxonomy/bracken_<db>/<omic>/...  (--kraken-db)  -> taxa of <omic>_<suffix> from a Kraken2 rerun, also
      with --remap-only / without an IMP3 run (e.g. the single-end extracellular mt)
  remapping/annotation/<omic>.mantis.<db>.counts.tsv        -> omics <omic>_<suffix>_remap: the fraction's reads
      counted on the annotation of the main (e.g. intracellular) assembly (featureCounts tables, as IMP3 writes them)
  remapping/Stats/<omic>/<omic>.bin_abundance.tsv           -> bin_abundance of <omic>_<suffix>_remap: the fraction's
      reads per MAG of the main run (bin ids of the main release)

Rows of these omics already in the release are replaced, so the command can be run again. The samples table gets
has_<omic>_<suffix> columns; manifest['fractions'] records what was added. Afterwards run 'imp-explorer qc' (the new
omics become QC layers) and 'imp-explorer cohort' (layers such as kraken.genus.mg_ext or kegg_ko.mt_ext_remap).
"""
import argparse
import concurrent.futures as cf
import json
import multiprocessing as mp
import os
import re
import sys

import pandas as pd

from .export import derive_ids, read_id_map
from .model import TABLES
from .readers import imp3
from .release import read_manifest, read_table, write_table
from .stream import Spool, iter_table

TABLES_ = ("qc", "taxonomy", "bins", "bin_abundance", "functions", "smorfs")


def say(msg):
    sys.stderr.write("[fraction] %s\n" % msg)


def discover(root):
    out = []
    for d in sorted(os.listdir(root)):
        p = os.path.join(root, d)
        if os.path.isdir(p) and any(os.path.isdir(os.path.join(p, x)) for x in ("Stats", "status", "remapping")):
            out.append((d, p))
    return out


def remap_functions(base, sample, dbs, suffix):
    rows = []
    for o in imp3.OMICS:
        for db in dbs:
            p = imp3.find(base, "remapping/annotation/%s.mantis.%s.counts.tsv" % (o, db))
            fc = imp3._featurecounts(p) if p else {}
            rx = imp3.ID_PATTERN.get(db)
            if rx is not None:
                fc = {re.sub(r"\.\d+$", "", f): v for f, v in fc.items()
                      if rx.match(re.sub(r"\.\d+$", "", f))} or fc
            for f, v in fc.items():
                rows.append((sample, "%s_%s_remap" % (o, suffix), db, f, v))
    return pd.DataFrame(rows, columns=["sample_id", "omic", "db", "feature", "reads"])


def rename(res, sample, suffix):
    """omics of a fraction's own IMP3 run -> <omic>_<suffix>; bin ids <sample>:<suffix>:<bin>"""
    ren = lambda o: "%s_%s" % (o, suffix)
    out = {}
    for k in TABLES_:
        d = res[k].copy()
        if "omic" in d.columns:
            d["omic"] = d["omic"].astype(str).map(ren)
        if "bin_id" in d.columns:
            d["bin_id"] = d["bin_id"].astype(str).str.replace("%s:" % sample, "%s:%s:" % (sample, suffix), n=1)
        if k == "smorfs" and len(d):                  # smORFs of the fraction's own assembly
            d["fraction"] = suffix
        out[k] = d
    return out


def featurecounts_mapping(base, omic):
    """older IMP3 remap runs (no flagstat): share of mapped alignments from the featureCounts summaries of the CDS
    counting, remapping/annotation/<omic>.ID.CDS[.paired|.single]_counts.tsv.summary (paired + singletons summed):
    1 - Unassigned_Unmapped / all alignments. Counts alignments, not reads; compared only within the library type."""
    import glob
    files = sorted(glob.glob(os.path.join(base, "remapping", "annotation", "%s.ID.CDS*counts.tsv.summary" % omic)))
    tot = unm = 0.0
    for f in files:
        try:
            t = pd.read_csv(f, sep="\t", index_col=0)
        except Exception:
            continue
        n = t.apply(pd.to_numeric, errors="coerce").fillna(0).sum(axis=1)
        tot += float(n.sum())
        unm += float(n.get("Unassigned_Unmapped", 0))
    if tot <= 0:
        return None
    return {"alignments": tot, "unmapped": unm, "mapped_fraction": 1 - unm / tot}


def remap_mapping(base, sample, suffix):
    """share of the fraction's reads mapped to the main assembly (IMP3 remap: remapping/Stats/<omic>/<omic>.flagstat.txt)
    -> qc rows of omic <omic>_<suffix>_remap: flagstat:primary, flagstat:primary_mapped, mapped_fraction. A library
    from another person maps much worse to the assembly of the sample (identity check of 'imp-explorer qc')"""
    rows = []
    for o in ("mg", "mt"):
        p = imp3.find(base, "remapping/Stats/%s/%s.flagstat.txt" % (o, o))
        if not p:
            v = featurecounts_mapping(base, o)
            if v:
                om = "%s_%s_remap" % (o, suffix)
                rows += [(sample, om, "featurecounts:" + k, x) for k, x in v.items() if k != "mapped_fraction"]
                rows.append((sample, om, "mapped_fraction", v["mapped_fraction"]))
            continue
        txt = open(p, errors="replace").read()
        val = {}
        for key, pat in (("total", r"^(\d+) \+ \d+ in total"), ("primary", r"^(\d+) \+ \d+ primary$"),
                         ("mapped", r"^(\d+) \+ \d+ mapped \("), ("primary_mapped", r"^(\d+) \+ \d+ primary mapped")):
            m = re.search(pat, txt, re.M)
            if m:
                val[key] = float(m.group(1))
        om = "%s_%s_remap" % (o, suffix)
        for k, v in val.items():
            rows.append((sample, om, "flagstat:" + k, v))
        den, num_ = val.get("primary", val.get("total")), val.get("primary_mapped", val.get("mapped"))
        if den and num_ is not None:
            rows.append((sample, om, "mapped_fraction", num_ / den))
    return pd.DataFrame(rows, columns=["sample_id", "omic", "metric", "value"])


def remap_bin_abundance(base, sample, suffix):
    """the fraction's reads per MAG of the main run (IMP3 remap: remapping/Stats/<omic>/<omic>.bin_abundance.tsv; MAGs of
    remap: bins, e.g. the intracellular run) -> bin_abundance rows of omic <omic>_<suffix>_remap with the main run's
    bin ids (<sample>:<bin>); reads = alignments on the bin's contigs (samtools coverage), share_mapped and rpkm
    relative to all mapped reads of the fraction (unbinned contigs included)"""
    rows = []
    for o in imp3.OMICS:
        t = imp3.table(imp3.find(base, "remapping/Stats/%s/%s.bin_abundance.tsv" % (o, o)))
        if t.empty or "bin" not in t.columns:
            continue
        for c in ("reads", "length", "mean_depth"):
            t[c] = imp3.num(t[c]).fillna(0)
        mapped = float(t["reads"].sum())
        t = t[t["bin"].astype(str) != "unbinned"]
        for b, r, ln, dp in zip(t["bin"].astype(str), t["reads"], t["length"], t["mean_depth"]):
            rows.append((sample, "%s:%s" % (sample, b), "%s_%s_remap" % (o, suffix), r, ln, dp,
                         r / mapped if mapped else float("nan"),
                         r / (ln / 1e3) / (mapped / 1e6) if mapped and ln else float("nan")))
    return pd.DataFrame(rows, columns=TABLES["bin_abundance"]["columns"])


def _one(args):
    sid, base, dbs, suffix, remap_only, kdb, ctax, sprefix, skeep = args
    try:
        out = {k: pd.DataFrame() for k in TABLES_}
        omics = []
        if not remap_only and os.path.isdir(os.path.join(base, "Stats")):
            res = imp3.read_sample(base, sid, dbs, kdb, ctax, sprefix, skeep)
            out = rename(res, sid, suffix)
            omics = ["%s_%s" % (o, suffix) for o in res["_omics"]]
            for n in res.get("_notes", []):
                say("  %s: %s" % (sid, n))
        elif kdb:                                  # no IMP3 run (e.g. single-end ext mt): only the Kraken2 rerun
            tx = imp3.taxonomy(base, sid, kraken_db=kdb)
            if len(tx):
                out["taxonomy"] = rename({**{k: pd.DataFrame() for k in TABLES_}, "taxonomy": tx}, sid, suffix)["taxonomy"]
                omics += ["%s_%s" % (o, suffix) for o in sorted(set(tx["omic"]))]
        rm = remap_mapping(base, sid, suffix)
        if len(rm):
            out["qc"] = pd.concat([out["qc"], rm], ignore_index=True) if len(out["qc"]) else rm
            omics += sorted(set(rm["omic"]))
        rb = remap_bin_abundance(base, sid, suffix)
        if len(rb):
            out["bin_abundance"] = pd.concat([out["bin_abundance"], rb], ignore_index=True) \
                if len(out["bin_abundance"]) else rb
            omics += sorted(set(rb["omic"]))
        rf = remap_functions(base, sid, dbs, suffix)
        if len(rf):
            out["functions"] = pd.concat([out["functions"], rf], ignore_index=True) if len(out["functions"]) else rf
            omics += sorted(set(rf["omic"]))
        return sid, out, omics, None
    except Exception as e:
        return sid, None, [], "%s: %s" % (type(e).__name__, e)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="imp-explorer fraction", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="release directory (imp-explorer export)")
    ap.add_argument("--imp-root", required=True, help="folder with one sub-folder per sample of the fraction")
    ap.add_argument("--suffix", default="ext", help="added to the omic names: mg -> mg_<suffix>  [ext]")
    ap.add_argument("--label", default="", help="name of the fraction in the app  [extracellular for 'ext']")
    ap.add_argument("--remap-only", action="store_true", help="only the remapping/ counts (no IMP3 run of the "
                    "fraction, or not wanted)")
    ap.add_argument("--id-map", help="TSV/CSV: folder name, sample id")
    ap.add_argument("--id-regex", help="regular expression; its first group (or match) is the sample id")
    ap.add_argument("--id-case", choices=("keep", "upper", "lower"), default="keep")
    ap.add_argument("--function-dbs", default="", help="Mantis databases  [those of the release]")
    ap.add_argument("--kraken-db", default=None, help="Kraken2 database of a rerun (as for export)  [the release's "
                    "kraken_db]")
    ap.add_argument("--contig-taxonomy", default="auto", help="mmseqs2 LCA table of the fraction's contigs (as for "
                    "export): 'auto' (IMP3's imp3 contigtax output), 'none', or a pattern, e.g. "
                    "'/path/imp_ext_mg/contigs/{folder}ext/{folder}ext.{omic}.GTDB_lca.tsv'  [auto]")
    ap.add_argument("--smorfs", choices=("all", "supported", "validated", "none"), default=None,
                    help="smORFs of the fraction's assembly (as for export)  [the release's choice]")
    ap.add_argument("--protein-prefix", default=None, help="smORF protein id prefix  [the release's]")
    ap.add_argument("--format", choices=("auto", "parquet", "tsv"), default="auto")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args(argv)
    man = read_manifest(a.data)
    if not man:
        sys.exit("fraction: %s is not a release (no manifest.json)" % a.data)
    dbs = tuple(x for x in (a.function_dbs or ",".join(man.get("sources", {}).get("function_dbs") or
                                                       imp3.DEFAULT_FUNCTION_DBS)).split(",") if x)
    found = discover(a.imp_root)
    if not found:
        sys.exit("fraction: no sample folders with Stats/ or remapping/ in %s" % a.imp_root)
    try:
        ids = derive_ids([n for n, _ in found], read_id_map(a.id_map) if a.id_map else None, a.id_regex, a.id_case)
    except ValueError as e:
        sys.exit("fraction: %s" % e)
    smp = read_table(a.data, "samples")
    smp["sample_id"] = smp["sample_id"].astype(str)
    rel_ids = set(smp["sample_id"])
    kdb = a.kraken_db if a.kraken_db is not None else man.get("sources", {}).get("kraken_db", "")
    kdb = None if kdb in ("", "IMP3 output") else kdb
    src = man.get("sources", {})
    sprefix = a.protein_prefix or src.get("protein_prefix", "PROT")
    skeep = a.smorfs or src.get("smorfs", "all")
    jobs = [(sid, base, dbs, a.suffix, a.remap_only, kdb, a.contig_taxonomy or None, sprefix, skeep)
            for sid, (_, base) in zip(ids, found) if sid in rel_ids]
    unknown = sorted(set(ids) - rel_ids)
    if unknown:
        say("%d folders are not samples of the release (left out; check --id-*): %s"
            % (len(unknown), ", ".join(unknown[:10])))
    if not jobs:
        sys.exit("fraction: no folder matches a sample of the release")
    omics, errors = {}, {}
    spool = Spool(a.data, a.format)          # this run's rows, written to disk sample by sample
    out = Spool(a.data, a.format)            # the tables written back: release rows (in batches) + this run's rows
    try:
        with cf.ProcessPoolExecutor(max_workers=max(1, a.threads), mp_context=mp.get_context("spawn")) as ex:
            for i, (sid, res, om, err) in enumerate(ex.map(_one, jobs), 1):
                if err:
                    errors[sid] = err
                    say("%s: FAILED %s" % (sid, err))
                    continue
                for k in TABLES_:
                    spool.add(k, res[k])
                omics[sid] = om
                say("%d/%d %s: %s" % (i, len(jobs), sid, ", ".join("%s %d" % (k, len(res[k])) for k in TABLES_)))
                del res
        new = sorted({o for v in omics.values() for o in v})
        if not new:
            sys.exit("fraction: nothing read (no IMP3 outputs or remapping counts found)")
        for k in TABLES_:
            brings = spool.n(k) > 0
            for old in iter_table(a.data, k):        # the release's rows, in batches: those of this run replaced
                if "omic" in old.columns:
                    old = old[~old["omic"].astype(str).isin(new)]
                if k == "smorfs" and len(old) and "fraction" in old.columns and brings:
                    old = old[old["fraction"].astype(str) != a.suffix]      # this fraction's smORFs are replaced
                if k == "bins" and len(old) and brings:   # bins have no omic: those of this fraction by their id, only
                    # when this run brings bins (a --remap-only run of mt_ext must not drop the mg_ext bins of the
                    # same suffix)
                    old = old[~old["bin_id"].astype(str).str.contains(":%s:" % a.suffix, regex=False)]
                out.add(k, old)
            for p in spool.parts.get(k, []):
                out.add(k, pd.read_pickle(p))
            out.finish(k)
        tables_of = {k: spool.omics.get(k, set()) for k in TABLES_}
    finally:
        spool.close()
        out.close()
    for o in new:
        smp["has_" + o] = smp["sample_id"].map(lambda s: o in omics.get(s, []))
    write_table(smp, a.data, "samples", a.format)
    label = a.label or {"ext": "extracellular", "int": "intracellular"}.get(a.suffix, a.suffix)
    m = read_manifest(a.data)
    fr = m.setdefault("fractions", {})
    for o in new:
        base = o.split("_")[0]
        fr[o] = {"label": "%s %s%s" % (label, {"mg": "metagenome", "mt": "metatranscriptome"}.get(base, base),
                                       " (reads on the main assembly)" if o.endswith("_remap") else ""),
                 "source": os.path.abspath(a.imp_root), "samples": sum(1 for v in omics.values() if o in v),
                 "tables": [k for k in TABLES_ if o in tables_of[k]],
                 "kraken_db": kdb or "IMP3 output",
                 "contig_taxonomy": a.contig_taxonomy or ""}
    m.setdefault("failed_fraction_samples", {}).update(errors)
    with open(os.path.join(a.data, "manifest.json"), "w") as fh:
        json.dump(m, fh, indent=2, default=str)
    for o in new:
        say("%s: %d samples (%s)" % (o, fr[o]["samples"], fr[o]["label"]))
    return 0 if not errors else 2


if __name__ == "__main__":
    sys.exit(main())
