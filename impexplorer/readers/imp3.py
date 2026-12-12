"""Readers for one IMP3 sample output directory (IMP3 3.0, integrative mg + mt runs; single-omic runs work too).

Every function takes the sample directory and the sample id and returns a pandas DataFrame in the release model
(impexplorer.model.TABLES); missing files give an empty frame, never an error, so partly finished samples still load.
"""
import glob
import gzip
import io
import os
import re

import pandas as pd

from ..model import GTDB_RANKS, KRAKEN_RANKS, TABLES, mimag_tier

OMICS = ("mg", "mt")
DEFAULT_FUNCTION_DBS = ("kegg_ko", "kegg_module", "kegg_pathway", "cazy", "enzyme_ec")
FLAGSTAT = ("total", "primary", "secondary", "supplementary", "duplicates", "primary_duplicates", "mapped",
            "primary_mapped")


# ----------------------------------------------------------------------------- helpers
def find(base, *patterns):
    """first existing file among the patterns (each also tried with / without .gz)"""
    for p in patterns:
        for cand in (p, p + ".gz") if not p.endswith(".gz") else (p, p[:-3]):
            hits = sorted(glob.glob(os.path.join(base, cand)))
            hits = [h for h in hits if os.path.isfile(h) and os.path.getsize(h) > 0]
            if hits:
                return hits[0]
    return None


def text(path):
    if path is None:
        return ""
    with open(path, "rb") as fh:
        raw = fh.read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw.decode("utf-8", errors="replace")


def table(path, header="infer", comment=None, names=None):
    """TSV (plain or gzipped; cells padded with spaces as in Stats/all_bin_stats.tsv are stripped)"""
    t = text(path)
    if not t.strip():
        return pd.DataFrame()
    df = pd.read_csv(io.StringIO(t), sep="\t", header=0 if header == "infer" else header, comment=comment,
                     names=names, dtype=str, keep_default_na=False)
    df.columns = [str(c).strip() for c in df.columns]
    for c in df.columns:
        df[c] = df[c].str.strip()
    return df


def num(s):
    return pd.to_numeric(s, errors="coerce")


def empty(name):
    return pd.DataFrame(columns=TABLES[name]["columns"])


def assembly_prefix(base):
    """'mgmt' for integrative runs, 'mg' / 'mt' for single-omic runs"""
    for p in sorted(glob.glob(os.path.join(base, "Stats", "*", "*.assembly.contig_read_count.txt*"))):
        return os.path.basename(p).split(".assembly.")[0]
    for p in sorted(glob.glob(os.path.join(base, "Assembly", "*.assembly.merged.fa*"))):
        return os.path.basename(p).split(".assembly.")[0]
    return "mgmt"


def omics_present(base):
    return [o for o in OMICS if find(base, "Stats/%s/%s.read_stats.tsv" % (o, o), "Stats/%s/%s.stats" % (o, o),
                                       "Stats/%s/fastp.%s.json" % (o, o), "Preprocessing/%s.r1.preprocessed.fq.gz" % o)]


# ----------------------------------------------------------------------------- QC
def qc(base, sample):
    rows = []

    def add(omic, metric, value):
        v = num(pd.Series([value])).iloc[0]
        if pd.notna(v):
            rows.append((sample, omic, metric, float(v)))

    # IMP3 summary statistics (Stats/all_stats.tsv: type, step, number; reads per step, mapping, annotation)
    st = table(find(base, "Stats/all_stats.tsv"))
    if len(st.columns) == 3 and not {"type", "step", "number"} <= set(st.columns):   # written without a header
        st = table(find(base, "Stats/all_stats.tsv"), header=None, names=["type", "step", "number"])
    if {"type", "step", "number"} <= set(st.columns):
        for _, r in st.iterrows():
            add(r["type"], "imp:" + r["step"], r["number"])
    # read quality of raw and trimmed R1 (seqkit stats)
    for o in OMICS:
        rs = table(find(base, "Stats/%s/%s.read_stats.tsv" % (o, o)))
        if "file" in rs.columns:
            for _, r in rs.iterrows():
                tag = {"%s.r1.fq" % o: "raw", "%s.r1.trimmed.fq" % o: "trimmed"}.get(r["file"])
                if tag:
                    for col, m in (("num_seqs", "pairs"), ("avg_len", "avg_len"), ("Q30(%)", "q30_pct"),
                                   ("GC(%)", "gc_pct")):
                        add(o, "%s:%s" % (tag, m), r.get(col))
        # IMP3 3.0 without read_stats.tsv: trimmed pairs from all_stats (R1 after fastp), raw pairs and read
        # quality from fastp's JSON report
        have = {m for _, oo, m, _ in rows if oo == o}
        if "trimmed:pairs" not in have and {"type", "step", "number"} <= set(st.columns):
            x = st[(st["type"] == o) & st["step"].isin(["%s.r1.trimmed.fq.gz" % o, "%s.r1.trimmed.fq" % o])]
            if len(x):
                add(o, "trimmed:pairs", x["number"].iloc[0])
        fj = find(base, "Stats/%s/fastp.%s.json" % (o, o))
        if fj and "raw:pairs" not in have:
            import json
            try:
                js = json.loads(text(fj))
            except ValueError:
                js = {}
            pe = js.get("summary", {}).get("sequencing", "").startswith("paired")
            for tag, key in (("raw", "before_filtering"), ("trimmed", "after_filtering")):
                sm = js.get("summary", {}).get(key, {})
                if not sm:
                    continue
                if "%s:pairs" % tag not in have and not (tag == "trimmed" and any(
                        r[1] == o and r[2] == "trimmed:pairs" for r in rows)):
                    add(o, "%s:pairs" % tag, sm.get("total_reads", 0) / (2 if pe else 1))
                add(o, "%s:avg_len" % tag, sm.get("read1_mean_length"))
                add(o, "%s:q30_pct" % tag, 100 * sm["q30_rate"] if "q30_rate" in sm else None)
                add(o, "%s:gc_pct" % tag, 100 * sm["gc_content"] if "gc_content" in sm else None)
        # insert size (overlapping mates; short inserts) and duplication from fastp's report, also when the read
        # numbers come from read_stats.tsv
        if fj:
            import json
            try:
                js = json.loads(text(fj))
            except ValueError:
                js = {}
            if str(js.get("summary", {}).get("sequencing", "")).startswith("paired"):
                ins = js.get("insert_size") or {}
                hist, unk = ins.get("histogram") or [], ins.get("unknown") or 0
                tot = sum(hist) + unk
                if tot:
                    add(o, "trimmed:overlap_pct", 100.0 * (tot - unk) / tot)
                    add(o, "trimmed:insert_peak", ins.get("peak"))
            if "duplication" in js:
                add(o, "raw:dup_pct", 100.0 * (js.get("duplication") or {}).get("rate", 0))
        # Nonpareil diversity (mean of R1 / R2)
        vals = []
        for rr in ("r1", "r2"):
            t = table(find(base, "Stats/%s/%s.%s_nonpareil.diversity.txt" % (o, o, rr)), header=None,
                      names=["k", "v"])
            if len(t):
                vals += list(num(t.loc[t["k"].str.contains("diversity"), "v"]))
        if vals:
            add(o, "nonpareil_diversity", sum(vals) / len(vals))
    # mapping to the assembly (samtools flagstat, first column)
    ass = assembly_prefix(base)
    for o in OMICS:
        t = text(find(base, "Stats/%s/%s.assembly.contig_flagstat.txt" % (o, ass))).split()
        vals = dict(zip(FLAGSTAT, t)) if len(t) >= len(FLAGSTAT) else {}
        for k in ("total", "primary", "mapped", "primary_mapped"):
            add(o, "flagstat:" + k, vals.get(k))
        if vals:
            p, pm = num(pd.Series([vals["primary"], vals["primary_mapped"]]))
            if p and pm == pm:
                add(o, "mapped_fraction", pm / p)
    # assembly
    ln = table(find(base, "Stats/%s/%s.assembly.length.txt" % (ass, ass)), header=None, names=["contig", "len"])
    if len(ln):
        L = num(ln["len"]).dropna().sort_values(ascending=False)
        cs = L.cumsum()
        add(ass, "contigs", len(L))
        add(ass, "assembly_bp", L.sum())
        add(ass, "contigs_ge_1kb", int((L >= 1000).sum()))
        add(ass, "n50", L[cs >= L.sum() / 2].iloc[0] if len(L) else None)
        add(ass, "longest_contig", L.iloc[0] if len(L) else None)
    # contig taxonomy (imp3 contigtax): share of the contigs and bp classified, overall and per rank
    st = table(find(base, "Analysis/taxonomy/mmseqs2/%s.mmseqs2.contig.stats.tsv" % ass))
    if {"level", "contigs_pct", "bp_pct"} <= set(st.columns):
        for _, r in st.iterrows():
            if r["level"] != "all":
                add(ass, "contigtax:%s:contigs_pct" % r["level"], r["contigs_pct"])
                add(ass, "contigtax:%s:bp_pct" % r["level"], r["bp_pct"])
    return pd.DataFrame(rows, columns=TABLES["qc"]["columns"]) if rows else empty("qc")


# ----------------------------------------------------------------------------- taxonomy
def _kreport(path, sample, omic, rank_code):
    """Kraken-style report (also Bracken's kraken_bracken_<rank>.report): pct, clade reads, direct reads, rank,
    taxid, name"""
    t = text(path)
    rows = []
    for line in t.splitlines():
        f = line.split("\t")
        if len(f) < 6 or f[3].strip() != rank_code:
            continue
        rows.append((sample, omic, "kraken2_bracken", KRAKEN_RANKS[rank_code], f[5].strip(), f[4].strip(),
                     float(f[1])))
    return rows


def _bracken(path, sample, omic, rank):
    t = table(path)
    if "name" not in t.columns:
        return []
    return [(sample, omic, "kraken2_bracken", rank, r["name"], r.get("taxonomy_id", ""), float(r["new_est_reads"]))
            for _, r in t.iterrows()]


MOTU_RANKS = {"k": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}


def _motus(path, sample, omic):
    """mOTUs profile: '#'-comment lines (last: '#consensus_taxonomy\t<sample>'); plain (one row per mOTU) or
    hierarchical (-p -A / -k all: 'k__Bacteria|p__...|...' rows for every rank). Ranked rows keep their rank
    (domain ... species). An mOTU is a species-level cluster: its row ('s__<name> [ref_mOTU_...]', or
    '<name> [ref_mOTU_...]' in a plain profile) gets rank 'species', the mOTU id as taxid; several mOTUs with the
    same species name are summed by the app. 't__' rows and unparsed names get rank 'motu'; 'unassigned' rows are
    dropped."""
    rows = []
    for line in text(path).splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 2:
            continue
        v = num(pd.Series([f[-1]])).iloc[0]
        if pd.isna(v) or v <= 0:
            continue
        leaf = f[0].strip().split("|")[-1].strip()
        if leaf.lower().startswith("unassigned") or leaf == "-1":
            continue
        m = re.search(r"\[((?:ref|meta|ext)_mOTU_v\d+_\d+)\]", leaf)
        pm = re.match(r"([kpcofgst])__(.*)$", leaf)
        if pm and pm.group(1) == "t":
            rank, name = "motu", pm.group(2)
        elif m:
            rank, name = "species", re.sub(r"^[a-z]__", "", leaf)
        elif pm:
            rank, name = MOTU_RANKS[pm.group(1)], pm.group(2)
        else:
            rank, name = "motu", leaf
        rows.append((sample, omic, "motus", rank, re.sub(r"\s*\[[^\]]+\]\s*$", "", name).strip(),
                     m.group(1) if m else "", float(v)))
    return rows


def taxonomy(base, sample, ranks=("D", "P", "C", "O", "F", "G", "S"), kraken_db=None):
    """Kraken2 / Bracken and mOTUs profiles. kraken_db: name of a Kraken2 database rerun, read from
    Analysis/taxonomy/bracken_<db>/<omic>/<omic>.combined.<rank>.bracken (paired + single reads; domain = R1);
    without it the IMP3 Bracken outputs. With kraken_db only that database is read (no fallback), so a release
    never mixes two databases."""
    rows = []
    level_name = {"D": "domains", "P": "phylums", "C": "classes", "O": "orders", "F": "families", "G": "genuses",
                  "S": "species"}
    for o in OMICS:
        for rc in ranks:
            if kraken_db:
                b = find(base, *["Analysis/taxonomy/bracken_%s/%s/%s.combined.%s.bracken" % (kraken_db, o, o, x)
                                 for x in ((rc, "R1") if rc == "D" else (rc,))])
                if b:
                    rows += _bracken(b, sample, o, KRAKEN_RANKS[rc])
                continue
            # IMP3 >= 3.0: Analysis/taxonomy/bracken/<omic>/<rank>.bracken; older: kraken/<omic>.kraken_bracken_*.report
            b = find(base, "Analysis/taxonomy/bracken/%s/%s.bracken" % (o, rc))
            if b:
                rows += _bracken(b, sample, o, KRAKEN_RANKS[rc])
                continue
            k = find(base, "Analysis/taxonomy/kraken/%s.kraken_bracken_%s.report" % (o, level_name[rc]),
                     "Analysis/taxonomy/bracken/%s/kraken_bracken_%s.report" % (o, level_name[rc]))
            if k:
                rows += _kreport(k, sample, o, rc)
        m = find(base, "Analysis/taxonomy/mOTUs/%s.mOTU.counts.tsv" % o)
        if m:
            rows += _motus(m, sample, o)
    if not rows:
        return empty("taxonomy")
    df = pd.DataFrame(rows, columns=["sample_id", "omic", "source", "rank", "taxon", "taxid", "reads"])
    df = df[df["reads"] > 0]
    tot = df.groupby(["omic", "source", "rank"])["reads"].transform("sum")
    df["rel_abundance"] = df["reads"] / tot
    return df[TABLES["taxonomy"]["columns"]].reset_index(drop=True)


LCA_PREFIX = {"d": "domain", "k": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
              "s": "species"}


def _gtdb_names(lineage):
    """'d_Bacteria;...;g_Blautia A;s_Blautia A sp000' (mmseqs2 taxonomy of a GTDB database, '_' turned into ' ')
    -> {rank: name} in GTDB / Kraken2-GTDB spelling: genus 'Blautia_A', species 'Blautia_A sp000'"""
    out = {}
    for part in str(lineage or "").split(";"):
        m = re.match(r"^([a-z])_{1,2}(.+)$", part.strip())
        if m and m.group(1) in LCA_PREFIX and m.group(2).strip():
            out[LCA_PREFIX[m.group(1)]] = m.group(2).strip()
    if "genus" in out:
        g = out["genus"]
        g_ = g.replace(" ", "_")
        if "species" in out and out["species"].startswith(g + " "):
            out["species"] = g_ + out["species"][len(g):]
        out["genus"] = g_
    return out


def contig_reads(base, omic):
    """{contig: reads} of an omic on the sample's assembly (Stats/<omic>/<assembly>.assembly.contig_read_count.txt)"""
    ass = assembly_prefix(base)
    rc = table(find(base, "Stats/%s/%s.assembly.contig_read_count.txt" % (omic, ass)), header=None,
               names=["contig", "start", "end", "reads"])
    return dict(zip(rc["contig"], num(rc["reads"]).fillna(0))) if len(rc) else {}


def match_contigs(names, reads):
    """map the contig names of a taxonomy file onto those of the read counts: exactly, else by the last '_' field
    (e.g. 'SBHC01_merged_C0000100779' vs 'C0000100779') when that is unique on both sides"""
    names = list(names)
    if sum(n in reads for n in names) >= 0.5 * max(1, len(names)):
        return {n: n for n in names if n in reads}
    key = lambda x: str(x).rsplit("_", 1)[-1]
    rk = {}
    for c in reads:
        rk.setdefault(key(c), []).append(c)
    nk = {}
    for n in names:
        nk.setdefault(key(n), []).append(n)
    return {v[0]: rk[k][0] for k, v in nk.items() if len(v) == 1 and len(rk.get(k, [])) == 1}


def contig_taxonomy(path, base, sample, omic, read_omics=None):
    """mmseqs2 easy-taxonomy LCA of the assembled contigs (<prefix>_lca.tsv: contig, taxid, rank, name, ..., lineage)
    -> taxonomy rows of source 'mmseqs2_gtdb': per rank the reads of the omic on the contigs assigned at that rank or
    below (Stats/<omic>/*.assembly.contig_read_count.txt). Unclassified contigs are left out. Returns rows and a note
    (share of contigs with read counts)."""
    t = table(path, header=None)
    if t.empty or t.shape[1] < 9:
        return [], "no LCA table"
    rows, notes = [], []
    lin = t.iloc[:, -1] if t.shape[1] >= 9 else None
    for o in (read_omics or (omic,)):
        reads = contig_reads(base, o)
        if not reads:
            notes.append("%s: no contig read counts" % o)
            continue
        mp = match_contigs(t.iloc[:, 0], reads)
        notes.append("%s: %d of %d contigs matched" % (o, len(mp), len(t)))
        acc = {}
        for c, l in zip(t.iloc[:, 0], lin):
            if c not in mp:
                continue
            r = reads.get(mp[c], 0)
            if r <= 0:
                continue
            for rank, name in _gtdb_names(l).items():
                acc[(rank, name)] = acc.get((rank, name), 0) + r
        rows += [(sample, o if read_omics else omic, "mmseqs2_gtdb", rank, name, "", float(v))
                 for (rank, name), v in acc.items()]
    return rows, "; ".join(notes)


# ----------------------------------------------------------------------------- bins
_BIN_COLS = {"bin": "bin", "completeness": "completeness", "contamination": "contamination",
             "contig_n50": "contig_n50", "genome_size": "genome_size", "gc_content": "gc",
             "classification": "classification", "closest_genome_reference": "closest_genome_reference",
             "closest_genome_ani": "closest_genome_ani", "grid": "grid", "coverage": "coverage"}


def bins(base, sample):
    ass = assembly_prefix(base)
    t = table(find(base, "Stats/all_bin_stats.tsv", "Stats/%s/%s.bins.tsv" % (ass, ass)))
    if t.empty or "Bin" not in t.columns:
        return empty("bins")
    t.columns = [re.sub(r"[^a-z0-9]+", "_", c.lower()).strip("_") for c in t.columns]
    df = pd.DataFrame({new: t[old] if old in t.columns else "" for old, new in _BIN_COLS.items()})
    for c in ("completeness", "contamination", "contig_n50", "genome_size", "gc", "closest_genome_ani", "grid",
              "coverage"):
        df[c] = num(df[c])
    df.insert(0, "sample_id", sample)
    df.insert(0, "bin_id", sample + ":" + df["bin"])
    df["quality"] = [mimag_tier(c, x) for c, x in zip(df["completeness"], df["contamination"])]
    ranks = df["classification"].fillna("").str.split(";")
    for i, r in enumerate(GTDB_RANKS):
        df[r] = [(x[i][3:] if len(x) > i and len(x[i]) > 3 else "") for x in ranks]
    return df[TABLES["bins"]["columns"]]


def contig2bin(base):
    t = table(find(base, "Binning/MetaWrap/bins.contigs"), header=None, names=["contig", "bin"])
    return dict(zip(t["contig"], t["bin"])) if len(t) else {}


def bin_abundance(base, sample):
    c2b = contig2bin(base)
    if not c2b:
        return empty("bin_abundance")
    ass = assembly_prefix(base)
    out = []
    for o in OMICS:
        rc = table(find(base, "Stats/%s/%s.assembly.contig_read_count.txt" % (o, ass)), header=None,
                   names=["contig", "start", "end", "reads"])
        if rc.empty:
            continue
        rc["reads"] = num(rc["reads"]).fillna(0)
        rc["length_bp"] = num(rc["end"]) - num(rc["start"])
        dp = table(find(base, "Stats/%s/%s.assembly.contig_depth.txt" % (o, ass)), header=None,
                   names=["contig", "depth"])
        depth = dict(zip(dp["contig"], num(dp["depth"]))) if len(dp) else {}
        rc["bin"] = rc["contig"].map(c2b)
        rc["depth_bp"] = rc["contig"].map(depth).fillna(0) * rc["length_bp"]
        mapped = rc["reads"].sum()
        g = rc.dropna(subset=["bin"]).groupby("bin").agg(reads=("reads", "sum"), length_bp=("length_bp", "sum"),
                                                          depth_bp=("depth_bp", "sum")).reset_index()
        g["mean_depth"] = g["depth_bp"] / g["length_bp"].where(g["length_bp"] > 0)
        g["share_mapped"] = g["reads"] / mapped if mapped else float("nan")
        g["rpkm"] = g["reads"] / (g["length_bp"] / 1e3) / (mapped / 1e6) if mapped else float("nan")
        g["omic"] = o
        g["sample_id"] = sample
        g["bin_id"] = sample + ":" + g["bin"]
        out.append(g)
    if not out:
        return empty("bin_abundance")
    return pd.concat(out, ignore_index=True)[TABLES["bin_abundance"]["columns"]]


# ----------------------------------------------------------------------------- functions
def _featurecounts(path):
    """featureCounts table -> {feature: reads} (sum of the BAM columns: paired + single reads)"""
    t = table(path, comment="#")
    if t.empty or "Geneid" not in t.columns:
        return {}
    cnt = t[t.columns[6:]].apply(num).fillna(0).sum(axis=1)
    s = pd.Series(cnt.values, index=t["Geneid"])
    s = s.groupby(level=0).sum()
    return s[s > 0].to_dict()


# ids kept per database: Mantis lists Pfam accessions and names (PF00202 and Aminotran_3) for the same domain,
# so counting both would count the reads twice; the same for COG ids next to other eggNOG ids
ID_PATTERN = {"pfam": re.compile(r"PF\d{5}$"), "cog": re.compile(r"COG\d{4}$")}


def functions(base, sample, dbs=DEFAULT_FUNCTION_DBS):
    rows = []
    for o in OMICS:
        for db in dbs:
            fc = _featurecounts(find(base, "Analysis/annotation/%s.mantis.%s.counts.tsv" % (o, db)))
            rx = ID_PATTERN.get(db)
            if rx is not None:
                fc = {re.sub(r"\.\d+$", "", f): v for f, v in fc.items() if rx.match(re.sub(r"\.\d+$", "", f))} \
                    or fc                        # other id formats: kept as they are
            for f, v in fc.items():
                rows.append((sample, o, db, f, v))
    return pd.DataFrame(rows, columns=TABLES["functions"]["columns"]) if rows else empty("functions")


# ----------------------------------------------------------------------------- one sample
# IMP3's contig taxonomy (imp3 contigtax): MMseqs2 LCA table of the assembly, same format as easy-taxonomy's _lca.tsv
IMP3_CONTIGTAX = os.path.join("Analysis", "taxonomy", "mmseqs2", "{omic}.mmseqs2.contig.lca.tsv.gz")


# ----------------------------------------------------------------------------- smORFs (imp3 smorf)
SMORF_NUM = ("start", "end", "length_aa", "unique_peptides", "gmsc_identity", "mg_reads", "mt_reads")


def _fasta(path):
    seqs, name, buf = {}, None, []
    for line in text(path).splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def protein_id(seq, prefix):
    """<prefix>_<16 hex of the MD5 of the protein> (first residue M, no trailing *, upper case: as the study's
    protein database, build_protein_db.py)"""
    import hashlib
    s = ("M" + seq[1:]).rstrip("*").upper() if seq else ""
    return "%s_%s" % (prefix, hashlib.md5(s.encode()).hexdigest()[:16]) if s else ""


def smorfs(base, sample, prefix="PROT", keep="all"):
    """smORF table of the sample (imp3 smorf) -> (smorfs DataFrame, function rows of db smorf_gmsc_family and
    smorf_pfam: reads of mg / mt per GMSC family (gmsc_class 'family' only) and per Pfam domain, a smORF with several
    domains split evenly). keep: all | supported (support not 'none') | validated (metaproteomics) | none"""
    if keep == "none":
        return empty("smorfs"), []
    t = table(find(base, "Analysis/smORF/*.smorf_table.tsv"))
    if t.empty or "smORF" not in t.columns:
        return empty("smorfs"), []
    t = t.rename(columns={"smORF": "smorf_id"})
    seqs = _fasta(find(base, "Analysis/smORF/*.smorf.faa"))
    t["protein_id"] = [protein_id(seqs.get(i, ""), prefix) for i in t["smorf_id"]]
    c2b = contig2bin(base)
    t["bin_id"] = [("%s:%s" % (sample, c2b[c])) if c in c2b else "" for c in t["contig"]]
    t["sample_id"], t["fraction"] = sample, ""
    for c in TABLES["smorfs"]["columns"]:
        if c not in t.columns:
            t[c] = ""
    for c in SMORF_NUM:
        t[c] = num(t[c])
    fun = []
    for o in OMICS:
        r = t["%s_reads" % o]
        if not (r > 0).any():
            continue
        fam = t[(t["gmsc_class"] == "family") & (t["gmsc_family"] != "") & (r > 0)]
        if len(fam):
            g = fam.groupby("gmsc_family")["%s_reads" % o].sum()
            fun += [(sample, o, "smorf_gmsc_family", f, float(v)) for f, v in g.items() if v > 0]
        pf = t[(t["pfam"] != "") & (r > 0)][["pfam", "%s_reads" % o]]
        acc = {}
        for p, v in zip(pf["pfam"], pf["%s_reads" % o]):
            dom = [x for x in p.split(",") if x]
            for d in dom:
                acc[d] = acc.get(d, 0.0) + v / len(dom)
        fun += [(sample, o, "smorf_pfam", d, v) for d, v in acc.items() if v > 0]
    if keep == "supported":
        t = t[t["support"].isin(["MG+MT", "MG only", "MT only"])]
    elif keep == "validated":
        t = t[t["status"] == "validated"]
    return t[TABLES["smorfs"]["columns"]].reset_index(drop=True), fun


def contig_taxonomy_rows(pattern, base, sample, folder=None):
    """contig taxonomy of the sample's assembly from a file pattern ({sample}, {folder}, {omic}; omic = the reads
    counted on the contigs, mg and mt of the run); pattern 'auto' = IMP3's own output (imp3 contigtax,
    <sample>/Analysis/taxonomy/mmseqs2/<assembly>.mmseqs2.contig.lca.tsv.gz). -> DataFrame in the taxonomy model, notes"""
    rows, notes = [], []
    auto = pattern == "auto"
    if auto:
        pattern = os.path.join(base.replace("{", "{{").replace("}", "}}"), IMP3_CONTIGTAX)
    for o in omics_present(base) or OMICS:
        p = pattern.format(sample=sample, folder=folder or os.path.basename(base.rstrip("/")), omic=o)
        hit = find("", p)
        if not hit:
            hit = find("", pattern.format(sample=sample, folder=folder or os.path.basename(base.rstrip("/")),
                                          omic=assembly_prefix(base)))
        if not hit:
            continue
        r, n = contig_taxonomy(hit, base, sample, o)
        rows += r
        notes.append(n)
    if not rows:
        return empty("taxonomy"), ([] if auto else notes)
    df = pd.DataFrame(rows, columns=["sample_id", "omic", "source", "rank", "taxon", "taxid", "reads"])
    df = df.groupby(["sample_id", "omic", "source", "rank", "taxon", "taxid"], as_index=False)["reads"].sum()
    df["rel_abundance"] = df["reads"] / df.groupby(["omic", "rank"])["reads"].transform("sum")
    return df[TABLES["taxonomy"]["columns"]], notes


def read_sample(base, sample, function_dbs=DEFAULT_FUNCTION_DBS, kraken_db=None, contig_tax=None,
                smorf_prefix="PROT", smorf_keep="all"):
    tax = taxonomy(base, sample, kraken_db=kraken_db)
    sm, sm_fun = smorfs(base, sample, smorf_prefix, smorf_keep)
    fun = functions(base, sample, function_dbs)
    if sm_fun:
        sf = pd.DataFrame(sm_fun, columns=TABLES["functions"]["columns"])
        fun = pd.concat([fun, sf], ignore_index=True) if len(fun) else sf
    notes = []
    if contig_tax and contig_tax != "none":
        ct, notes = contig_taxonomy_rows(contig_tax, base, sample)
        notes = notes or ([] if contig_tax == "auto" else ["contig taxonomy: no LCA table found"])
        if len(ct):
            tax = pd.concat([tax, ct], ignore_index=True) if len(tax) else ct
    return {"qc": qc(base, sample), "taxonomy": tax, "bins": bins(base, sample),
            "bin_abundance": bin_abundance(base, sample), "functions": fun, "smorfs": sm,
            "_omics": omics_present(base), "_notes": ["contig taxonomy " + n if not n.startswith("contig") else n
                                                      for n in notes]}
