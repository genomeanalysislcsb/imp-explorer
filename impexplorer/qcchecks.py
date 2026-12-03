"""Sample and study QC checks of a release, run by 'imp-explorer qc' (after the rules of sampleqc).

Built on the QC of the COVALUX microbiome analysis (A. Cosic, 2026). Read-based genus / species profiles
(Kraken2/Bracken) of the release; human reads (Homo) are left out of every check.

identity      Does each metatranscriptome (mt) come from the same person as its metagenome (mg)? For every mt
              library the most similar mg of the whole release is searched with a rarity-weighted score of shared
              species: score(mt i, mg j) = sum over species present in both (>= --identity-min-rel) of -ln(p_s),
              p_s = share of all mg samples carrying species s (a species few people carry counts more), then
              z-standardised per mg over all mt libraries (removes the advantage of species-rich mg samples).
              margin = best z of the own person (own sample, or any visit with --participant) - best z of any
              other person. category: own_sample / own_participant (the most similar mg is the own one) / check
              (another person scores at least as high, margin <= 0) / strong_check (margin <= --identity-strong,
              and with --participant two samples of that other person among the five most similar mg: a likely
              mix-up) / not_assessable (mt below --identity-min-pairs, no species or no own mg).
              Taxonomy cannot prove a mix-up; read-level fingerprints (Mash, sourmash) or strains can.
              Table qc_identity; check -> WARN, strong_check -> FAIL of the mt layer in sample_qc.
              --sourmash (optional) confirms the flagged libraries with the reads: k-mer sketches of the
              preprocessed R1 reads (sourmash, k 31, scaled 1000) of the flagged mt, its own mg and the mg it
              matches; containment of the mt k-mers in each mg (sm_own, sm_other). Unflagged samples are
              sketched as controls: median containment in the own mg and in another person's mg; sm_shift =
              (sm_other - sm_own) / (control own - control cross) -> sm_verdict confirmed (sm_shift >= 0.5),
              not_confirmed (sm_shift <= 0: FAIL becomes WARN), unclear, no_reads. Without controls:
              confirmed with sm_other >= 2 x sm_own.

contaminants  Contaminant genera without blanks, from the data, per layer (mg, mt):
              rna_no_dna   (mt) genus >= 1e-4 in the mt of a sample, while the mg of the same samples has it
                           (>= 1e-5) in fewer than 10 % of them (>= 5 such samples); genera named *virus exempt
              batch        abundance depends on the library batch of the layer (--batch, e.g. mt=plate,mg=flowcell)
                           within each group: Kruskal-Wallis BH q < 0.01 and effect size eta2 >= 0.10
              kit_list     genus on the list of reagent contaminants of Salter et al. 2014 (BMC Biology 12:87;
                           --kit-list replaces it), minus the genera native to the habitat (--habitat)
              low_input    share rises as the DNA / RNA concentration of the extract falls (--conc, decontam-like):
                           Spearman rho <= -0.3 and BH q < 0.05
              Before the rules, every genus gets its lineage from the Kraken2 reports of the samples (domain,
              kingdom): plants and animals are left out (status non_microbial, as the 58 plant and 31 animal
              genera of COVALUX), --exempt genera too (status exempt).
              contaminant: mt  rna_no_dna on its own, or kit_list + one data rule (batch / low_input)
                           mg  kit_list + one data rule
              suspect:     a data rule without the kit list (kept; for a sensitivity analysis); and rna_no_dna of
                           a eukaryotic microbe (fungi, protists: little DNA next to many transcripts) or of a genus
                           that lives in the gut of some samples (mg >= 1e-3 in >= 2 samples: RNA without DNA in the
                           others points to cross-talk between libraries, not to a reagent)
              Tables qc_contaminant_rules (every tested genus), qc_contaminant_load (share of the genus-level
              profile in contaminant genera, per sample and layer). 'imp-explorer cohort --contaminants' removes
              them before the analysis.

balance       Are the groups sequenced and processed alike? Every QC metric (read pairs, host and rRNA share,
              mapping, high-quality MAGs, contaminant load, identity margin) compared between the groups of
              --group-col (Mann-Whitney for two groups, Kruskal-Wallis for more; with --participant on one median per
              participant). Table qc_balance.
confounding   Group against every batch column (Cramer's V, chi-square p); V >= 0.5 is flagged: a group
              difference and a batch effect cannot be told apart there. Table qc_confounding.
"""
import math
import os
import re

import numpy as np
import pandas as pd

from .release import read_table, table_path

HERE = os.path.dirname(os.path.abspath(__file__))
KIT_LIST = os.path.join(HERE, "data", "salter2014_kit_contaminants.tsv")
# genera of the kit list that belong to the habitat (COVALUX contaminant check v0.1.0)
NATIVE = {"gut": {"Escherichia", "Enterobacter", "Streptococcus"},
          "oral": {"Streptococcus", "Kingella", "Abiotrophia", "Corynebacterium"},
          "none": set()}
HUMAN = re.compile(r"^Homo(\s|$)")
CATEGORIES = ("own_sample", "own_participant", "check", "strong_check", "not_assessable")


# ---------------------------------------------------------------- profiles

def profiles(release, rank, source="kraken2_bracken"):
    """{omic: samples x taxa relative abundance} of one rank (Homo left out, rows renormalised)"""
    tax = read_table(release, "taxonomy")
    out = {}
    if tax.empty:
        return out
    d = tax[(tax["source"] == source) & (tax["rank"] == rank)]
    d = d[~d["taxon"].astype(str).str.match(HUMAN)]
    for o, x in d.groupby("omic"):
        M = x.pivot_table(index="sample_id", columns="taxon", values="reads", aggfunc="sum", fill_value=0)
        M.index = M.index.astype(str)
        tot = M.sum(axis=1)
        M = M[tot > 0].div(tot[tot > 0], axis=0)
        out[str(o)] = M
    return out


def qc_value(release, omic, metric):
    qc = read_table(release, "qc")
    if qc.empty:
        return pd.Series(dtype=float)
    v = qc[(qc["omic"] == omic) & (qc["metric"] == metric)].groupby("sample_id")["value"].first()
    v.index = v.index.astype(str)
    return pd.to_numeric(v, errors="coerce")


NON_MICROBIAL_KINGDOMS = {"Viridiplantae", "Metazoa"}


def parse_kreport(path, genera):
    """Kraken2 report -> {genus: (domain, kingdom)} for the genera asked for (the lineage is read from the
    indentation). Rank code, taxid and name are the last three columns: 6 columns (pct, clade reads, direct reads,
    rank, taxid, name) or 8 with --report-minimizer-data (two minimizer columns before the rank)"""
    import gzip
    out, stack = {}, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 6 or not f[-3].strip():
                continue
            rank, raw = f[-3].strip(), f[-1]
            name = raw.strip()
            depth = (len(raw) - len(raw.lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            stack.append((depth, rank, name))
            if rank == "G" and name in genera and name not in out:
                dom = next((n for _, r, n in stack if r == "D"), "")
                kng = next((n for _, r, n in stack if r == "K"), "")
                out[name] = (dom, kng)
    return out


def imp_dirs(release, imp_root=None):
    """{sample_id: IMP3 folder} of a release; relative imp_dir paths are taken from imp_root, else from the root
    export recorded in the manifest (exports from imp-explorer 0.5 on), else from the release's parent folder"""
    from .release import read_manifest
    smp = read_table(release, "samples")
    if "imp_dir" not in smp.columns:
        return {}
    root = imp_root or read_manifest(release).get("sources", {}).get("imp_root") or ""
    out = {}
    for sid, p in zip(smp["sample_id"].astype(str), smp["imp_dir"]):
        if p is None or (isinstance(p, float) and p != p) or not str(p).strip():
            continue
        p = str(p)
        out[sid] = p if os.path.isabs(p) else os.path.join(root, p) if root else \
            os.path.join(os.path.dirname(os.path.abspath(release)), p)
    return out


def lineage(release, genera, max_reports=60, dirs=None, where=None, per_genus=3):
    """{genus: (domain, kingdom)} from the Kraken2 reports of the IMP3 sample folders of the release (until every
    genus is found or max_reports were read); then, for genera still without a lineage (rare ones such as plants or
    eukaryotic microbes in a few samples), the reports of up to per_genus samples that have them (where: {genus:
    [sample_id, ...]}); {} when the folders are not reachable"""
    want, out, n, seen = set(genera), {}, 0, set()
    dirs = dirs if dirs is not None else imp_dirs(release)

    def read(d):
        for o in ("mt", "mg"):
            p = kraken_report(d, o)
            if p and p not in seen:
                seen.add(p)
                out.update(parse_kreport(p, want - set(out)))
        return True

    for d in dirs.values():
        if not want - set(out) or n >= max_reports:
            break
        if os.path.isdir(d):
            n += read(d)
    for g in sorted(want - set(out)):
        if g in out:
            continue
        for s in [s for s in (where or {}).get(g, []) if s in dirs][:per_genus]:
            if g in out:
                break
            if os.path.isdir(dirs[s]):
                read(dirs[s])
    return out


def kraken_report(d, omic):
    """a Kraken-style report with the lineage of one omic in an IMP3 folder: the Kraken2 report, else Bracken's
    genus / species report (same layout), else any *kraken*report* below Analysis/taxonomy"""
    import glob
    from .readers.imp3 import find
    p = find(d, "Analysis/taxonomy/kraken/%s.kraken.report" % omic,
             "Analysis/taxonomy/kraken/%s.kraken.unfiltered.report" % omic,
             "Analysis/taxonomy/kraken2/%s.kraken2.report" % omic,
             "Analysis/taxonomy/kraken/%s.kraken_bracken_genus.report" % omic,
             "Analysis/taxonomy/kraken/%s.kraken_bracken_genuses.report" % omic,
             "Analysis/taxonomy/bracken/%s/kraken_bracken_genus.report" % omic,
             "Analysis/taxonomy/kraken/%s.kraken_bracken_species.report" % omic,
             "Analysis/taxonomy/bracken/%s/kraken_bracken_species.report" % omic)
    if p:
        return p
    hits = sorted(h for h in glob.glob(os.path.join(d, "Analysis", "taxonomy", "**", "*%s*report*" % omic),
                                       recursive=True) if "kraken" in os.path.basename(h).lower()
                  and "contig" not in os.path.basename(h).lower() and os.path.getsize(h) > 0)
    return hits[0] if hits else None


def _bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    n = ok.sum()
    if n:
        o = np.argsort(p[ok])
        r = p[ok][o] * n / np.arange(1, n + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty(n)
        qq[o] = np.minimum(r, 1)
        q[ok] = qq
    return q


# ---------------------------------------------------------------- MG-MT identity

def identity(mg, mt, participant=None, mt_pairs=None, min_pairs=5e6, min_rel=1e-4, strong=-1.5):
    """mg, mt: samples x species relative abundance; participant: {sample_id: person}; mt_pairs: Series.
    -> DataFrame, one row per sample with an mt profile"""
    participant = participant or {}
    person = lambda s: str(participant.get(s, s)) if pd.notna(participant.get(s, s)) else s  # noqa: E731
    cols = mg.columns.union(mt.columns)
    A = (mg.reindex(columns=cols, fill_value=0) >= min_rel).astype(float)
    p = A.mean(axis=0).values
    w = np.where(p > 0, -np.log(np.where(p > 0, p, 1)), 0.0)
    B = (mt.reindex(columns=cols, fill_value=0) >= min_rel).astype(float)
    rows, assess = [], []
    for sid in B.index:
        r = {"sample_id": sid, "participant": participant.get(sid, ""), "mt_pairs": np.nan,
             "mt_species": int(B.loc[sid].sum())}
        if mt_pairs is not None and sid in mt_pairs.index:
            r["mt_pairs"] = float(mt_pairs[sid])
        why = ""
        if pd.notna(r["mt_pairs"]) and r["mt_pairs"] < min_pairs:
            why = "mt read pairs %.3g < %.3g" % (r["mt_pairs"], min_pairs)
        elif r["mt_species"] == 0:
            why = "no species >= %g in the mt" % min_rel
        elif not any(person(j) == person(sid) for j in A.index):
            why = "no mg of the same %s" % ("participant" if participant else "sample")
        r["category"], r["reason"] = ("not_assessable", why) if why else ("", "")
        rows.append(r)
        if not why:
            assess.append(sid)
    out = pd.DataFrame(rows)
    if not len(assess) or len(A) < 3:
        if len(out):
            out.loc[out["category"] == "", ["category", "reason"]] = ["not_assessable", "too few samples"]
        return _identity_cols(out)
    S = B.loc[assess].values @ (A.values * w).T                     # mt x mg
    mu, sd = S.mean(axis=0), S.std(axis=0, ddof=1) if len(assess) > 1 else np.zeros(S.shape[1])
    Z = np.where(sd > 0, (S - mu) / np.where(sd > 0, sd, 1), np.nan)
    mg_ids = list(A.index)
    mg_person = np.array([person(j) for j in mg_ids])
    res = {}
    for k, sid in enumerate(assess):
        z = Z[k]
        own = mg_person == person(sid)
        zo = np.where(own & np.isfinite(z), z, -np.inf)
        zx = np.where(~own & np.isfinite(z), z, -np.inf)
        if not np.isfinite(zo.max()):
            res[sid] = {"category": "not_assessable", "reason": "own mg not comparable"}
            continue
        jo, jx = int(zo.argmax()), int(zx.argmax())
        margin = zo.max() - zx.max() if np.isfinite(zx.max()) else np.inf
        top5 = [i for i in np.argsort(-np.where(np.isfinite(z), z, -np.inf))[:5]]
        other = mg_person[jx]
        n_other_top5 = sum(1 for i in top5 if mg_person[i] == other)
        if margin > 0:
            cat = "own_sample" if mg_ids[jo] == sid else "own_participant"
            why = ""
        else:
            two = n_other_top5 >= 2 if participant else True
            cat = "strong_check" if margin <= strong and two else "check"
            why = "mt closer to the mg of %s (%s) than to its own (margin %.2f)" % (
                mg_ids[jx], "participant " + other if participant else "another sample", margin)
        res[sid] = {"own_z": float(zo.max()), "own_best": mg_ids[jo], "other_z": float(zx.max()),
                    "other_best": mg_ids[jx] if np.isfinite(zx.max()) else "",
                    "other_participant": other if participant else "", "margin": float(margin),
                    "other_in_top5": int(n_other_top5), "category": cat, "reason": why}
    for c in ("own_z", "own_best", "other_z", "other_best", "other_participant", "margin", "other_in_top5"):
        out[c] = [res.get(s, {}).get(c, np.nan) for s in out["sample_id"]]
    for c in ("category", "reason"):
        out[c] = [res[s][c] if s in res else v for s, v in zip(out["sample_id"], out[c])]
    return _identity_cols(out)


def _identity_cols(out):
    cols = ["sample_id", "participant", "mt_pairs", "mt_species", "own_z", "own_best", "other_z", "other_best",
            "other_participant", "margin", "other_in_top5", "category", "reason"]
    return out.reindex(columns=cols)


# ---------------------------------------------------------------- identity of the other libraries

def mapping_fractions(release):
    """{library: Series sample_id -> share of the library's reads mapped to the assembly of the sample}: mt (IMP3
    mapping to the co-assembly), mg_ext / mt_ext (IMP3 remap onto the intracellular assembly, 'imp-explorer fraction'),
    srna_<fraction> (sRNA-IMP assembly_mapped_fraction, 'imp-explorer srna')"""
    out = {}
    qc = read_table(release, "qc")
    if not qc.empty:
        q = qc[qc["metric"] == "mapped_fraction"]
        for o, x in q.groupby("omic"):
            o = str(o)
            lib = o[:-len("_remap")] if o.endswith("_remap") else o
            if lib == "mg" or (not o.endswith("_remap") and o != "mt"):
                continue                      # mg: the assembly is built from it; a fraction's own run: own assembly
            v = pd.to_numeric(x.groupby("sample_id")["value"].first(), errors="coerce")
            v.index = v.index.astype(str)
            out[lib] = v
    if table_path(release, "srna_qc"):
        s = read_table(release, "srna_qc")
        s = s[s["metric"] == "assembly_mapped_fraction"]
        for o, x in s.groupby("omic"):
            v = pd.to_numeric(x.groupby("sample_id")["value"].first(), errors="coerce")
            v.index = v.index.astype(str)
            out[str(o)] = v
    return out


def srna_profiles(release, min_libraries=0.5):
    """{srna_<fraction>: (rank, samples x taxa)} from srna_features (taxa of the rRNA reads, sRNA-IMP): species if
    at least min_libraries of the libraries have them, else genus"""
    out = {}
    if not table_path(release, "srna_features"):
        return out
    f = read_table(release, "srna_features")
    f = f[f["set"].isin(("species", "genus"))]
    f = f[~f["feature"].astype(str).str.match(HUMAN)]
    for o, x in f.groupby("omic"):
        n = x["sample_id"].nunique()
        rank = "species" if x[x["set"] == "species"]["sample_id"].nunique() >= min_libraries * n else "genus"
        y = x[x["set"] == rank]
        M = y.pivot_table(index="sample_id", columns="feature", values="reads", aggfunc="sum", fill_value=0)
        M.index = M.index.astype(str)
        tot = M.sum(axis=1)
        out[str(o)] = (rank, M[tot > 0].div(tot[tot > 0], axis=0))
    return out


def _robust_z(v):
    """robust z of the logit of shares (median, 1.4826 x MAD)"""
    x = np.clip(pd.to_numeric(v, errors="coerce").astype(float), 1e-4, 1 - 1e-4)
    lg = np.log(x / (1 - x))
    med = np.nanmedian(lg)
    mad = 1.4826 * np.nanmedian(np.abs(lg - med))
    return (lg - med) / mad if mad > 0 else pd.Series(np.nan, index=v.index)


LIB_COLS = ["library", "rank", "sample_id", "participant", "taxa", "shared_taxa", "own_z", "own_best", "other_z",
            "other_best", "other_participant", "margin", "category", "reason", "map_fraction", "map_median", "map_z",
            "map_low"]


def library_identity(release, participant=None, min_rel=1e-4, strong=-1.5, map_low_z=-3.5, min_shared=20,
                     map_min_drop=0.05):
    """Does each further library (extracellular mg / mt, sRNA-Int / sRNA-Ext) come from the person of its sample?
    Two signals per library:
      profile   the rarity-weighted shared-taxa score against every mg of the release, as for the mt (identity()):
                species for mg_ext / mt_ext, the taxa of the rRNA reads for sRNA (species, else genus; names must match
                the mg taxonomy: with fewer than min_shared taxa in common with the mg the library is not assessable)
      mapping   share of the library's reads mapped to the assembly of its sample (mt, the ext remap, sRNA-IMP):
                strains and contigs are personal, so a library of another person maps much worse; robust z of the
                logit within the library type, map_low at z <= map_low_z and at least map_min_drop below the
                median (a tight distribution, e.g. mt at 0.97, gives large z for small differences)
    -> one row per library and sample (mt: mapping only; its profile check is qc_identity)"""
    sp, gen = profiles(release, "species"), profiles(release, "genus")
    rows = []
    libs = [(o, "species", sp[o], sp.get("mg")) for o in sp if o not in ("mg", "mt") and not o.endswith("_remap")]
    for o, (rank, M) in srna_profiles(release).items():
        libs.append((o, rank, M, (sp if rank == "species" else gen).get("mg")))
    maps = mapping_fractions(release)
    for o, rank, M, G in libs:
        if G is None or M.empty:
            continue
        shared = (M.reindex(columns=G.columns.intersection(M.columns), fill_value=0) >= min_rel).sum(axis=1)
        t = identity(G, M, participant, None, 0, min_rel, strong)
        t.insert(0, "rank", rank)
        t.insert(0, "library", o)
        t["taxa"] = t["mt_species"]
        t["shared_taxa"] = t["sample_id"].map(shared).fillna(0).astype(int)
        few = t["shared_taxa"] < min_shared
        t.loc[few, "category"] = "not_assessable"
        t.loc[few, "reason"] = "fewer than %d taxa shared with the mg profiles (%s names)" % (min_shared, rank)
        if rank != "species":                 # genus profiles of rRNA reads: a check, never a strong check
            t.loc[t["category"] == "strong_check", "category"] = "check"
        rows.append(t)
    have = {(r, s) for t in rows for r, s in zip(t["library"], t["sample_id"])}
    extra = [{"library": o, "rank": "", "sample_id": s, "category": "", "reason": ""}
             for o, v in maps.items() for s in v.index if (o, s) not in have]
    out = pd.concat(rows + ([pd.DataFrame(extra)] if extra else []), ignore_index=True) if rows or extra else \
        pd.DataFrame(columns=LIB_COLS)
    out["map_fraction"], out["map_median"], out["map_z"], out["map_low"] = np.nan, np.nan, np.nan, False
    for o, v in maps.items():
        z = _robust_z(v.dropna())
        sel = out["library"] == o
        out.loc[sel, "map_fraction"] = out.loc[sel, "sample_id"].map(v).values
        out.loc[sel, "map_median"] = float(np.nanmedian(v)) if v.notna().any() else np.nan
        out.loc[sel, "map_z"] = out.loc[sel, "sample_id"].map(z).values
    drop = pd.to_numeric(out["map_median"], errors="coerce") - pd.to_numeric(out["map_fraction"], errors="coerce")
    out["map_low"] = (pd.to_numeric(out["map_z"], errors="coerce") <= map_low_z) & (drop >= map_min_drop)
    lowmsg = out["map_low"]
    out.loc[lowmsg, "reason"] = [("%s; " % r if r else "") + "reads map much worse to the own assembly (%.3f, median "
                                 "%.3f, z %.1f)" % (f, m, z) for r, f, m, z in
                                 zip(out.loc[lowmsg, "reason"].fillna(""), out.loc[lowmsg, "map_fraction"],
                                     out.loc[lowmsg, "map_median"], out.loc[lowmsg, "map_z"])]
    return out.reindex(columns=LIB_COLS).sort_values(["library", "sample_id"]).reset_index(drop=True)


# ---------------------------------------------------------------- contaminants

def kit_list(path=None):
    path = path or KIT_LIST
    t = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    return set(t.iloc[:, 0].str.strip())


def _kruskal(values, labels):
    """H, p, eta2 = (H - k + 1) / (n - k)"""
    from .cohort.stats import kruskal
    groups = [values[labels == lv] for lv in pd.unique(labels)]
    groups = [g for g in groups if len(g) >= 3]
    k, n = len(groups), sum(len(g) for g in groups)
    if k < 2 or n <= k:
        return np.nan, np.nan, np.nan
    h, p = kruskal([list(g) for g in groups])
    return h, p, (h - k + 1) / (n - k) if np.isfinite(h) else np.nan


def contaminants(gen, meta, batch=None, conc=None, group=None, kit=None, habitat="gut", min_samples=5,
                 mt_min=1e-4, mg_min=1e-5, mg_share=0.10, detect=1e-4, prevalence=0.05, batch_q=0.01,
                 batch_eta=0.10, input_rho=-0.3, input_q=0.05, lineage=None, exempt=(), resident=1e-3,
                 resident_n=2, batch_v=None, confounded=0.5):
    """gen: {omic: samples x genus rel. abundance}; meta: samples table (index sample_id); batch / conc:
    {omic: metadata column}; lineage: {genus: (domain, kingdom)}; batch_v: {batch column: Cramer's V with the
    group}: a batch column with V >= confounded cannot separate batch from biology, so batch alone makes no suspect
    there (the batch columns stay in the table; with the kit list it is still a contaminant). With a lineage for
    some genera, a genus without one is never a strong rna_no_dna contaminant (could be a eukaryote): suspect.
    -> DataFrame: omic, genus, rules and status (every genus tested)"""
    batch, conc, lineage, exempt = batch or {}, conc or {}, lineage or {}, set(exempt or ())
    batch_v = batch_v or {}
    kit = (kit if kit is not None else kit_list()) - NATIVE.get(habitat, set())
    rows = []
    for o, M in gen.items():
        if o not in ("mg", "mt") or M.empty:
            continue
        prev = (M >= detect).mean(axis=0)
        cand = list(prev[prev >= prevalence].index)
        if o == "mt" and "mg" in gen:
            G = gen["mg"]
            both = M.index.intersection(G.index)
            for g in M.columns:
                d = both[(M.loc[both, g] >= mt_min).values]
                if len(d) >= min_samples and not str(g).lower().endswith("virus"):
                    sh = float((G.reindex(columns=[g], fill_value=0).loc[d, g] >= mg_min).mean())
                    if sh < mg_share and g not in cand:
                        cand.append(g)
        R = pd.DataFrame(index=pd.Index(cand, name="genus"))
        R["prevalence"] = prev.reindex(cand).values
        R["mean_rel"] = M.reindex(columns=cand).mean(axis=0).values
        # rna_no_dna
        R["mt_samples"], R["mg_share"], R["rna_no_dna"] = np.nan, np.nan, False
        if o == "mt" and "mg" in gen:
            G = gen["mg"]
            both = M.index.intersection(G.index)
            for g in cand:
                d = both[(M.loc[both, g] >= mt_min).values]
                R.loc[g, "mt_samples"] = len(d)
                if len(d):
                    sh = float((G.reindex(columns=[g], fill_value=0).loc[d, g] >= mg_min).mean())
                    R.loc[g, "mg_share"] = sh
                    R.loc[g, "rna_no_dna"] = bool(len(d) >= min_samples and sh < mg_share
                                                  and not str(g).lower().endswith("virus"))
        # batch dependence, within each group
        R["batch_q"], R["batch_eta2"], R["batch"] = np.nan, np.nan, False
        bc = batch.get(o)
        if bc and bc in meta.columns:
            s = M.index.intersection(meta.index[meta[bc].notna()])
            strata = meta.loc[s, group] if group and group in meta.columns else pd.Series("all", index=s)
            best_q = pd.Series(np.nan, index=cand)
            best_e = pd.Series(np.nan, index=cand)
            for _, idx in strata.groupby(strata.astype(str)).groups.items():
                lab = meta.loc[idx, bc].astype(str).values
                if len(pd.unique(lab)) < 2:
                    continue
                res = [_kruskal(M.loc[idx, g].values, lab) for g in cand]
                q = _bh([r[1] for r in res])
                e = np.array([r[2] for r in res])
                hit = (q < batch_q) & (e >= batch_eta)
                for i, g in enumerate(cand):
                    if np.isfinite(q[i]) and (not np.isfinite(best_q[g]) or q[i] < best_q[g]):
                        best_q[g], best_e[g] = q[i], e[i]
                    if hit[i]:
                        R.loc[g, "batch"] = True
            R["batch_q"], R["batch_eta2"] = best_q.values, best_e.values
        # low input (decontam-like)
        R["input_rho"], R["input_q"], R["low_input"] = np.nan, np.nan, False
        cc = conc.get(o)
        if cc and cc in meta.columns:
            x = pd.to_numeric(meta[cc], errors="coerce")
            s = M.index.intersection(x.index[x.notna()])
            if len(s) >= 10:
                from .cohort.stats import spearman
                res = [spearman(list(M.loc[s, g].values), list(x[s].values)) for g in cand]
                rho = np.array([r[0] for r in res], float)
                q = _bh([r[1] for r in res])
                R["input_rho"], R["input_q"] = rho, q
                R["low_input"] = (rho <= input_rho) & (q < input_q)
        R["kit_list"] = [g in kit for g in R.index]
        R["domain"] = [lineage.get(g, ("", ""))[0] for g in R.index]
        R["kingdom"] = [lineage.get(g, ("", ""))[1] for g in R.index]
        G = gen.get("mg")
        R["mg_resident"] = [int((G[g] >= resident).sum()) if G is not None and g in G.columns else 0
                            for g in R.index]
        v = batch_v.get(bc) if bc else None
        conf = v is not None and v >= confounded
        data_rule = R["batch"] | R["low_input"]
        suspect_rule = (R["low_input"] | (R["batch"] & R["kit_list"])) if conf else data_rule
        unknown = pd.Series(bool(lineage), index=R.index) & (R["domain"] == "")
        euk = (R["domain"] == "Eukaryota") | unknown
        res = R["mg_resident"] >= resident_n
        strong_rna = R["rna_no_dna"] & ~euk & ~res if o == "mt" else False
        cont = (R["kit_list"] & data_rule) | strong_rna
        weak_rna = R["rna_no_dna"] & (euk | res) if o == "mt" else False
        R["status"] = np.where(cont, "contaminant", np.where(suspect_rule | weak_rna, "suspect", ""))
        nonmic = R["kingdom"].isin(NON_MICROBIAL_KINGDOMS)
        R.loc[nonmic, "status"] = "non_microbial"
        R.loc[[g in exempt for g in R.index], "status"] = "exempt"
        why = []
        for g, r in R.iterrows():
            w = [n for n in ("rna_no_dna", "batch", "low_input", "kit_list") if r[n]]
            if r["batch"] and conf:
                w[w.index("batch")] = "batch (confounded with the group, V %.2f: no flag alone)" % v
            if r["rna_no_dna"] and r["domain"] == "Eukaryota":
                w.append("eukaryote")
            elif r["rna_no_dna"] and lineage and not r["domain"]:
                w.append("lineage unknown")
            if r["rna_no_dna"] and r["mg_resident"] >= resident_n:
                w.append("gut resident (cross-talk?)")
            why.append(", ".join(w))
        R["rules"] = why
        R.insert(0, "omic", o)
        rows.append(R.reset_index())
    cols = ["omic", "genus", "domain", "kingdom", "prevalence", "mean_rel", "mt_samples", "mg_share", "mg_resident",
            "rna_no_dna", "batch_q", "batch_eta2", "batch", "input_rho", "input_q", "low_input", "kit_list",
            "rules", "status"]
    return pd.concat(rows, ignore_index=True).reindex(columns=cols) if rows else pd.DataFrame(columns=cols)


def contaminant_load(gen, rules):
    """share of each sample's genus profile in contaminant genera, per layer"""
    rows = []
    for o, M in gen.items():
        bad = list(rules.loc[(rules["omic"] == o) & (rules["status"] == "contaminant"), "genus"]) \
            if len(rules) else []
        bad = [g for g in bad if g in M.columns]
        for sid in M.index:
            v = M.loc[sid, bad] if bad else pd.Series(dtype=float)
            rows.append({"sample_id": sid, "omic": o, "share": float(v.sum()) if len(v) else 0.0,
                         "genera": int((v > 0).sum()) if len(v) else 0,
                         "top_genus": str(v.idxmax()) if len(v) and v.max() > 0 else ""})
    return pd.DataFrame(rows, columns=["sample_id", "omic", "share", "genera", "top_genus"])


def contaminant_taxa(release):
    """{omic: set(genus)} of the contaminant genera of a release (empty without the table)"""
    if not table_path(release, "qc_contaminant_rules"):
        return {}
    t = read_table(release, "qc_contaminant_rules")
    t = t[t["status"] == "contaminant"]
    return {str(o): set(x["genus"].astype(str)) for o, x in t.groupby("omic")}


# ---------------------------------------------------------------- balance and confounding

def sample_metrics(release, ident=None, load=None):
    """samples x QC metrics from the release (same names as the cohort report where they exist)"""
    from .cohort.data import HOST_REF, filter_shares
    qc = read_table(release, "qc")
    cols = {}
    if not qc.empty:
        qc = qc.copy()
        qc["sample_id"] = qc["sample_id"].astype(str)
        for o in ("mg", "mt"):
            x = qc[qc["omic"] == o]
            cols["%s_pairs_log10" % o] = np.log10(pd.to_numeric(
                x[x["metric"] == "trimmed:pairs"].groupby("sample_id")["value"].first(), errors="coerce")
                .where(lambda v: v > 0))
            cols["%s_mapped_fraction" % o] = pd.to_numeric(
                x[x["metric"] == "mapped_fraction"].groupby("sample_id")["value"].first(), errors="coerce")
            host, rrna = {}, {}
            imp = x[x["metric"].astype(str).str.startswith("imp:")]
            for sid, y in imp.groupby("sample_id"):
                f = filter_shares(dict(zip(y["metric"], pd.to_numeric(y["value"], errors="coerce"))), o)
                if f:
                    host[sid] = sum(sh for ref, sh in f["steps"] if HOST_REF.search(ref))
                    if o == "mt":
                        rrna[sid] = sum(sh for ref, sh in f["steps"] if ref == "rrna")
            if host:
                cols["%s_host_fraction" % o] = pd.Series(host)
            if rrna:
                cols["mt_rrna_fraction"] = pd.Series(rrna)
    if table_path(release, "bins"):
        b = read_table(release, "bins")
        if len(b) and "quality" in b.columns:
            b["sample_id"] = b["sample_id"].astype(str)
            cols["hq_mags"] = b[b["quality"] == "high"].groupby("sample_id").size()
            cols["hq_mags"] = cols["hq_mags"].reindex(b["sample_id"].unique(), fill_value=0)
    if load is not None and len(load):
        for o, x in load.groupby("omic"):
            cols["%s_contaminant_share" % o] = x.set_index("sample_id")["share"]
    if ident is not None and len(ident):
        cols["mt_identity_margin"] = pd.to_numeric(ident.set_index("sample_id")["margin"], errors="coerce") \
            .replace([np.inf, -np.inf], np.nan)
    cols = {k: v for k, v in cols.items() if v is not None and v.notna().any()}
    return pd.DataFrame(cols)


def balance(metrics, meta, group, participant=None):
    from .cohort.stats import kruskal, mannwhitney
    if not group or group not in meta.columns or metrics.empty:
        return pd.DataFrame(columns=["metric", "unit", "groups", "n", "medians", "test", "p", "q"])
    g = meta[group].dropna().astype(str)
    rows = []
    for m in metrics.columns:
        v = metrics[m].dropna()
        idx = v.index.intersection(g.index)
        d = pd.DataFrame({"v": v[idx], "g": g[idx]})
        unit = "sample"
        if participant and participant in meta.columns:
            d["p"] = meta.loc[idx, participant].astype(str)
            one = d.groupby("p")["g"].nunique()
            if (one <= 1).all():
                d = d.groupby("p").agg(v=("v", "median"), g=("g", "first"))
                unit = "participant"
        lv = sorted(d["g"].unique())
        if len(lv) < 2:
            continue
        parts = [d.loc[d["g"] == x, "v"].values for x in lv]
        if len(lv) == 2:
            _, p = mannwhitney(list(parts[0]), list(parts[1]))
            test = "Mann-Whitney"
        else:
            _, p = kruskal([list(x) for x in parts])
            test = "Kruskal-Wallis"
        rows.append({"metric": m, "unit": unit, "groups": " | ".join(lv),
                     "n": " | ".join(str(len(x)) for x in parts),
                     "medians": " | ".join("%.4g" % np.median(x) if len(x) else "" for x in parts),
                     "test": test, "p": p})
    out = pd.DataFrame(rows, columns=["metric", "unit", "groups", "n", "medians", "test", "p"])
    out["q"] = _bh(out["p"].values) if len(out) else []
    return out


def confounding(meta, group, columns, flag=0.5):
    from .cohort.stats import chi2_test
    rows = []
    if not group or group not in meta.columns:
        return pd.DataFrame(columns=["batch", "levels", "n", "cramers_v", "p", "flag"])
    for c in columns:
        if not c or c not in meta.columns or c == group:
            continue
        d = meta[[group, c]].dropna().astype(str)
        tab = pd.crosstab(d[group], d[c])
        if tab.shape[0] < 2 or tab.shape[1] < 2:
            continue
        n = tab.values.sum()
        e = np.outer(tab.sum(axis=1), tab.sum(axis=0)) / n
        x2 = float(((tab.values - e) ** 2 / np.where(e > 0, e, 1)).sum())
        v = math.sqrt(x2 / (n * (min(tab.shape) - 1)))
        rows.append({"batch": c, "levels": tab.shape[1], "n": int(n), "cramers_v": v,
                     "p": chi2_test(tab.values), "flag": bool(v >= flag)})
    return pd.DataFrame(rows, columns=["batch", "levels", "n", "cramers_v", "p", "flag"])


# ---------------------------------------------------------------- sourmash confirmation of the identity check

def preprocessed_reads(imp_dir, omic):
    """R1 of the preprocessed reads of an IMP3 sample folder (None if absent)"""
    from .readers.imp3 import find
    if not imp_dir or not os.path.isdir(str(imp_dir)):
        return None
    return find(str(imp_dir), "Preprocessing/%s.r1.preprocessed.fq.gz" % omic, "Preprocessing/%s.r1.preprocessed.fq" % omic)


def sourmash_available():
    import shutil
    try:
        import sourmash  # noqa: F401
    except ImportError:
        return False
    return shutil.which("sourmash") is not None


def sketch(fq, sig, k=31, scaled=1000):
    """sourmash sketch of one FASTQ (kept and reused while newer than the FASTQ)"""
    import subprocess
    if os.path.exists(sig) and os.path.getmtime(sig) >= os.path.getmtime(fq):
        return sig
    tmp = sig + ".tmp"
    r = subprocess.run(["sourmash", "sketch", "dna", "-p", "k=%d,scaled=%d" % (k, scaled), "-o", tmp,
                        "--name", os.path.basename(sig)[:-4], fq], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                       text=True)
    if r.returncode != 0 or not os.path.exists(tmp):
        raise RuntimeError("sourmash sketch %s failed: %s" % (fq, (r.stderr or "")[-300:]))
    os.replace(tmp, sig)
    return sig


_SIGS = {}


def containment(sig_a, sig_b, k=31):
    """share of the k-mers of a (mt) found in b (mg)"""
    import sourmash
    for p in (sig_a, sig_b):
        if p not in _SIGS:
            _SIGS[p] = sourmash.load_one_signature(p, ksize=k).minhash
    return float(_SIGS[sig_a].contained_by(_SIGS[sig_b]))


def confirm_identity(ident, imp_dirs, outdir, k=31, scaled=1000, threads=4, controls=5, ratio=2.0, shift=0.5,
                     sketch_fn=None, contain_fn=None, log=None):
    """add sm_own, sm_other, sm_verdict to the flagged rows of qc_identity; -> (table, summary dict)"""
    from concurrent.futures import ThreadPoolExecutor
    sketch_fn = sketch_fn or sketch
    contain_fn = contain_fn or containment
    log = log or (lambda m: None)
    t = ident.copy()
    for c in ("sm_own", "sm_other"):
        t[c] = np.nan
    t["sm_verdict"] = ""
    flagged = t[t["category"].isin(["check", "strong_check"])]
    summary = {"flagged": int(len(flagged)), "k": k, "scaled": scaled}
    if flagged.empty:
        return t, summary
    ok = t[t["category"] == "own_sample"]["sample_id"].astype(str).tolist()
    ctrl = ok[:max(0, int(controls))]
    need = set()
    for _, r in flagged.iterrows():
        need |= {(str(r["sample_id"]), "mt"), (str(r["sample_id"]), "mg"), (str(r["other_best"]), "mg")}
    for c in ctrl:
        need |= {(c, "mt"), (c, "mg")}
    os.makedirs(outdir, exist_ok=True)
    jobs = {}
    for sid, o in sorted(need):
        fq = preprocessed_reads(imp_dirs.get(sid), o)
        if fq:
            jobs[(sid, o)] = (fq, os.path.join(outdir, "%s.%s.k%d.s%d.sig" % (sid, o, k, scaled)))
    log("sourmash: sketching %d read files (%d flagged mt libraries, %d controls) in %s"
        % (len(jobs), len(flagged), len(ctrl), outdir))
    sigs = {}
    with ThreadPoolExecutor(max(1, int(threads))) as ex:
        fut = {key: ex.submit(sketch_fn, fq, sig, k, scaled) for key, (fq, sig) in jobs.items()}
        for key, f in fut.items():
            try:
                sigs[key] = f.result()
            except Exception as e:                      # one broken file must not stop the others
                log("sourmash: %s %s: %s" % (key[0], key[1], e))
    own_c = [contain_fn(sigs[(c, "mt")], sigs[(c, "mg")]) for c in ctrl if (c, "mt") in sigs and (c, "mg") in sigs]
    cross = [contain_fn(sigs[(a, "mt")], sigs[(b, "mg")]) for a, b in zip(ctrl, ctrl[1:] + ctrl[:1])
             if a != b and (a, "mt") in sigs and (b, "mg") in sigs]
    gap = float(np.median(own_c) - np.median(cross)) if own_c and cross else np.nan
    t["sm_shift"] = np.nan
    for i, r in flagged.iterrows():
        sid, other = str(r["sample_id"]), str(r["other_best"])
        a, own, oth = sigs.get((sid, "mt")), sigs.get((sid, "mg")), sigs.get((other, "mg"))
        if not (a and own and oth):
            t.loc[i, "sm_verdict"] = "no_reads"
            continue
        so, sx = contain_fn(a, own), contain_fn(a, oth)
        t.loc[i, ["sm_own", "sm_other"]] = [so, sx]
        if np.isfinite(gap) and gap > 0:
            # calibrated on the controls: (other - own) in units of the typical own - cross-person gap
            sh = (sx - so) / gap
            t.loc[i, "sm_shift"] = sh
            v = "confirmed" if sh >= shift else "not_confirmed" if sh <= 0 else "unclear"
        else:
            v = "confirmed" if sx > 0 and sx >= ratio * so else "not_confirmed" if so >= sx else "unclear"
        t.loc[i, "sm_verdict"] = v
    summary.update({"controls": ctrl, "control_own_median": float(np.median(own_c)) if own_c else None,
                    "control_cross_median": float(np.median(cross)) if cross else None,
                    "verdicts": t.loc[flagged.index, "sm_verdict"].value_counts().to_dict()})
    return t, summary
