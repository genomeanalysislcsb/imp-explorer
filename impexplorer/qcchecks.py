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

contaminants  Contaminant genera without blanks, from the data, per layer (mg, mt):
              rna_no_dna   (mt) genus >= 1e-4 in the mt of a sample, while the mg of the same samples has it
                           (>= 1e-5) in fewer than 10 % of them (>= 5 such samples); genera named *virus exempt
              batch        abundance depends on the library batch of the layer (--batch, e.g. mt=plate,mg=flowcell)
                           within each group: Kruskal-Wallis BH q < 0.01 and effect size eta2 >= 0.10
              kit_list     genus on the list of reagent contaminants of Salter et al. 2014 (BMC Biology 12:87;
                           --kit-list replaces it), minus the genera native to the habitat (--habitat)
              low_input    share rises as the DNA / RNA concentration of the extract falls (--conc, decontam-like):
                           Spearman rho <= -0.3 and BH q < 0.05
              contaminant: mt  rna_no_dna on its own, or kit_list + one data rule (batch / low_input)
                           mg  kit_list + one data rule
              suspect:     a data rule without the kit list (kept; for a sensitivity analysis)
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
                 batch_eta=0.10, input_rho=-0.3, input_q=0.05):
    """gen: {omic: samples x genus rel. abundance}; meta: samples table (index sample_id); batch / conc:
    {omic: metadata column}. -> DataFrame: omic, genus, rules and status (every genus tested)"""
    batch, conc = batch or {}, conc or {}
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
        data_rule = R["batch"] | R["low_input"]
        cont = (R["kit_list"] & data_rule) | (R["rna_no_dna"] if o == "mt" else False)
        R["status"] = np.where(cont, "contaminant", np.where(data_rule, "suspect", ""))
        R["rules"] = [", ".join(n for n in ("rna_no_dna", "batch", "low_input", "kit_list") if r[n])
                      for _, r in R.iterrows()]
        R.insert(0, "omic", o)
        rows.append(R.reset_index())
    cols = ["omic", "genus", "prevalence", "mean_rel", "mt_samples", "mg_share", "rna_no_dna", "batch_q",
            "batch_eta2", "batch", "input_rho", "input_q", "low_input", "kit_list", "rules", "status"]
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
