"""imp-explorer qc: QC status of every sample in every layer of a release (table sample_qc).

One row per sample and layer: status PASS, WARN, FAIL or missing, the reasons and where the flag comes from. Layers are
the omics of the release: mg, mt (IMP3), fractions added with 'imp-explorer fraction' (mg_ext, mt_ext_remap, ...),
the sRNA-IMP fractions (e.g. srna_int, srna_ext), the protein fractions
(mp_<fraction>) and the metabolomics assays (metab.<assay>). Sources, in this order:

  auto     rules on the release itself: no data in a layer -> missing; mg / mt read pairs after trimming below
           --min-mg-pairs / --min-mt-pairs -> FAIL; outliers flagged by 'imp-explorer cohort' (cohort_qc) -> WARN
  identity the MG-MT identity check (qcchecks): mt of another person likely -> WARN (check), FAIL (strong check)
  identity further libraries (mg_ext, mt_ext, srna_*): profile check as for the mt (genus profiles: WARN only),
           and reads mapping much worse to the own assembly -> WARN
  srna     the QC verdict of sRNA-IMP per library (PASS / WARN / FAIL, with its rules)
  manual   --flags FILE: sample_id, layer, status, reason (TSV/CSV). layer '*' = every layer of that sample, sample_id
           '*' = every sample in that layer (e.g. '*  mt_ext_remap  FAIL  not usable'); a manual
           row replaces the automatic status of that sample and layer (e.g. the exclusions of a paper, or PASS to
           clear an automatic flag)

All samples stay in the release. The app marks the flagged samples and has a switch to leave them out (all samples /
without FAIL / PASS only), per layer.

Study checks (qcchecks, on by default; --no-checks skips them): MG-MT identity (qc_identity), contaminant genera
found from the data (qc_contaminant_rules, qc_contaminant_load), QC metrics compared between groups (qc_balance) and
group against batch (qc_confounding). Rules: impexplorer/qcchecks.py and docs/sample-qc.md.

  imp-explorer qc --data release_v0.4 [--flags paper_exclusions.tsv] [--list-layers]
  imp-explorer qc --data release_v0.4 --group-col cohort --participant subject --batch mt=mt_plate,mg=mg_flowcell \
      --habitat gut
"""
import argparse
import json
import os
import sys

import pandas as pd

from .release import read_manifest, read_table, table_path, write_table

LEVELS = ("PASS", "WARN", "FAIL", "missing")
RANK = {"PASS": 0, "WARN": 1, "FAIL": 2, "missing": 3}


def say(msg):
    sys.stderr.write("[qc] %s\n" % msg)


def _have(release, name):
    return table_path(release, name) is not None


def layer_samples(release):
    """{layer: set(sample_id with data)} from the release tables"""
    out = {}
    smp = read_table(release, "samples")
    smp["sample_id"] = smp["sample_id"].astype(str)
    qc = read_table(release, "qc")
    for o in ("mg", "mt"):
        col = "has_" + o
        have = set(smp.loc[smp[col].astype(str).str.lower().isin(("true", "1", "yes")), "sample_id"]) \
            if col in smp.columns else set()
        if not have and not qc.empty:
            have = set(qc.loc[qc["omic"] == o, "sample_id"].astype(str))
        if have or col in smp.columns:
            out[o] = have
    for col in [c for c in smp.columns if str(c).startswith("has_") and c not in ("has_mg", "has_mt")]:
        o = str(col)[4:]                          # fractions added with 'imp-explorer fraction' (mg_ext, ...)
        out[o] = set(smp.loc[smp[col].astype(str).str.lower().isin(("true", "1", "yes")), "sample_id"])
    if _have(release, "srna_samples"):
        s = read_table(release, "srna_samples")
        for o, x in s.groupby("omic"):
            out[str(o)] = set(x["sample_id"].astype(str))
    if _have(release, "prot_samples"):
        p = read_table(release, "prot_samples")
        for o, x in p.groupby("omic"):
            out[str(o)] = set(x["sample_id"].astype(str))
    if _have(release, "metab_values"):
        v = read_table(release, "metab_values")
        v = v.dropna(subset=["value"]) if "value" in v.columns else v
        for a, x in v.groupby("assay"):
            out["metab.%s" % a] = set(x["sample_id"].astype(str))
    return out


def read_flags(path):
    """TSV / CSV; lines without a tab (tabs turned into spaces when pasted into a terminal) are split at runs of
    white space into sample_id, layer, status and the rest as reason; blank lines are skipped"""
    if path.endswith(".csv"):
        f = pd.read_csv(path, dtype=str, comment="#").fillna("")
    else:
        rows = []
        for ln in open(path, encoding="utf-8", errors="replace"):
            ln = ln.rstrip("\r\n")
            if not ln.strip() or ln.lstrip().startswith("#"):
                continue
            x = ln.split("\t") if "\t" in ln else ln.split(None, 3)
            rows.append((x + [""] * 4)[:4] if len(x) <= 4 else x[:3] + [" ".join(x[3:])])
        if not rows:
            sys.exit("qc: %s is empty" % path)
        f = pd.DataFrame(rows[1:], columns=[str(c) for c in rows[0]]).fillna("")
        f = f.loc[:, [c for c in f.columns if c]]
    f.columns = [c.strip().lower() for c in f.columns]
    miss = [c for c in ("sample_id", "layer", "status") if c not in f.columns]
    if miss:
        sys.exit("qc: %s lacks the columns %s (need sample_id, layer, status[, reason])" % (path, ", ".join(miss)))
    if "reason" not in f.columns:
        f["reason"] = ""
    f["status"] = [x.upper() if x.upper() in ("PASS", "WARN", "FAIL") else x.lower() for x in f["status"].str.strip()]
    for c in ("sample_id", "layer", "reason"):
        f[c] = f[c].str.strip()
    bad = f[~f["status"].isin(LEVELS)]
    if len(bad):
        sys.exit("qc: unknown status in %s (use %s), lines:\n%s" % (path, " / ".join(LEVELS), "\n".join(
            "  %s | %s | %r" % (r["sample_id"], r["layer"], r["status"]) for _, r in bad.head(10).iterrows())))
    return f


def _manual(cells, sid, layer, r):
    """a manual flag replaces the automatic status of a sample and layer (no data stays missing)"""
    c = cells.setdefault((sid, layer), ["PASS", [], []])
    if c[0] == "missing" and r["status"] != "missing":
        return
    c[0] = r["status"]
    c[1] = [x for x in [r["reason"] or "manual %s" % r["status"]] + c[1] if x]
    c[2] = ["manual"] + [x for x in c[2] if x != "manual"]


def build(release, flags=None, min_mg_pairs=1e6, min_mt_pairs=1e6, identity=None, lib_identity=None):
    """DataFrame sample_qc (sample_id, layer, status, reasons, source) and a list of notes"""
    notes = []
    smp = read_table(release, "samples")
    ids = list(smp["sample_id"].astype(str))
    have = layer_samples(release)
    cells = {}                                  # (sid, layer) -> [status, [reasons], [sources]]

    def put(sid, layer, status, reason, source):
        c = cells.setdefault((sid, layer), ["PASS", [], []])
        if RANK[status] > RANK[c[0]]:
            c[0] = status
        if reason:
            c[1].append(reason)
        if source not in c[2] and (reason or status != "PASS"):
            c[2].append(source)

    extra = set()
    for layer, got in have.items():
        extra |= got - set(ids)
        for sid in ids:
            put(sid, layer, "PASS" if sid in got else "missing", "" if sid in got else "no data", "auto")
    if extra:
        notes.append("%d samples have layer data but are not in the release samples (left out): %s"
                     % (len(extra), ", ".join(sorted(extra)[:8])))
    # mg / mt read pairs after trimming
    qc = read_table(release, "qc")
    if not qc.empty:
        for o, lim in (("mg", min_mg_pairs), ("mt", min_mt_pairs)):
            v = qc[(qc["omic"] == o) & (qc["metric"] == "trimmed:pairs")].groupby("sample_id")["value"].first()
            for sid, x in v.items():
                sid = str(sid)
                if o in have and sid in have[o] and pd.notna(x) and float(x) < lim:
                    put(sid, o, "FAIL", "%s read pairs %.2g < %.2g" % (o, float(x), lim), "auto")
    # outliers from the cohort analysis (cohort_qc: one row per sample, reasons as text)
    if _have(release, "cohort_qc"):
        c = read_table(release, "cohort_qc")
        for _, r in c.iterrows():
            for part in str(r.get("reasons", "") or "").split("; "):
                for o in ("mg", "mt"):
                    if part.startswith("outlier %s_" % o) and o in have and str(r["sample_id"]) in have[o]:
                        put(str(r["sample_id"]), o, "WARN", part, "auto")
    # MG-MT identity check (qcchecks.identity): the mt library may belong to another person
    if identity is not None and len(identity) and "mt" in have:
        for _, r in identity.iterrows():
            sid = str(r["sample_id"])
            if sid in have["mt"] and r["category"] in ("check", "strong_check"):
                v = str(r.get("sm_verdict", "") or "")
                v = "" if v == "nan" else v
                lv = "FAIL" if r["category"] == "strong_check" and v != "not_confirmed" else "WARN"
                why = "MG-MT identity %s: %s" % (r["category"].replace("_", " "), r["reason"])
                if v in ("confirmed", "not_confirmed", "unclear"):
                    why += "; reads (sourmash): %s, mt k-mers in own mg %.3f, in %s's mg %.3f" % (
                        v.replace("_", " "), float(r["sm_own"]), r["other_best"], float(r["sm_other"]))
                elif v:
                    why += "; reads (sourmash): %s" % v.replace("_", " ")
                put(sid, "mt", lv, why, "identity")
    # identity of the further libraries (qcchecks.library_identity): profile against every mg, mapping to the own
    # assembly; species profiles: strong check -> FAIL, check -> WARN; much lower mapping -> WARN
    if lib_identity is not None and len(lib_identity):
        for _, r in lib_identity.iterrows():
            sid, o = str(r["sample_id"]), str(r["library"])
            layer = o if o in have else (o + "_remap" if o + "_remap" in have else None)
            if layer is None or sid not in have[layer]:
                continue
            cat = str(r.get("category", "") or "")
            if cat in ("check", "strong_check"):
                lv = "FAIL" if cat == "strong_check" else "WARN"
                put(sid, layer, lv, "identity (%s profile) %s: %s" % (r["rank"], cat.replace("_", " "), r["reason"]),
                    "identity")
            if bool(r.get("map_low")) and cat not in ("check", "strong_check"):
                put(sid, layer, "WARN", "identity: %s" % r["reason"], "identity")
    # sRNA-IMP verdicts
    if _have(release, "srna_samples"):
        s = read_table(release, "srna_samples")
        for _, r in s.iterrows():
            lv = str(r.get("qc", "") or "").strip().upper()
            if lv in ("WARN", "FAIL"):
                why = str(r.get("rules", "") or r.get("details", "") or "sRNA-IMP QC %s" % lv)
                put(str(r["sample_id"]), str(r["omic"]), lv, why if why != "nan" else "sRNA-IMP QC %s" % lv, "srna")
    # manual flags replace the automatic status
    if flags:
        f = read_flags(flags)
        unknown_s = sorted(set(f["sample_id"]) - set(ids) - {"*"})
        unknown_l = sorted(set(f["layer"]) - set(have) - {"*"})
        if unknown_s:
            notes.append("%d manual flags for samples not in the release (ignored): %s"
                         % (len(unknown_s), ", ".join(unknown_s[:8])))
        if unknown_l:
            notes.append("manual flags for unknown layers (ignored): %s; layers: %s"
                         % (", ".join(unknown_l), ", ".join(sorted(have))))
        f = pd.concat([f[f["sample_id"] == "*"], f[f["sample_id"] != "*"]])      # single samples override '*'
        for _, r in f.iterrows():
            sids = ids if r["sample_id"] == "*" else [r["sample_id"]]
            for sid in sids:
                if sid not in ids:
                    continue
                for layer in (sorted(have) if r["layer"] == "*" else [r["layer"]]):
                    if layer not in have:
                        continue
                    _manual(cells, sid, layer, r)
    rows = [{"sample_id": sid, "layer": layer, "status": c[0], "reasons": "; ".join(dict.fromkeys(c[1])),
             "source": ", ".join(c[2])} for (sid, layer), c in sorted(cells.items(), key=lambda kv: (kv[0][1], kv[0][0]))]
    return pd.DataFrame(rows, columns=["sample_id", "layer", "status", "reasons", "source"]), notes


def summary(t):
    if t.empty:
        return pd.DataFrame(columns=["layer"] + list(LEVELS))
    s = t.pivot_table(index="layer", columns="status", values="sample_id", aggfunc="count", fill_value=0)
    return s.reindex(columns=list(LEVELS), fill_value=0).reset_index()


def _pairs(text, what):
    """'mt=plate,mg=flowcell' -> {"mt": "plate", "mg": "flowcell"}"""
    out = {}
    for part in [x.strip() for x in (text or "").split(",") if x.strip()]:
        if "=" not in part:
            sys.exit("qc: %s expects layer=column pairs, got %r" % (what, part))
        k, v = part.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def run_checks(a):
    """identity, contaminants, balance, confounding -> (identity table or None, settings for the manifest)"""
    from . import qcchecks as C
    smp = read_table(a.data, "samples")
    meta = smp.set_index(smp["sample_id"].astype(str))
    batch, conc = _pairs(a.batch, "--batch"), _pairs(a.conc, "--conc")
    for col in [a.participant] + list(batch.values()) + list(conc.values()) + \
            [c.strip() for c in a.confound.split(",") if c.strip()]:
        if col and col not in meta.columns:
            say("warning: column %s not in the samples table (export --metadata); ignored" % col)
    group = a.group if a.group in meta.columns else ""
    if a.group and not group:
        say("warning: group column %s not in the samples table: no balance or confounding check" % a.group)
    part = a.participant if a.participant in meta.columns else ""
    pmap = {k: v for k, v in meta[part].items() if pd.notna(v)} if part else None
    dirs = C.imp_dirs(a.data, a.imp_root)
    reach = sum(os.path.isdir(d) for d in dirs.values())
    if dirs and not reach:
        say("warning: none of the %d IMP3 folders found (e.g. %s): give --imp-root, the folder the release was "
            "exported from (Kraken2 lineage and --sourmash need them)" % (len(dirs), next(iter(dirs.values()))))
    elif dirs and reach < len(dirs):
        say("warning: %d of %d IMP3 folders not found" % (len(dirs) - reach, len(dirs)))
    done = {"group": group, "participant": part, "batch": batch, "conc": conc, "habitat": a.habitat}
    ident = None
    sp = C.profiles(a.data, "species")
    if "mg" in sp and "mt" in sp:
        ident = C.identity(sp["mg"], sp["mt"], pmap, C.qc_value(a.data, "mt", "trimmed:pairs"),
                           a.identity_min_pairs, a.identity_min_rel, a.identity_strong)
        if a.sourmash:
            if not C.sourmash_available():
                say("warning: --sourmash: sourmash not found (micromamba install -c bioconda sourmash); skipped")
            else:
                smd = a.sourmash_dir
                if not smd:
                    old = os.path.join(a.data, "qc_sourmash")
                    smd = old if os.path.isdir(old) else os.path.abspath(a.data).rstrip(os.sep) + ".qc_sourmash"
                    if smd == old:
                        say("sourmash: sketches in %s (inside the release; move them to %s.qc_sourmash to keep "
                            "the release small)" % (old, os.path.abspath(a.data).rstrip(os.sep)))
                ident, sm = C.confirm_identity(ident, dirs, smd,
                                               a.sourmash_k, a.sourmash_scaled, a.threads, a.sourmash_controls,
                                               log=say)
                done["sourmash"] = sm
                for _, r in ident[ident["sm_verdict"] != ""].iterrows():
                    say("sourmash: %s -> %s: %s (mt k-mers in own mg %s, in %s's mg %s%s)" % (
                        r["sample_id"], r["other_best"], r["sm_verdict"],
                        "%.3f" % r["sm_own"] if pd.notna(r["sm_own"]) else "–", r["other_best"],
                        "%.3f" % r["sm_other"] if pd.notna(r["sm_other"]) else "–",
                        "; shift %.2f of the control gap" % r["sm_shift"] if pd.notna(r.get("sm_shift")) else ""))
                if sm.get("control_own_median") is not None:
                    say("sourmash controls (%d unflagged samples): own %.3f, other person %s (median containment)"
                        % (len(sm["controls"]), sm["control_own_median"],
                           "%.3f" % sm["control_cross_median"] if sm.get("control_cross_median") is not None
                           else "–"))
        write_table(ident, a.data, "qc_identity", a.format)
        n = ident["category"].value_counts()
        ok = int(n.get("own_sample", 0) + n.get("own_participant", 0))
        tested = int(len(ident) - n.get("not_assessable", 0))
        say("identity: own mg most similar for %d of %d assessable mt libraries (%s)"
            % (ok, tested, ", ".join("%s %d" % (c, n.get(c, 0)) for c in C.CATEGORIES)))
        done["identity"] = {c: int(n.get(c, 0)) for c in C.CATEGORIES}
    else:
        say("identity: needs species profiles of mg and mt; skipped")
    # the further libraries of a sample (extracellular mg / mt, sRNA-Int / sRNA-Ext): profile against every mg and
    # the share of reads mapped to the own assembly
    lib = C.library_identity(a.data, pmap, a.identity_min_rel, a.identity_strong)
    if len(lib):
        write_table(lib, a.data, "qc_identity_libraries", a.format)
        done["identity_libraries"] = {}
        for o, x in lib.groupby("library"):
            n = x["category"].value_counts()
            low = int(x["map_low"].fillna(False).astype(bool).sum())
            prof = int((x["category"].fillna("") != "").sum())
            ok = int(n.get("own_sample", 0) + n.get("own_participant", 0))
            done["identity_libraries"][o] = {**{c: int(n.get(c, 0)) for c in C.CATEGORIES}, "map_low": low}
            say("identity %s: %s%s" % (
                o, ("own mg most similar for %d of %d assessable (%s); " % (
                    ok, prof - int(n.get("not_assessable", 0)), x["rank"].dropna().iloc[0] if prof else "")
                    if prof else ""), "mapping to the own assembly much lower for %d of %d" % (
                    low, int(x["map_fraction"].notna().sum()))))
    a._lib_identity = lib
    load = None
    gen = C.profiles(a.data, "genus")
    if gen:
        kit = C.kit_list(a.kit_list) if a.kit_list else None
        tested = set().union(*[set(M.columns[(M >= 1e-4).sum(axis=0) >= 5]) for M in gen.values()])
        where = {}
        for M in gen.values():
            for g in tested & set(M.columns):
                where.setdefault(g, []).extend(x for x in M.index[M[g] >= 1e-4].astype(str) if x not in where.get(g, []))
        lin = C.lineage(a.data, sorted(tested), dirs=dirs, where=where)
        if lin:
            miss = sorted(tested - set(lin))
            say("lineage of %d genera from the Kraken2 reports (plants and animals left out of the contaminant "
                "rules)%s" % (len(lin), "; none found for %d: %s%s" % (len(miss), ", ".join(miss[:10]),
                                                                       " ..." if len(miss) > 10 else "")
                              if miss else ""))
        else:
            d0 = next((d for d in dirs.values() if os.path.isdir(d)), "")
            say("warning: no Kraken-style report with the lineage found in the IMP3 folders (e.g. %s/Analysis/"
                "taxonomy): plants, animals and eukaryotes are not recognised; use --exempt for them" % d0)
        exempt = [x.strip() for x in a.exempt.split(",") if x.strip()]
        bv = {}
        if group:
            cf = C.confounding(meta, group, list(batch.values()))
            bv = dict(zip(cf["batch"], cf["cramers_v"]))
            for c, v in bv.items():
                if v >= 0.5:
                    say("batch %s is confounded with %s (Cramer's V %.2f): batch alone makes no contaminant "
                        "suspect" % (c, group, v))
        rules = C.contaminants(gen, meta, batch=batch, conc=conc, group=group, kit=kit, habitat=a.habitat,
                               lineage=lin, exempt=exempt, batch_v=bv)
        write_table(rules, a.data, "qc_contaminant_rules", a.format)
        load = C.contaminant_load(gen, rules)
        write_table(load, a.data, "qc_contaminant_load", a.format)
        for o, x in rules.groupby("omic"):
            c = sorted(x.loc[x["status"] == "contaminant", "genus"])
            su = sorted(x.loc[x["status"] == "suspect", "genus"])
            nm = sorted(x.loc[x["status"] == "non_microbial", "genus"])
            ex = sorted(x.loc[x["status"] == "exempt", "genus"])
            say("contaminants %s: %s; suspects: %s%s" % (o, ", ".join(c) or "none", ", ".join(su) or "none",
                                                        "; not microbial (left out): %s" % ", ".join(nm[:12])
                                                        if nm else "") + ("; exempt: %s" % ", ".join(ex) if ex else ""))
            done.setdefault("contaminants", {})[o] = c
    metrics = C.sample_metrics(a.data, ident, load)
    if group:
        bal = C.balance(metrics, meta, group, part)
        write_table(bal, a.data, "qc_balance", a.format)
        for _, r in bal[bal["p"] < 0.05].iterrows():
            say("balance: %s differs between groups (%s, p = %.3g; medians %s)"
                % (r["metric"], r["test"], r["p"], r["medians"]))
        cols = list(dict.fromkeys(list(batch.values()) + [c.strip() for c in a.confound.split(",") if c.strip()]))
        conf = C.confounding(meta, group, cols)
        write_table(conf, a.data, "qc_confounding", a.format)
        for _, r in conf[conf["flag"]].iterrows():
            say("warning: %s is confounded with %s (Cramer's V %.2f): group and batch effects cannot be separated"
                % (r["batch"], group, r["cramers_v"]))
    return ident, done


def main(argv=None):
    ap = argparse.ArgumentParser(prog="imp-explorer qc", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="release directory")
    ap.add_argument("--flags", help="manual flags: sample_id, layer, status (PASS/WARN/FAIL/missing), reason")
    ap.add_argument("--min-mg-pairs", type=float, default=1e6, help="mg read pairs after trimming  [1e6]")
    ap.add_argument("--min-mt-pairs", type=float, default=1e6, help="mt read pairs after trimming  [1e6]")
    ap.add_argument("--list-layers", action="store_true", help="only print the layers of the release and stop")
    g = ap.add_argument_group("study checks (qcchecks)")
    g.add_argument("--no-checks", action="store_true", help="skip identity, contaminant, balance and batch checks")
    g.add_argument("--group-col", dest="group", default="group",
                   help="group column for the balance and batch checks (as in imp-explorer cohort)  [group]")
    g.add_argument("--participant", default="", help="participant column: repeated samples of one person (identity "
                   "check across visits; balance on one median per participant)")
    g.add_argument("--batch", default="", help="library batch column per layer, e.g. 'mt=mt_plate,mg=mg_flowcell' "
                   "(contaminant rule 'batch' and the confounding check)")
    g.add_argument("--confound", default="", help="more columns to check against the group, comma-separated "
                   "(e.g. extraction_date,sequencing_run)")
    g.add_argument("--conc", default="", help="extract concentration per layer, e.g. 'mg=dna_ng_ul,mt=rna_ng_ul' "
                   "(contaminant rule 'low_input')")
    g.add_argument("--habitat", default="gut", choices=("gut", "oral", "none"),
                   help="genera of the kit list native to the habitat are not kit contaminants  [gut]")
    g.add_argument("--exempt", default="", help="genera never called contaminants, comma-separated "
                   "(e.g. dietary or known residents)")
    g.add_argument("--kit-list", default="", help="TSV, first column genus: replaces the Salter et al. 2014 list")
    g.add_argument("--identity-min-pairs", type=float, default=5e6,
                   help="identity check: mt libraries below this many trimmed read pairs are not assessed  [5e6]")
    g.add_argument("--identity-min-rel", type=float, default=1e-4,
                   help="identity check: a species counts as present from this relative abundance  [1e-4]")
    g.add_argument("--imp-root", default="", help="base of relative imp_dir paths (the --imp-root of export) for the "
                   "Kraken2 reports and --sourmash  [recorded by export, else the release's parent folder]")
    g.add_argument("--sourmash", action="store_true", help="confirm the flagged mt libraries with k-mer sketches of "
                   "the preprocessed reads (needs sourmash and the IMP3 sample folders)")
    g.add_argument("--sourmash-dir", default="", help="folder for the sketches (reused)  [<release>.qc_sourmash next to the release; an existing "
                   "<release>/qc_sourmash is still used]")
    g.add_argument("--sourmash-k", type=int, default=31, help="k-mer size  [31]")
    g.add_argument("--sourmash-scaled", type=int, default=1000, help="sketch scaled  [1000]")
    g.add_argument("--sourmash-controls", type=int, default=5, help="unflagged samples sketched for comparison  [5]")
    g.add_argument("--threads", type=int, default=4, help="parallel sketches  [4]")
    g.add_argument("--identity-strong", type=float, default=-1.5,
                   help="identity check: margin at or below which a check is strong (FAIL)  [-1.5]")
    ap.add_argument("--format", default="auto", choices=("auto", "parquet", "tsv"))
    a = ap.parse_args(argv)
    if not os.path.isdir(a.data):
        sys.exit("qc: release directory %s not found" % a.data)
    if a.list_layers:
        for layer, got in sorted(layer_samples(a.data).items()):
            print("%s\t%d samples" % (layer, len(got)))
        return 0
    ident, checks = None, {}
    if not a.no_checks:
        ident, checks = run_checks(a)
    t, notes = build(a.data, a.flags, a.min_mg_pairs, a.min_mt_pairs, identity=ident,
                     lib_identity=getattr(a, "_lib_identity", None))
    for n in notes:
        say("warning: " + n)
    write_table(t, a.data, "sample_qc", a.format)
    s = summary(t)
    say("sample_qc: %d samples x %d layers" % (t["sample_id"].nunique(), t["layer"].nunique()))
    for _, r in s.iterrows():
        say("  %-24s %s" % (r["layer"], "  ".join("%s %d" % (lv, r[lv]) for lv in LEVELS)))
    m = read_manifest(a.data)
    m["sample_qc"] = {"flags": os.path.abspath(a.flags) if a.flags else "", "min_mg_pairs": a.min_mg_pairs,
                      "min_mt_pairs": a.min_mt_pairs, "checks": checks,
                      "counts": {r["layer"]: {lv: int(r[lv]) for lv in LEVELS} for _, r in s.iterrows()}}
    with open(os.path.join(a.data, "manifest.json"), "w") as fh:
        json.dump(m, fh, indent=2, default=str)
    return 0
