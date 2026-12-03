"""QC: any QC metric by group, two metrics against each other (outliers, depth effects) and, after 'imp-explorer qc',
the study checks: MG-MT identity, contaminant genera and their load, QC balance between groups, group vs batch."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from dash import Input, Output, html

from ..ui import GLOBAL, Page, card, control, dd, graph, style, empty_fig
from ._common import box_by_group, grid, selection

CURATED = [("mg", "raw:pairs", "mg read pairs (raw)"), ("mg", "trimmed:pairs", "mg read pairs (trimmed)"),
           ("mt", "raw:pairs", "mt read pairs (raw)"), ("mt", "trimmed:pairs", "mt read pairs (trimmed)"),
           ("mg", "trimmed:q30_pct", "mg Q30 % (trimmed R1)"), ("mt", "trimmed:q30_pct", "mt Q30 % (trimmed R1)"),
           ("mg", "mapped_fraction", "mg reads mapped to the assembly"),
           ("mt", "mapped_fraction", "mt reads mapped to the assembly"),
           ("mg", "nonpareil_diversity", "Nonpareil diversity (mg)"),
           ("mgmt", "contigs", "assembly: contigs"), ("mgmt", "n50", "assembly: N50"),
           ("mgmt", "assembly_bp", "assembly: total length"), ("mgmt", "imp:total_bins", "bins (IMP3 summary)")]


def metric_options(data):
    have = data.q("SELECT DISTINCT omic, metric FROM qc")
    hs = set(zip(have["omic"], have["metric"]))
    opts = [{"label": lab, "value": "%s|%s" % (o, m)} for o, m, lab in CURATED if (o, m) in hs]
    cur = {o["value"] for o in opts}
    for o, m in sorted(hs):
        v = "%s|%s" % (o, m)
        if v not in cur:
            opts.append({"label": "%s · %s" % (o, m), "value": v})
    return opts


def values(data, key, samples):
    o, m = key.split("|", 1)
    d = data.q("SELECT sample_id, value FROM qc WHERE omic = ? AND metric = ?", [o, m])
    d = d[d["sample_id"].isin(samples["sample_id"])]
    return d.set_index("sample_id")["value"]


def label(opts, key):
    return next((o["label"] for o in opts if o["value"] == key), key)


def layout(data):
    opts = metric_options(data)
    v0 = opts[0]["value"] if opts else None
    return html.Div([
        html.H2("Quality control"),
        html.P("Sequencing depth, read quality, mapping to the sample's own assembly, diversity and assembly "
               "statistics. Curated metrics come first; every IMP3 summary statistic is in the list too.",
               className="lead"),
        html.Div([
            card("Metric by group", html.Div([control("metric", dd("qc-metric", opts, v0)),
                                               control("scale", dd("qc-log", ["linear", "log"], "linear"))],
                                              className="controls"), graph("qc-box")),
            card("Metric vs metric", html.Div([control("x", dd("qc-x", opts, v0)),
                                               control("y", dd("qc-y", opts, opts[6]["value"] if len(opts) > 6 else v0))],
                                              className="controls"), graph("qc-xy"),
                 note="one point per sample; hover for the id"),
        ], className="grid g2"),
    ] + checks_layout(data))


IDENTITY_COLORS = {"own_sample": "#4c78a8", "own_participant": "#72b7b2", "check": "#f58518",
                   "strong_check": "#e45756", "not_assessable": "#bab0ac"}


def identity_fig(t):
    t = t[t["category"] != "not_assessable"]
    if t.empty:
        return empty_fig("no assessable mt library")
    fig = go.Figure()
    for cat, col in IDENTITY_COLORS.items():
        x = t[t["category"] == cat]
        if len(x):
            fig.add_trace(go.Scatter(x=x["own_z"], y=x["other_z"], mode="markers", name="%s (%d)" % (cat, len(x)),
                                     text=x["sample_id"].astype(str), customdata=x["other_best"].astype(str),
                                     marker=dict(size=8, color=col, opacity=0.85, line=dict(width=0.5, color="#fff")),
                                     hovertemplate="%{text}<br>own %{x:.2f}<br>best other %{y:.2f} "
                                                   "(%{customdata})<extra></extra>"))
    lo = float(np.nanmin([t["own_z"].min(), t["other_z"].min()]))
    hi = float(np.nanmax([t["own_z"].max(), t["other_z"].max()]))
    fig.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", line=dict(color="#888", dash="dash", width=1),
                             showlegend=False, hoverinfo="skip"))
    fig.update_xaxes(title="similarity to the own mg (z)")
    fig.update_yaxes(title="similarity to the best other person's mg (z)")
    return style(fig, 420)


def checks_layout(data):
    """cards of the study checks of 'imp-explorer qc' (only the tables present)"""
    out = []
    if data.has("qc_identity"):
        t = data.q("SELECT * FROM qc_identity")
        n = t["category"].value_counts()
        tested = len(t) - int(n.get("not_assessable", 0))
        ok = int(n.get("own_sample", 0) + n.get("own_participant", 0))
        flagged = t[t["category"].isin(["check", "strong_check", "not_assessable"])]
        out.append(html.Div([
            card("MG-MT identity", _fig(identity_fig(t)),
                 note="one point per mt library: rarity-weighted shared species with its own mg vs the most similar "
                      "mg of another person; above the line the mt looks more like someone else's. Own mg most "
                      "similar: %d of %d assessable." % (ok, tested)),
            card("Libraries to check", grid("qc-identity-grid", flagged[[
                c for c in ("sample_id", "participant", "category", "margin", "other_best", "other_participant",
                            "other_in_top5", "sm_verdict", "sm_own", "sm_other", "sm_shift", "mt_pairs", "reason")
                if c in flagged.columns]], height=420, number_cols=("margin", "mt_pairs", "sm_own", "sm_other", "sm_shift")),
                note="check -> WARN, strong check -> FAIL of the mt layer in the sample QC; taxonomy cannot prove a "
                     "mix-up (read fingerprints or strains can)"),
        ], className="grid g2"))
    if data.has("qc_identity_libraries"):
        t = data.q("SELECT * FROM qc_identity_libraries")
        t["map_low"] = t["map_low"].astype(str).str.lower().isin(("true", "1"))
        summ = []
        for o, x in t.groupby("library"):
            n = x["category"].fillna("").value_counts()
            prof = int((x["category"].fillna("") != "").sum()) - int(n.get("not_assessable", 0))
            summ.append({"library": o, "rank": ", ".join(sorted(set(x["rank"].dropna().astype(str)) - {""})),
                         "assessable (profile)": prof,
                         "own mg most similar": int(n.get("own_sample", 0) + n.get("own_participant", 0)),
                         "check": int(n.get("check", 0)), "strong check": int(n.get("strong_check", 0)),
                         "mapping known": int(x["map_fraction"].notna().sum()), "mapping much lower": int(x["map_low"].sum())})
        flagged = t[t["category"].isin(["check", "strong_check"]) | t["map_low"]]
        out.append(html.Div([
            card("Identity of the further libraries", grid("qc-libid-sum", pd.DataFrame(summ), height=260),
                 note="extracellular mg / mt and sRNA libraries: taxa profile against every mg (as for the mt; sRNA: "
                      "taxa of the rRNA reads, genus level gives checks only) and the share of reads mapped to the "
                      "own assembly (mt, ext remap, sRNA-IMP); a library of another person maps much worse"),
            card("Libraries to check", grid("qc-libid-grid", flagged[[
                c for c in ("library", "sample_id", "category", "margin", "other_best", "shared_taxa", "map_fraction",
                            "map_median", "map_z", "reason") if c in flagged.columns]], height=420,
                number_cols=("margin", "map_fraction", "map_median", "map_z")),
                note="profile check -> WARN (strong check with species profiles -> FAIL), much lower mapping -> WARN "
                     "of that layer in the sample QC; confirm by mapping the library onto the assemblies of its "
                     "plate neighbours"),
        ], className="grid g2"))
    if data.has("qc_contaminant_rules"):
        r = data.q("SELECT * FROM qc_contaminant_rules WHERE status IN ('contaminant', 'suspect', 'exempt') "
                   "ORDER BY omic, status, genus")
        omics = sorted(data.q("SELECT DISTINCT omic FROM qc_contaminant_rules")["omic"].astype(str)) \
            if not data.has("qc_contaminant_load") else \
            sorted(data.q("SELECT DISTINCT omic FROM qc_contaminant_load")["omic"].astype(str))
        cards = [card("Contaminant genera", grid("qc-cont-grid", r[[c for c in (
            "omic", "genus", "status", "rules", "domain", "prevalence", "mean_rel", "mt_samples", "mg_share",
            "mg_resident", "batch_q", "batch_eta2", "input_rho") if c in r.columns]], height=420,
            number_cols=("prevalence", "mean_rel", "mg_share", "batch_q", "batch_eta2", "input_rho")),
            note="found from the data (no blanks): contaminant = mt RNA without DNA, or kit list + a batch / "
                 "low-input rule; suspect = a data rule only, or RNA without DNA of a eukaryote or of a genus that "
                 "lives in the gut of other samples (cross-talk). Plants and animals are left out. 'imp-explorer "
                 "cohort' removes the contaminants.")]
        if data.has("qc_contaminant_load") and omics:
            cards.append(card("Contaminant load", html.Div([control("layer", dd("qc-cont-omic", omics, omics[-1]))],
                                                           className="controls"), graph("qc-cont-box"),
                              note="share of each sample's genus profile in contaminant genera; equal shares in "
                                   "the groups cannot make a group difference"))
        out.append(html.Div(cards, className="grid g2"))
    if data.has("qc_balance") or data.has("qc_confounding"):
        cards = []
        if data.has("qc_balance"):
            b = data.q("SELECT * FROM qc_balance ORDER BY p")
            cards.append(card("QC balance between groups", grid("qc-balance-grid", b, height=380,
                                                                 number_cols=("p", "q")),
                              note="every QC metric compared between the groups of the qc run (per participant "
                                   "when unit = participant); small p = the groups were not sequenced or processed "
                                   "alike"))
        if data.has("qc_confounding"):
            c = data.q("SELECT * FROM qc_confounding ORDER BY cramers_v DESC")
            bad = c[c["flag"].astype(str).str.lower().isin(("true", "1"))]
            warn = html.P("Confounded with the group: %s. A group difference in these layers cannot be told apart "
                          "from a batch effect; report results with and without the batch term."
                          % ", ".join("%s (V = %.2f)" % (x, v) for x, v in zip(bad["batch"], bad["cramers_v"])),
                          className="note") if len(bad) else None
            cards.append(card("Group vs batch", warn, grid("qc-conf-grid", c, height=260,
                                                           number_cols=("cramers_v", "p")),
                              note="Cramer's V between the group and each batch column (0 = independent, "
                                   "1 = one batch per group); V >= 0.5 is flagged"))
        out.append(html.Div(cards, className="grid g2"))
    return out


def _fig(fig):
    from dash import dcc
    return dcc.Graph(figure=fig, config={"displaylogo": False})


def register(app, data):
    register_checks(app, data)
    @app.callback(Output("qc-box", "figure"), Input("qc-metric", "value"), Input("qc-log", "value"),
                  Input(GLOBAL[0], "value"), Input(GLOBAL[1], "value"), Input(GLOBAL[2], "value"), Input(GLOBAL[3], "value"))
    def _box(key, scale, group, fcol, fval, qcm=None):
        if not key:
            return empty_fig()
        s, g, cmap = selection(data, group, fcol, fval)
        return box_by_group(values(data, key, s), g, cmap, label(metric_options(data), key), log=scale == "log",
                            height=420)

    @app.callback(Output("qc-xy", "figure"), Input("qc-x", "value"), Input("qc-y", "value"),
                  Input(GLOBAL[0], "value"), Input(GLOBAL[1], "value"), Input(GLOBAL[2], "value"), Input(GLOBAL[3], "value"))
    def _xy(kx, ky, group, fcol, fval, qcm=None):
        if not kx or not ky:
            return empty_fig()
        s, g, cmap = selection(data, group, fcol, fval)
        opts = metric_options(data)
        x, y = values(data, kx, s), values(data, ky, s)
        idx = x.index.intersection(y.index)
        if not len(idx):
            return empty_fig()
        fig = go.Figure()
        gg = g.reindex(idx).fillna("NA")
        for lv in sorted(gg.unique()):
            i = idx[gg.values == lv]
            fig.add_trace(go.Scatter(x=x[i], y=y[i], mode="markers", name=lv, text=list(i),
                                     marker=dict(size=8, color=cmap.get(lv), opacity=0.8,
                                                 line=dict(width=0.5, color="#fff")),
                                     hovertemplate="%{text}<br>x %{x:.4g}<br>y %{y:.4g}<extra></extra>"))
        if len(idx) > 3:
            r = np.corrcoef(x[idx].rank(), y[idx].rank())[0, 1]
            fig.update_layout(title="Spearman ρ = %.2f (n = %d)" % (r, len(idx)))
        fig.update_xaxes(title=label(opts, kx))
        fig.update_yaxes(title=label(opts, ky))
        return style(fig, 420)


def register_checks(app, data):
    if not data.has("qc_contaminant_load"):
        return

    @app.callback(Output("qc-cont-box", "figure"), Input("qc-cont-omic", "value"),
                  Input(GLOBAL[0], "value"), Input(GLOBAL[1], "value"), Input(GLOBAL[2], "value"))
    def _cont(omic, group, fcol, fval):
        if not omic:
            return empty_fig()
        s, g, cmap = selection(data, group, fcol, fval)
        d = data.q("SELECT sample_id, share FROM qc_contaminant_load WHERE omic = ?", [omic])
        d["sample_id"] = d["sample_id"].astype(str)
        d = d[d["sample_id"].isin(s["sample_id"].astype(str))]
        return box_by_group(100 * d.set_index("sample_id")["share"], g, cmap,
                            "%% of the %s genus profile in contaminant genera" % omic, height=420)


PAGE = Page(path="/qc", name="QC", order=10, layout=layout, register=register, requires=("qc",))
