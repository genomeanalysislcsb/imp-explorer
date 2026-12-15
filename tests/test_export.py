import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

import make_fixture  # noqa: E402
from impexplorer import export  # noqa: E402
from impexplorer.readers import imp3  # noqa: E402
from impexplorer.release import read_manifest, read_table  # noqa: E402


def build(tmp):
    root = make_fixture.main(str(tmp), n=6)
    return root, os.path.join(str(tmp), "metadata.tsv")


def test_sample_readers(tmp_path):
    root, _ = build(tmp_path)
    b = os.path.join(root, "S01")
    q = imp3.qc(b, "S01")
    m = dict(zip(q["omic"] + ":" + q["metric"], q["value"]))
    assert m["mg:trimmed:pairs"] > 0 and 0.9 < m["mg:mapped_fraction"] <= 1
    assert m["mgmt:contigs"] == 400 and m["mgmt:n50"] > 0
    t = imp3.taxonomy(b, "S01")
    assert set(t["source"]) == {"kraken2_bracken", "motus"}
    g = t[(t["omic"] == "mg") & (t["rank"] == "genus")]
    assert abs(g["rel_abundance"].sum() - 1) < 1e-9 and "unclassified" not in set(g["taxon"])
    bins = imp3.bins(b, "S01")
    assert len(bins) >= 6 and bins["genus"].str.len().gt(0).all() and set(bins["quality"]) <= {"high", "medium", "low"}
    assert bins["bin"].str.startswith("bin.").all()          # padded cells stripped
    ab = imp3.bin_abundance(b, "S01")
    assert set(ab["omic"]) == {"mg", "mt"} and ab["share_mapped"].between(0, 1).all()
    f = imp3.functions(b, "S01")
    assert {"kegg_ko", "kegg_module"} == set(f["db"]) and (f["reads"] > 0).all()


def test_new_bracken_layout(tmp_path):
    root, _ = build(tmp_path)
    sid = "S02"                                                # odd samples use Analysis/taxonomy/bracken/<omic>/
    assert os.path.isdir(os.path.join(root, sid, "Analysis", "taxonomy", "bracken"))
    t = imp3.taxonomy(os.path.join(root, sid), sid)
    assert len(t[(t["source"] == "kraken2_bracken") & (t["rank"] == "species") & (t["omic"] == "mg")]) == 10
    mo = t[(t["source"] == "motus") & (t["omic"] == "mg")]          # hierarchical mOTUs: one profile per rank
    assert set(mo["rank"]) == {"genus", "species"} and "unassigned" not in set(mo["taxon"])
    assert mo[mo["rank"] == "species"]["taxid"].str.startswith("ref_mOTU").all()
    assert abs(mo.groupby("rank")["rel_abundance"].sum() - 1).max() < 1e-9


def test_missing_files_give_empty_tables(tmp_path):
    d = tmp_path / "empty"
    d.mkdir()
    r = imp3.read_sample(str(d), "X")
    assert all(len(r[k]) == 0 for k in ("qc", "taxonomy", "bins", "bin_abundance", "functions"))


def test_export_release(tmp_path):
    root, md = build(tmp_path)
    out = tmp_path / "release"
    rc = export.main(["--imp-root", root, "--metadata", md, "--out", str(out), "--study", "fixture",
                      "--threads", "2", "--format", "tsv"])
    assert rc == 0
    s = read_table(str(out), "samples")
    assert len(s) == 6 and s["has_mg"].all() and "group" in s.columns
    man = read_manifest(str(out))
    assert man["study"] == "fixture" and man["tables"]["bins"]["rows"] > 30
    tax = read_table(str(out), "taxonomy")
    assert tax["sample_id"].nunique() == 6
    ab = read_table(str(out), "bin_abundance")
    assert set(ab["bin_id"]) <= set(read_table(str(out), "bins")["bin_id"])


def test_app_builds(tmp_path):
    """the app starts on a fixture release and every page renders its layout (skipped without dash)"""
    try:
        import dash  # noqa: F401
        import duckdb  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    root, md = build(tmp_path)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", md, "--out", str(out), "--threads", "1"])
    app = create_app(str(out))
    assert [p.name for p in app._imp_pages] == ["Overview", "QC", "Taxonomy", "MAGs", "Functions", "Search"]
    for p in app._imp_pages:
        assert p.layout(app._imp_data) is not None
    assert "group" in app._imp_data.group_cols


# ----------------------------------------------------------------------------- sample ids and paths
def test_derive_ids():
    names = ["run_s01", "run_s02", "other"]
    assert export.derive_ids(names[:2], id_regex=r"run_(s\d+)", id_case="upper") == ["S01", "S02"]
    assert export.derive_ids(names, id_map={"other": "S03"}, id_regex=r"run_(s\d+)") == ["s01", "s02", "S03"]
    assert export.derive_ids(["a", "b"], id_case="keep") == ["a", "b"]
    assert export.derive_ids(["ab_1"], id_regex=r"\d+") == ["1"]                  # no group: whole match
    for bad in (dict(names=["x", "X"], id_case="upper"),                           # duplicates after translation
                dict(names=["run_s01", "zzz"], id_regex=r"run_(s\d+)")):          # regex does not match
        try:
            export.derive_ids(**bad)
        except ValueError:
            continue
        raise AssertionError("expected ValueError for %s" % bad)


def test_id_map_file(tmp_path):
    p = tmp_path / "map.tsv"
    p.write_text("folder\tsample_id\nrun_a\tA\nrun_b\tB\n")
    assert export.read_id_map(str(p)) == {"run_a": "A", "run_b": "B"}
    q = tmp_path / "map.csv"
    q.write_text("run_a,A\n")
    assert export.read_id_map(str(q)) == {"run_a": "A"}


def test_export_translated_ids_and_paths(tmp_path):
    """folders run_s01 ... + metadata ids S01 ...: --id-regex/--id-case translate, all samples get metadata"""
    make_fixture.main(str(tmp_path), n=4, folder_fmt="run_{sid_lower}")
    root, md = str(tmp_path / "imp"), str(tmp_path / "metadata.tsv")
    assert sorted(os.listdir(root)) == ["run_s01", "run_s02", "run_s03", "run_s04"]
    out = tmp_path / "rel"
    rc = export.main(["--imp-root", root, "--id-regex", r"run_(\w+)", "--id-case", "upper", "--metadata", md,
                      "--out", str(out), "--threads", "1", "--format", "tsv"])
    assert rc == 0
    s = read_table(str(out), "samples")
    assert list(s["sample_id"]) == ["S01", "S02", "S03", "S04"] and s["group"].notna().all()
    assert list(s["imp_dir"]) == ["run_s01", "run_s02", "run_s03", "run_s04"]       # relative to --imp-root
    assert read_manifest(str(out))["metadata_without_output"] == []
    assert read_table(str(out), "bins")["bin_id"].str.startswith("S0").all()
    # without translation the metadata does not match, and the manifest says so
    out2 = tmp_path / "rel2"
    export.main(["--imp-root", root, "--metadata", md, "--out", str(out2), "--threads", "1", "--format", "tsv",
                 "--paths", "none"])
    assert read_manifest(str(out2))["metadata_without_output"] == ["S01", "S02", "S03", "S04"]
    assert read_table(str(out2), "samples")["imp_dir"].fillna("").eq("").all()
    # an id map does the same as the regex
    m = tmp_path / "map.tsv"
    m.write_text("".join("run_s0%d\tS0%d\n" % (i, i) for i in range(1, 5)))
    out3 = tmp_path / "rel3"
    export.main(["--imp-root", root, "--id-map", str(m), "--metadata", md, "--out", str(out3), "--threads", "1",
                 "--format", "tsv", "--paths", "absolute"])
    s3 = read_table(str(out3), "samples")
    assert list(s3["sample_id"]) == ["S01", "S02", "S03", "S04"] and s3["imp_dir"].map(os.path.isabs).all()


def test_samples_sheet_relative_paths(tmp_path):
    root = make_fixture.main(str(tmp_path), n=3)
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample_id\timp_dir\tgroup\n" + "".join("S0%d\timp/S0%d\tg%d\n" % (i, i, i % 2)
                                                              for i in range(1, 4)))
    out = tmp_path / "rel"
    assert export.main(["--samples", str(sheet), "--out", str(out), "--threads", "1", "--format", "tsv"]) == 0
    s = read_table(str(out), "samples")
    assert list(s["imp_dir"]) == ["imp/S01", "imp/S02", "imp/S03"] and s["has_mt"].all()


# ----------------------------------------------------------------------------- cohort analysis
def test_config_settings(tmp_path):
    """one settings file per study: 'key: value' (written by --write-config) or bash COHORT_* (sRNA-IMP config)"""
    from impexplorer.cohort import settings
    sh = tmp_path / "srna.config.sh"
    sh.write_text('THREADS=8\nCOHORT_GROUP_COL="${COHORT_GROUP_COL-group}"   # comment\n'
                  'COHORT_GROUP_ORDER="${COHORT_GROUP_ORDER-control,case_a,case_b}"\n'
                  'COHORT_BLOCK="${COHORT_BLOCK-${COHORT_MATCH_COL-site}}"\n'
                  'COHORT_PERMUTATIONS="${COHORT_PERMUTATIONS-99}"\nCOHORT_MIN_MIRNA_READS=50\n'
                  'COHORT_MODEL="${COHORT_MODEL-group+site, age+sex | group=case_a}"\n'
                  'COHORT_MODEL_NOTES="${COHORT_MODEL_NOTES-M2=age in case_a}"\n')
    a = settings.parse(["--data", str(tmp_path), "--config", str(sh), "--permutations", "19"])
    assert a.group_order == "control,case_a,case_b" and a.block == "site"
    assert a.model == "group+site, age+sex | group=case_a" and a.model_notes == "M2=age in case_a"
    assert a.permutations == 19                     # the command line wins over the file
    a = settings.parse(["--data", str(tmp_path), "--srna-config", str(sh)])      # old option name still works
    assert a.permutations == 99
    # template with the values given, read back unchanged
    t = tmp_path / "cohort.yaml"
    settings.parse(["--write-config", str(t), "--block", "centre", "--model", "group+centre, group+centre+age",
                    "--prevalence", "0.2"])
    b = settings.parse(["--data", str(tmp_path), "--config", str(t)])
    assert b.block == "centre" and b.model == "group+centre, group+centre+age" and b.prevalence == 0.2
    assert b.group_col == "group" and b.permutations == 999 and b.qc_drop == "FAIL"
    # hand-written file, mixed key styles
    y = tmp_path / "study.yaml"
    y.write_text("# study design\nGroup_Col: diagnosis\ncohort_reference: HC\nblock: 'site'   # quoted\n"
                 "model: diagnosis+site, diagnosis+site+sex  # two models\nsig-q: 0.05\n")
    c = settings.parse(["--data", str(tmp_path), "--config", str(y)])
    assert (c.group_col, c.reference, c.block, c.sig_q) == ("diagnosis", "HC", "site", 0.05)
    assert c.model == "diagnosis+site, diagnosis+site+sex"


def test_permanova_same_as_pairwise_loop():
    import numpy as np
    from impexplorer.cohort.stats import bray_curtis, permanova
    rng = np.random.default_rng(2)
    X = rng.random((24, 8))
    X[:12, 0] += 2                                  # a real difference
    D = bray_curtis(X)
    lab = np.array(["a"] * 12 + ["b"] * 12)
    F, r2, p = permanova(D, lab, 199)
    # reference: pairwise sums of squares (Anderson 2001)
    n, D2 = len(lab), D ** 2
    sst = D2[np.triu_indices(n, 1)].sum() / n
    ssw = sum(D2[np.ix_(lab == g, lab == g)][np.triu_indices(12, 1)].sum() / 12 for g in "ab")
    assert abs(F - (sst - ssw) / (ssw / (n - 2))) < 1e-9 and abs(r2 - (sst - ssw) / sst) < 1e-12 and p < 0.05


def test_ols_hc3_estimates():
    import numpy as np
    from impexplorer.cohort.stats import ols_hc3
    rng = np.random.default_rng(1)
    X = np.column_stack([np.ones(50), rng.normal(size=50)])
    Y = (X @ np.array([1.0, 2.0]))[:, None] + rng.normal(scale=0.1, size=(50, 1))
    B, SE, T, P, df = ols_hc3(X, Y)
    assert np.allclose(B[:, 0], np.linalg.lstsq(X, Y, rcond=None)[0][:, 0]) and df == 48 and P[1, 0] < 1e-10


def test_cohort_on_fixture(tmp_path):
    """imp-explorer cohort on a 30-sample release: tables, report, cohort tables in the release, app page"""
    from impexplorer import cohort
    root = make_fixture.main(str(tmp_path), n=30)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    try:
        import matplotlib  # noqa: F401
        report = []
    except ImportError:
        report = ["--no-report"]
    rc = cohort.main(["--data", str(out), "--block", "site", "--group-order", "control,case_a,case_b",
                      "--model", "group+site, group+site+sex+age, age+sex | group=case_a",
                      "--model-notes", "M3=age within case_a", "--permutations", "49", "--nmds", "kraken.genus.mg",
                      "--layers", "kraken.genus.mg,kraken.genus.mt,mag.genus.mg,mag.genus.mt,kegg_module.mg,"
                      "kegg_module.mt,ratio.kegg_module,ratio.mag.genus"] + report)
    assert rc == 0
    c = out / "cohort"
    # read processing: host / PhiX shares per filter step, insert size, flags
    rp = pd.read_csv(c / "stats" / "cohort.read_processing.tsv", sep="\t")
    assert {"mg_host_fraction", "mt_host_fraction", "mg_phix_fraction", "mg_overlap_fraction",
            "mg_final_pairs_M"} <= set(rp["key"])
    sq = pd.read_csv(c / "tables" / "cohort.sample_qc_metrics.tsv", sep="\t").set_index("sample_id")
    assert abs(sq.at["S01", "mg_host_fraction"] - 0.2 * 2.96 / 2.97) < 0.01
    assert abs(sq.at["S02", "mt_phix_fraction"] - 0.01 / 2.97) < 0.0001
    assert "mg host reads" in sq.at["S01", "qc_reasons"] and sq.at["S01", "qc_level"] == "WARN"
    assert abs(sq.at["S02", "mg_overlap_fraction"] - 300 / 1000) < 1e-6
    if not report:
        assert "Read processing" in (c / "cohort.report.html").read_text()
    mo = pd.read_csv(c / "stats" / "cohort.models.tsv", sep="\t")
    assert set(mo["model"]) >= {"M1", "M2"} and mo["focus"].any()
    assert {"group: case_a vs control", "group: case_b vs control"} <= set(mo["term"])
    ov = pd.read_csv(c / "stats" / "cohort.models_overview.tsv", sep="\t")
    assert (ov[ov["model"] == "M3"]["features"].fillna(0) == 0).all()      # 10 case_a samples: too few, skipped
    ft = pd.read_csv(c / "stats" / "cohort.feature_tests.tsv", sep="\t")
    assert {"case_a vs control (site_1, site_2)", "control: site_2 vs site_1"} <= set(ft["comparison"])
    pm = pd.read_csv(c / "stats" / "cohort.permanova.tsv", sep="\t")
    assert "groups | site (partial)" in set(pm["comparison"])
    assert (c / "tables" / "cohort.ratio.kegg_module.log2ratio.tsv.gz").exists()
    if not report:
        assert (c / "cohort.report.pdf").stat().st_size > 10000 and (c / "cohort.report.html").exists()
    man = read_manifest(str(out))
    assert man["cohort"]["reference"] == "control" and man["cohort"]["models"][2]["note"] == "age within case_a"
    # provenance: which code made the release and the cohort results
    for pv in (man["provenance"], man["cohort"]["provenance"]):
        assert pv["impexplorer"] and pv["python"] and "pandas" in pv["packages"] and pv["command"]
    assert len(read_table(str(out), "cohort_models")) == len(mo)
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    app = create_app(str(out))
    assert "Cohort" in [p.name for p in app._imp_pages]
    page = next(p for p in app._imp_pages if p.name == "Cohort")
    assert page.layout(app._imp_data) is not None


def test_clustered_heatmap_modes():
    try:
        import plotly  # noqa: F401
        import scipy  # noqa: F401
        import dash_ag_grid  # noqa: F401
    except ImportError:
        return
    import numpy as np
    from impexplorer.app.pages._common import clustered_heatmap
    rng = np.random.default_rng(0)
    M = pd.DataFrame(rng.random((24, 30)), index=["S%02d" % i for i in range(24)],
                     columns=["K%05d" % i for i in range(30)])
    M.iloc[:, 3] = 0                                    # a constant feature must not break the clustering
    g = pd.Series(["a", "b", "c"] * 8, index=M.index)
    site = {"site": pd.Series(["x"] * 12 + ["y"] * 12, index=M.index)}
    for rows in ("variance", "cluster"):
        for cols in ("top", "within", "all"):
            for values in ("log", "clr"):
                fig = clustered_heatmap(M, g, {"a": "#111", "b": "#222", "c": "#333"}, rows, cols, values, top=20,
                                        annot=site)
                heat = [t for t in fig.data if t.type == "heatmap"][-1]
                assert np.asarray(heat.z).shape == (20, 24)


# ----------------------------------------------------------------------------- sRNA layer
def make_srna_cohort(root, samples):
    """minimal Cohort folder as written by sRNA-IMP (srna_cohort.py), two fractions"""
    import numpy as np
    rng = np.random.default_rng(5)
    t, s = os.path.join(root, "tables"), os.path.join(root, "stats")
    os.makedirs(t)
    os.makedirs(s)
    groups = ["control", "case_a", "case_b"]
    g = {x: groups[i % 3] for i, x in enumerate(samples)}
    site = {x: "site_%d" % (1 + (i // 3) % 2) for i, x in enumerate(samples)}
    rows = []
    for ty in ("sRNA-Ext", "sRNA-Int"):
        for x in samples:
            rows.append([x, ty, g[x], "PASS", "yes", site[x], "F", 60, int(rng.integers(5e6, 9e6)),
                         float(rng.random() * 0.1)])
    pd.DataFrame(rows, columns=["sample", "type", "group", "qc", "in_statistics", "site", "sex", "age",
                                "raw_reads", "human_fraction"]).to_csv(os.path.join(t, "cohort.sample_stats.tsv"),
                                                                       sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": [g[x] for x in samples], "site": [site[x] for x in samples],
                  "sex": "F", "age": 60}).to_csv(os.path.join(t, "cohort.metadata.tsv"), sep="\t", index=False)
    pd.DataFrame([[x, ty, g[x], "PASS", "yes", "-", "-"] for ty in ("sRNA-Ext", "sRNA-Int") for x in samples],
                 columns=["sample", "type", "group", "qc", "in_statistics", "rules", "details"]).to_csv(
        os.path.join(t, "cohort.qc_flags.tsv"), sep="\t", index=False)
    feats = {"genus": ["Bacteroides", "Faecalibacterium", "Blautia_A"], "mirna": ["hsa-miR-21-5p", "hsa-miR-192-5p"],
             "rna_class": ["rRNA", "tRNA", "unknown"], "fnas_kegg_ko": ["K00001"]}
    for ty in ("sRNA-Ext", "sRNA-Int"):
        for st, fs in feats.items():
            m = pd.DataFrame(rng.integers(0, 500, (len(fs), len(samples))), index=fs, columns=samples)
            m.index.name = "feature"
            m.to_csv(os.path.join(t, "cohort.%s.%s.counts.tsv" % (ty, st)), sep="\t")
        pd.DataFrame({"feature": feats["genus"], "prevalence": 1.0, "H": [9.1, 1.0, 0.5], "p": [0.01, 0.6, 0.8],
                      "q": [0.03, 0.9, 0.9], "mean_rel_case_a": 0.2, "mean_rel_case_b": 0.3,
                      "mean_rel_control": 0.4}).to_csv(os.path.join(s, "cohort.%s.genus.by_group.tsv" % ty),
                                                       sep="\t", index=False)
        pd.DataFrame({"metric": ["raw_reads"], "n": [len(samples)], "H": [1.2], "p": [0.5], "q": [0.5],
                      "median_case_a": [6e6], "median_case_b": [7e6], "median_control": [6.5e6]}).to_csv(
            os.path.join(s, "cohort.%s.metrics_by_group.tsv" % ty), sep="\t", index=False)
        for tag, lab in (("case_a_vs_control", "case_a vs control (within site: site_1)"),
                         ("control_site_1_vs_control_site_2", "control site_1 vs control site_2 (site effect "
                                                              "within control)")):
            pd.DataFrame({"comparison": [lab], "n_a": [5], "n_b": [5], "pseudo_F": [1.5], "R2": [0.1],
                          "p": [0.2]}).to_csv(os.path.join(s, "cohort.%s.matched.%s.permanova.tsv" % (ty, tag)),
                                              sep="\t", index=False)
            pd.DataFrame({"feature": feats["genus"], "prevalence": 1.0, "mean_rel_a": 0.3, "mean_rel_b": 0.2,
                          "P(a>b)": [0.8, 0.5, 0.4], "p": [0.02, 0.9, 0.5], "q": [0.06, 0.9, 0.9]}).to_csv(
                os.path.join(s, "cohort.%s.matched.%s.genus.tsv" % (ty, tag)), sep="\t", index=False)
        pd.DataFrame({"variable": ["group", "site"], "n": len(samples), "levels": [3, 2], "pseudo_F": [1.1, 2.0],
                      "R2": [0.05, 0.04], "p": [0.3, 0.01]}).to_csv(
            os.path.join(s, "cohort.%s.genus.permanova.tsv" % ty), sep="\t", index=False)
        pd.DataFrame({"sample": samples, "group": [g[x] for x in samples], "NMDS1": rng.random(len(samples)),
                      "NMDS2": rng.random(len(samples)), "stress": 0.15, "permanova_R2": 0.05,
                      "permanova_p": 0.3}).to_csv(os.path.join(s, "cohort.%s.genus.nmds.tsv" % ty), sep="\t",
                                                  index=False)
        for m in ("M1", "M2"):
            pd.DataFrame({"feature": feats["genus"] * 2, "name": "", "n": len(samples),
                          "term": ["group: case_a vs control"] * 3 + ["site: site_2 vs site_1"] * 3,
                          "estimate": [1.0, 0.1, -0.2, 0.3, 0.0, 0.1], "se": 0.2, "t": 1.0,
                          "p": [0.001, 0.5, 0.4, 0.2, 0.9, 0.6], "q": [0.003, 0.7, 0.7, 0.6, 0.9, 0.9]}).to_csv(
                os.path.join(s, "cohort.%s.model_%s.genus.tsv" % (ty, m)), sep="\t", index=False)
    pd.DataFrame([["M1", "group+site", ty, len(samples), "-"] for ty in ("sRNA-Ext", "sRNA-Int")] +
                 [["M2", "group+site+age", ty, len(samples), "dose"] for ty in ("sRNA-Ext", "sRNA-Int")],
                 columns=["model", "formula", "type", "libraries", "notes"]).to_csv(
        os.path.join(s, "cohort.models.tsv"), sep="\t", index=False)
    pd.DataFrame({"type": ["sRNA-Ext"], "set": ["genus"], "comparison": ["case_a vs control (site_1)"],
                  "group": ["case_a"], "block": ["site_1"], "n_cases": [5], "n_controls": [5],
                  "median_dist_cases": [0.4], "median_dist_controls": [0.3], "ratio": [1.3], "p": [0.2],
                  "q": [0.2]}).to_csv(os.path.join(s, "cohort.heterogeneity.dispersion.tsv"), sep="\t", index=False)
    return root


def test_srna_layer(tmp_path):
    """imp-explorer srna: sRNA-IMP cohort results into the release, Cohort / sRNA / Search pages"""
    from impexplorer import srna
    root = make_fixture.main(str(tmp_path), n=12)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    samples = ["s%02d" % i for i in range(1, 13)]          # sRNA-IMP names in lower case
    make_srna_cohort(str(tmp_path / "Cohort"), samples)
    assert srna.main(["--data", str(out), "--srna-cohort", str(tmp_path / "Cohort"), "--id-case", "upper"]) == 0
    man = read_manifest(str(out))["srna"]
    assert man["samples_in_release"] == 12 and set(man["fractions"]) == {"srna_ext", "srna_int"}
    f = read_table(str(out), "srna_features")
    assert set(f["set"]) == {"genus", "mirna", "rna_class"}                  # fnas_* left out
    assert abs(f.groupby(["sample_id", "omic", "set"])["rel"].sum() - 1).max() < 1e-9
    t = read_table(str(out), "srna_tests")
    assert {"all groups", "case_a vs control (site_1)", "control: site_1 vs site_2"} <= set(t["comparison"])
    assert {"srna_ext.genus", "srna_ext.metrics"} <= set(t["layer"])
    mo = read_table(str(out), "srna_models")
    assert mo[mo["focus"].astype(str).isin(["True", "true"])]["term"].unique().tolist() == ["group: case_a vs control"]
    ov = read_table(str(out), "srna_models_overview")
    assert ov[(ov["model"] == "M1") & (ov["layer"] == "srna_ext.genus")]["features_q_focus"].iloc[0] == 1
    pm = read_table(str(out), "srna_permanova")
    assert "control: site_1 vs site_2" in set(pm["comparison"]) and "site (all samples)" in set(pm["comparison"])
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import cohort, search
    app = create_app(str(out))
    names = [p.name for p in app._imp_pages]
    assert "sRNA" in names and "Cohort" in names            # Cohort page with the sRNA results alone
    d = app._imp_data
    for p in app._imp_pages:
        assert p.layout(d) is not None
    v, _ = cohort.feature_values(d, "srna_int.genus", "Bacteroides")
    assert len(v) == 12 and (v > 0).all()
    from impexplorer.app.pages import overview
    assert overview.srna_tiles(d) is not None and "sRNA-Ext" in overview.sample_table(d).columns
    hits = search.find(d, "miR-21")
    assert (hits["layer"] == "sRNA").any()
    ser = search.series_for(d, "taxonomy", "kraken2_bracken · mg · genus", "Bacteroides", d.samples)
    assert "sRNA-Ext" in ser and "sRNA-Int" in ser


def make_metab_tables(folder, meta):
    """generic metabolomics tables (metabolomics_export.py format), sample ids as 'EB01_s01_t0' to test the mapping;
    feature 'butyrate' higher in case_a"""
    import numpy as np
    os.makedirs(folder, exist_ok=True)
    rng = np.random.default_rng(3)
    pd.DataFrame([{"assay": "scfa", "label": "Short-chain fatty acids", "platform": "GC-MS", "matrix": "faecal water",
                   "acquisition_date": "2023-11-06", "value_type": "concentration", "units": "umol/g"},
                  {"assay": "lipids", "label": "Lipids", "platform": "LC-MS", "matrix": "faecal extract",
                   "acquisition_date": "2024-09-26", "value_type": "normalised area", "units": "relative"}]
                 ).to_parquet(os.path.join(folder, "metabolomics_assays.parquet"), index=False)
    feats = [("scfa", "acetate", "acetate", "identified (targeted)"), ("scfa", "butyrate", "butyrate", "identified (targeted)"),
             ("scfa", "propionate", "propionate", "identified (targeted)")] + \
            [("lipids", "L%02d@%.1f" % (i, 5 + i / 3), "PC(3%d:1)" % i, "identified" if i < 6 else "unknown")
             for i in range(10)]
    pd.DataFrame(feats, columns=["assay", "feature_id", "name", "annotation"]).to_csv(
        os.path.join(folder, "metabolomics_features.tsv"), sep="\t", index=False)
    rows = []
    for _, r in meta.iterrows():
        sid = "EB01_%s_t0" % r["sample_id"].lower()
        for a, f, _, _ in feats:
            if a == "lipids" and r["sample_id"] == "S03":
                continue                                       # one sample not measured in one assay
            v = rng.lognormal(3 if a == "scfa" else 0, 0.4)
            if f == "butyrate" and r["group"] == "case_a":
                v *= 4
            if f == "L09@8.0" and rng.random() < 0.5:
                v = 0.0                                        # half not detected
            rows.append((sid, a, f, v))
    pd.DataFrame(rows, columns=["sample_id", "assay", "feature_id", "value"]).to_csv(
        os.path.join(folder, "metabolomics_values.tsv.gz"), sep="\t", index=False)


def test_metabolomics_layer(tmp_path):
    """imp-explorer metabolomics: generic tables into the release; cohort layers metab.*; app pages"""
    from impexplorer import cohort, metabolomics
    root = make_fixture.main(str(tmp_path), n=30)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    meta = pd.read_csv(tmp_path / "metadata.tsv", sep="\t")
    make_metab_tables(str(tmp_path / "metab"), meta)
    assert metabolomics.main(["--data", str(out), "--metab", str(tmp_path / "metab"),
                              "--id-regex", r"_(s\d+)_", "--id-case", "upper"]) == 0
    man = read_manifest(str(out))["metabolomics"]
    assert man["samples_in_release"] == 30 and set(man["assays"]) == {"scfa", "lipids"}
    assert man["assays"]["lipids"]["n_samples"] == 29
    v = read_table(str(out), "metab_values")
    assert set(v["sample_id"]) == set(meta["sample_id"]) and v["source_id"].str.startswith("EB01_").all()
    rc = cohort.main(["--data", str(out), "--block", "site", "--group-order", "control,case_a,case_b",
                      "--model", "group+site", "--permutations", "49", "--no-report", "--nmds", "all",
                      "--layers", "kraken.genus.mg,metab"])
    assert rc == 0
    t = read_table(str(out), "cohort_tests")
    assert {"metab.scfa", "metab.lipids"} <= set(t["layer"])
    b = t[(t["layer"] == "metab.scfa") & (t["feature"] == "butyrate") & t["comparison"].str.startswith("case_a vs")]
    assert len(b) and b["effect"].iloc[0] > 0.8 and b["p"].iloc[0] < 0.01
    assert set(t[t["layer"] == "metab.lipids"]["name"]) >= {"PC(30:1)", "PC(39:1)"}
    mo = read_table(str(out), "cohort_models")
    m = mo[(mo["layer"] == "metab.scfa") & (mo["feature"] == "butyrate") & (mo["term"] == "group: case_a vs control")]
    assert len(m) and 1.3 < m["estimate"].iloc[0] < 2.7                # log2(4) = 2
    pm = read_table(str(out), "cohort_permanova")
    assert "metab.lipids" in set(pm["layer"])
    assert read_manifest(str(out))["cohort"]["nmds"] == "all"
    od = read_table(str(out), "cohort_ordination")
    assert set(od[od["method"] == "NMDS"]["layer"]) == {"kraken.genus.mg", "metab.scfa", "metab.lipids"}
    st = read_manifest(str(out))["cohort"]["layers"]
    assert st["metab.scfa"]["label"] == "Metabolomics: Short-chain fatty acids" and st["metab.lipids"]["samples"] == 29
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import cohort as cpage, overview, search
    from impexplorer.app.pages import metabolomics as mpage
    app = create_app(str(out))
    assert "Metabolomics" in [p.name for p in app._imp_pages]
    d = app._imp_data
    for p in app._imp_pages:
        assert p.layout(d) is not None
    x, unit = cpage.feature_values(d, "metab.lipids", "L01@5.3")
    assert len(x) == 29 and "normalised area" in unit
    assert cpage.feature_box(d, "metab.scfa", "butyrate") is not None
    hits = search.find(d, "butyr")
    assert (hits["layer"] == "metabolomics").any()
    h = hits[hits["layer"] == "metabolomics"].iloc[0]
    ser = search.series_for(d, h["layer"], h["kind"], h["name"], d.samples, h["fid"])
    assert len(ser["scfa"]) == 30
    assert overview.metab_tiles(d) is not None and "metab scfa" in overview.sample_table(d).columns
    assert len(mpage.features(d, "lipids", "known")) == 6
    M = mpage.profile_matrix(d, "kraken.genus.mg", list(d.samples["sample_id"]))
    r = mpage.spearman_all(M.iloc[:, 0], M)
    assert abs(r.iloc[0] - 1) < 1e-9


def make_prot_tables(folder, meta):
    """generic proteomics tables (proteomics_export.py format): 40 proteins of 4 genera with KO / module; fractions
    extra (S05 missing) and intra; Akkermansia proteins higher in case_a"""
    import numpy as np
    os.makedirs(folder, exist_ok=True)
    rng = np.random.default_rng(5)
    gen = [("Bacteroides", "Bacteroidota"), ("Blautia_A", "Bacillota_A"), ("Akkermansia", "Verrucomicrobiota"),
           ("Faecalibacterium", "Bacillota_A")]
    prots = []
    for i in range(40):
        g, ph = gen[i % 4]
        prots.append({"protein_id": "expobiome_imp_%d" % i, "gene_id": "G%d" % i, "contig_id": "c%d" % i,
                      "assembly_sample": "S01", "taxid": "", "rank": "genus", "taxon": g,
                      "lineage": "d_Bacteria;p_%s;g_%s" % (ph, g), "product": "protein %d" % i, "gene": "",
                      "kegg_ko": "K%05d" % (i % 10) + (",K09999" if i == 3 else ""), "kegg_module": "M%05d" % (i % 3),
                      "kegg_pathway": "ko00010", "enzyme_ec": "", "cog": "", "pfam": "", "cazy": "", "go": "",
                      "tcdb": ""})
    P = pd.DataFrame(prots)
    P.to_csv(os.path.join(folder, "proteomics_proteins.tsv.gz"), sep="\t", index=False)
    rows = []
    for _, r in meta.iterrows():
        for fr in ("extra", "intra"):
            if fr == "extra" and r["sample_id"] == "S05":
                continue
            for _, q in P.iterrows():
                if rng.random() < 0.2:
                    continue
                v = rng.lognormal(16, 0.5) * (5 if q["taxon"] == "Akkermansia" and r["group"] == "case_a" else 1)
                rows.append((r["sample_id"].lower(), fr, q["protein_id"], v, int(rng.integers(1, 6))))
    A = pd.DataFrame(rows, columns=["sample_id", "fraction", "protein_id", "auc", "n_peptides"])
    A.to_csv(os.path.join(folder, "proteomics_abundance.tsv.gz"), sep="\t", index=False)
    tot = A.groupby(["sample_id", "fraction"])["auc"].sum() * 1.1          # 10 % of the AUC unannotated
    S = A.groupby(["sample_id", "fraction"]).agg(n_proteins=("protein_id", "size"), n_peptides=("n_peptides", "sum"))
    S["total_auc"] = tot
    S.reset_index().to_csv(os.path.join(folder, "proteomics_samples.tsv"), sep="\t", index=False)
    J = A.merge(P, on="protein_id")
    T = []
    for rank, col in (("genus", "taxon"), ("phylum", None)):
        x = J.assign(t=J["lineage"].str.extract(r"p_([^;]+)")[0] if col is None else J[col])
        x = x.groupby(["sample_id", "fraction", "t"], as_index=False).agg(auc=("auc", "sum"), n_proteins=("auc", "size"))
        T.append(x.rename(columns={"t": "taxon"}).assign(rank=rank))
    T = pd.concat(T)
    T["rel"] = T["auc"] / T.set_index(["sample_id", "fraction"]).index.map(tot).values
    T.to_csv(os.path.join(folder, "proteomics_taxonomy.tsv.gz"), sep="\t", index=False)
    F = []
    for db in ("kegg_ko", "kegg_module"):
        x = J.assign(feature=J[db].str.split(",")).explode("feature")
        x = x.groupby(["sample_id", "fraction", "feature"], as_index=False).agg(auc=("auc", "sum"),
                                                                               n_proteins=("auc", "size"))
        F.append(x.assign(db=db))
    F = pd.concat(F)
    F["rel"] = F["auc"] / F.set_index(["sample_id", "fraction"]).index.map(tot).values
    F.to_csv(os.path.join(folder, "proteomics_functions.tsv.gz"), sep="\t", index=False)


def test_proteomics_layer(tmp_path):
    """imp-explorer proteomics: protein profiles next to mg / mt, cohort layers prot.*, Proteomics page"""
    from impexplorer import cohort, proteomics
    root = make_fixture.main(str(tmp_path), n=30)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    meta = pd.read_csv(tmp_path / "metadata.tsv", sep="\t")
    make_prot_tables(str(tmp_path / "prot"), meta)
    assert proteomics.main(["--data", str(out), "--prot", str(tmp_path / "prot"), "--id-case", "upper"]) == 0
    man = read_manifest(str(out))["proteomics"]
    assert man["samples_in_release"] == 30 and set(man["fractions"]) == {"mp_extra", "mp_intra"}
    s = read_table(str(out), "prot_samples")
    assert len(s) == 59 and set(s["omic"]) == {"mp_extra", "mp_intra"}
    rc = cohort.main(["--data", str(out), "--block", "site", "--group-order", "control,case_a,case_b",
                      "--model", "group+site", "--permutations", "49", "--no-report",
                      "--layers", "kraken.genus.mg,prot"])
    assert rc == 0
    t = read_table(str(out), "cohort_tests")
    assert {"prot.genus.extra", "prot.genus.intra", "prot.kegg_module.extra", "prot.kegg_ko.intra"} <= set(t["layer"])
    a = t[(t["layer"] == "prot.genus.intra") & (t["feature"] == "Akkermansia") & t["comparison"].str.startswith("case_a vs")]
    assert len(a) and a["effect"].iloc[0] > 0.8
    st = read_manifest(str(out))["cohort"]["layers"]
    assert st["prot.genus.extra"]["samples"] == 29 and st["prot.genus.extra"]["label"] == "Metaproteome extracellular, genus"
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import cohort as cpage, overview, proteomics as ppage, search, taxonomy
    app = create_app(str(out))
    assert "Proteomics" in [p.name for p in app._imp_pages]
    d = app._imp_data
    for p in app._imp_pages:
        assert p.layout(d) is not None
    # next to mg / mt in the shared views
    assert {"mg", "mt", "mp_extra", "mp_intra"} <= set(d.distinct("functions", "omic"))
    assert "metaproteomics" in set(d.distinct("taxonomy", "source"))
    ao = taxonomy.across_omics(d, "genus", "Akkermansia", d.samples)
    assert len(ao["proteins mp_extra"]) == 29 and len(ao["Kraken2 mg"]) == 30
    v, unit = cpage.feature_values(d, "prot.genus.extra", "Akkermansia")
    assert len(v) == 29 and "protein abundance" in unit
    hits = search.find(d, "akkermans")
    assert "taxonomy" in set(hits["layer"]) and any("mp_" in k for k in hits["kind"])
    M = ppage.term_genera(d, "mp_intra", "kegg_module", "M00000", list(d.samples["sample_id"]))
    assert abs(M.sum(axis=1) - 1).max() < 1e-9 and set(M.columns) <= {"Bacteroides", "Blautia_A", "Akkermansia",
                                                                       "Faecalibacterium"}
    G = ppage.genus_terms(d, "mp_intra", "kegg_ko", "Bacteroides", list(d.samples["sample_id"]))
    assert len(G) and (G.max() <= 1 + 1e-9).all().all()
    assert overview.prot_tiles(d) is not None and "proteins mp_extra" in overview.sample_table(d).columns


def test_pfam_cog_functions(tmp_path):
    """--function-dbs with pfam and cog: Pfam accessions only (no names), COG ids, links, cohort default layers"""
    from impexplorer import cohort
    from impexplorer.app.links import url
    root = make_fixture.main(str(tmp_path), n=12)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out), "--threads", "1",
                 "--function-dbs", "kegg_ko,kegg_module,pfam,cog"])
    f = read_table(str(out), "functions")
    assert set(f[f["db"] == "pfam"]["feature"]) == {"PF00001", "PF00002", "PF00004", "PF00008", "PF00016"}
    assert set(f[f["db"] == "cog"]["feature"]) == {"COG0001", "COG0002", "COG0005", "COG0012"}
    assert url("pfam", "PF00001").startswith("https://www.ebi.ac.uk/interpro/") and "COG0005" in url("cog", "COG0005")
    names = tmp_path / "cog.def.tab"
    names.write_text("COG0001\tH\tGlutamate-1-semialdehyde aminotransferase\themL\n")
    assert cohort.main(["--data", str(out), "--permutations", "19", "--no-report", "--term-names", str(names),
                        "--model", "group"]) == 0
    t = read_table(str(out), "cohort_tests")
    assert {"pfam.mg", "pfam.mt", "cog.mg", "cog.mt"} <= set(t["layer"])
    assert t[t["feature"] == "COG0001"]["name"].iloc[0] == "Glutamate-1-semialdehyde aminotransferase"


def test_nmds_names_from_srna_config(tmp_path):
    """COHORT_NMDS of an sRNA-IMP config names sRNA sets: translated to the metagenome layers"""
    from impexplorer.cohort import settings
    cfg = tmp_path / "srna.config.sh"
    cfg.write_text('COHORT_NMDS="${COHORT_NMDS-genus,fn_kegg_pathway,mirna,rfam_family}"\n'
                   'COHORT_NMDS_STARTS="${COHORT_NMDS_STARTS-10}"\n')
    a = settings.parse(["--data", str(tmp_path), "--config", str(cfg)])
    assert a.nmds == "kraken.genus.mg,kegg_pathway.mg" and a.nmds_starts == 10
    assert settings.parse(["--data", str(tmp_path), "--config", str(cfg), "--nmds", "all"]).nmds == "all"


def test_beta_parallel_same_results():
    """beta step in worker processes = the same numbers as in one process (fixed seeds, no hash order)"""
    import numpy as np
    from impexplorer.cohort.engine import beta_layer, run_parallel
    rng = np.random.default_rng(0)
    ss = ["S%02d" % i for i in range(24)]
    grp = ["control", "case"] * 12
    blk = ["site_%d" % (i % 3) for i in range(24)]
    jobs = [{"key": "l%d" % k, "kind": "counts", "X": rng.random((24, 30)), "samples": ss, "group": grp,
             "block": blk, "groups": ["control", "case"], "block_col": "site",
             "comparisons": [("case vs control", "within", ss[1::2], ss[0::2])], "permutations": 99,
             "nmds": k == 0, "nmds_starts": 2} for k in range(3)]
    one = [beta_layer(j) for j in jobs]
    par = run_parallel(beta_layer, jobs, 2)
    for a, b in zip(one, par):
        assert a[1] == b[1] and a[2] == b[2]
        for x, y in zip(a[0], b[0]):
            pd.testing.assert_frame_equal(x, y)


def test_metadata_template_check_and_dictionary(tmp_path):
    """metadata template from a release, check of a table with typical problems, clean table, dictionary types
    in the cohort analysis (a 0/1/2 code becomes categorical)"""
    from impexplorer import metadata
    from impexplorer.cohort.data import Cohort
    from impexplorer.cohort.settings import parse
    root = make_fixture.main(str(tmp_path), n=12)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out)])
    assert metadata.main(["template", "--out", str(tmp_path / "md"), "--data", str(out)]) == 0
    dct = pd.read_csv(tmp_path / "md" / "metadata.dictionary.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert set(dct.loc[dct["column"] == "group", "allowed"].iloc[0].split("|")) == {"control", "case_a", "case_b"}
    tmpl = pd.read_csv(tmp_path / "md" / "metadata.template.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(tmpl) == 12 and tmpl["sex"].isin(["F", "M"]).all()
    # a filled-in table with problems
    md = tmpl[["sample_id", "group", "site", "sex", "age"]].copy()
    md["sex"] = md["sex"].replace({"F": "f"})                      # case only: warning, fixed
    md.loc[0, "age"] = "61,5"                                      # decimal comma: warning, read
    md.loc[1, "age"] = "unknown"                                   # missing code
    md.loc[2, "age"] = "sixty"                                     # not a number: error
    md["bristol_stool_scale"] = ["4"] * 11 + ["2.5"]               # not an integer: error
    md["smoking"] = ["0", "1", "2"] * 4                            # codes, categorical in the dictionary
    md = pd.concat([md, md.iloc[[3]]])                             # duplicated id: error
    p = tmp_path / "filled.tsv"
    md.to_csv(p, sep="\t", index=False)
    d2 = dct.copy()
    d2.loc[d2["column"] == "smoking", "allowed"] = "0|1|2"
    pd2 = tmp_path / "dict.tsv"
    d2.to_csv(pd2, sep="\t", index=False)
    rc = metadata.main(["check", "--metadata", str(p), "--dictionary", str(pd2), "--data", str(out),
                        "--report", str(tmp_path / "issues.tsv"), "--write-clean", str(tmp_path / "clean.tsv")])
    assert rc == 1
    iss = pd.read_csv(tmp_path / "issues.tsv", sep="\t", dtype=str, keep_default_na=False)
    msg = " | ".join(iss["level"] + " " + iss["column"] + " " + iss["message"])
    for want in ("ERROR sample_id 2 rows with a duplicated", "ERROR age 1 values are not numbers",
                 "WARN age 1 values with a decimal comma", "WARN sex", "ERROR bristol_stool_scale 1 values are not whole"):
        assert want in msg, (want, msg)
    clean = pd.read_csv(tmp_path / "clean.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert clean.loc[0, "age"] == "61.5" and clean.loc[1, "age"] == "" and set(clean["sex"]) <= {"F", "M"}
    # dictionary in the cohort analysis: smoking (0/1/2) categorical, age numeric
    a = parse(["--data", str(out), "--metadata", str(tmp_path / "clean.tsv"), "--dictionary", str(pd2)])
    C = Cohort(a)
    assert C.kinds["smoking"] == "categorical" and C.kinds["age"] == "numeric"
    a2 = parse(["--data", str(out), "--metadata", str(tmp_path / "clean.tsv")])
    assert Cohort(a2).kinds["smoking"] == "numeric"


def test_sample_qc(tmp_path):
    """imp-explorer qc: status per sample and layer (auto, manual), QC switch of the app per layer"""
    from impexplorer import proteomics, sampleqc
    root = make_fixture.main(str(tmp_path), n=30)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    meta = pd.read_csv(tmp_path / "metadata.tsv", sep="\t")
    make_prot_tables(str(tmp_path / "prot"), meta)
    assert proteomics.main(["--data", str(out), "--prot", str(tmp_path / "prot"), "--id-case", "upper"]) == 0
    ids = list(read_table(str(out), "samples")["sample_id"].astype(str))
    flags = tmp_path / "flags.tsv"
    pd.DataFrame({"sample_id": [ids[0], ids[1], ids[2], "NOPE"],
                  "layer": ["mt", "*", "mp_intra", "mg"],
                  "status": ["fail", "WARN", "PASS", "FAIL"],
                  "reason": ["low RNA quality (paper)", "outlier in all layers", "", "x"]}).to_csv(
        flags, sep="\t", index=False)
    assert sampleqc.main(["--data", str(out), "--flags", str(flags), "--min-mg-pairs", "1"]) == 0
    t = read_table(str(out), "sample_qc")
    assert set(t["layer"]) == {"mg", "mt", "mp_extra", "mp_intra"}
    assert len(t) == 30 * 4 and set(t["status"]) <= {"PASS", "WARN", "FAIL", "missing"}
    st = t.set_index(["sample_id", "layer"])["status"]
    assert st[(ids[0], "mt")] == "FAIL" and st[(ids[0], "mg")] == "PASS"
    assert all(st[(ids[1], ly)] == "WARN" for ly in ("mg", "mt", "mp_intra"))
    assert (t["status"] == "missing").sum() == 1                  # one sample without the extracellular fraction
    r = t.set_index(["sample_id", "layer"]).loc[(ids[0], "mt")]
    assert r["reasons"] == "low RNA quality (paper)" and r["source"].startswith("manual")
    man = read_manifest(str(out))["sample_qc"]
    assert man["counts"]["mt"]["FAIL"] == 1
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import overview, taxonomy
    from impexplorer.app.pages._common import selection
    app = create_app(str(out))
    d = app._imp_data
    assert d.qc_drop("mt", "all") == set() and d.qc_drop("mt", "nofail") == {ids[0]}
    assert d.qc_drop("mt", "pass") == {ids[0], ids[1]} and d.qc_drop("mg", "nofail") == set()
    s, _, _ = selection(d, "group", None, None, "nofail", "mt")
    assert len(s) == 29 and ids[0] not in set(s["sample_id"])
    s, _, _ = selection(d, "group", None, None, "nofail", "mg")
    assert len(s) == 30
    ao = taxonomy.across_omics(d, "genus", "Akkermansia", d.samples, "pass")
    assert len(ao["Kraken2 mt"]) == 28 and len(ao["Kraken2 mg"]) == 29
    fig, flagged = overview.qc_figure(d, d.samples, d.group_of("group"), {})
    assert len(fig.data) == 1 and len(flagged) == 5           # S02 in its 4 layers, S01 in mt
    for p in app._imp_pages:
        assert p.layout(d) is not None


def test_paper_model(tmp_path):
    """cohort --paper-model: ANOVA per term (= Wald F), variance explained, marginal PERMANOVA, per-layer QC"""
    import numpy as np
    from impexplorer import cohort, proteomics, sampleqc
    from impexplorer.cohort.paper import anova, permanova_margin
    from impexplorer.cohort.stats import design_matrix
    rng = np.random.default_rng(3)
    n = 40
    g = rng.choice(["A", "B", "C"], n)
    age = rng.normal(60, 8, n)
    y = rng.normal(size=n) + (g == "B") * 0.8 + 0.05 * age
    rows = [{"g": str(a_), "age": repr(float(b_))} for a_, b_ in zip(g, age)]
    X, _, owner, _ = design_matrix(rows, ["g", "age"], {"g": "categorical", "age": "numeric"}, {"g": "A"})
    tt, (dfr, ssr), sst = anova(X, owner, y[:, None])
    B = np.linalg.lstsq(X, y, rcond=None)[0]
    V = ssr[0] / dfr * np.linalg.inv(X.T @ X)
    idx = [j for j, o in enumerate(owner) if o == "g"]
    wald = B[idx] @ np.linalg.solve(V[np.ix_(idx, idx)], B[idx]) / 2
    assert abs((tt["g"][1][0] / 2) / (ssr[0] / dfr) - wald) < 1e-8
    out, _, _ = permanova_margin(np.abs(y[:, None] - y[None, :]), X, owner, 49)   # Euclidean on y = ANOVA
    assert abs(out[0][4] - wald) < 1e-8
    # on a release
    root = make_fixture.main(str(tmp_path), n=30)
    rel = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(rel), "--threads", "2"])
    meta = pd.read_csv(tmp_path / "metadata.tsv", sep="\t")
    make_prot_tables(str(tmp_path / "prot"), meta)
    proteomics.main(["--data", str(rel), "--prot", str(tmp_path / "prot"), "--id-case", "upper"])
    flags = tmp_path / "flags.tsv"
    pd.DataFrame({"sample_id": ["S01", "S02"], "layer": ["mt", "mp_intra"], "status": ["FAIL", "FAIL"],
                  "reason": ["x", "y"]}).to_csv(flags, sep="\t", index=False)
    sampleqc.main(["--data", str(rel), "--flags", str(flags)])
    rc = cohort.main(["--data", str(rel), "--group-order", "control,case_a,case_b", "--permutations", "49",
                      "--no-report", "--layers", "kraken.genus.mg,kraken.genus.mt,kegg_module.mg,prot.genus.intra",
                      "--paper-model", "group+site+age+sex+depth"])
    assert rc == 0
    A = read_table(str(rel), "cohort_paper_anova")
    P = read_table(str(rel), "cohort_paper_permanova")
    Vt = read_table(str(rel), "cohort_paper_variance")
    assert {"kraken.genus.mg", "kraken.genus.mt", "kegg_module.mg", "prot.genus.intra"} <= set(A["layer"])
    assert {"shannon", "pielou", "feature"} <= set(A["analysis"])
    assert {"group", "site", "age", "sex", "depth", "(residual)"} <= set(A["term"])
    n_of = A.groupby("layer")["n"].max()
    assert n_of["kraken.genus.mg"] == 30 and n_of["kraken.genus.mt"] == 29 and n_of["prot.genus.intra"] == 29
    f = A[(A["layer"] == "kraken.genus.mg") & (A["analysis"] == "feature")]
    assert f["r2"].between(0, 1).all() and len(f["feature"].unique()) == 10
    assert f[f["term"] != "(residual)"]["q"].notna().all() and f[f["term"] == "(residual)"]["p"].isna().all()
    p = P[P["layer"] == "kraken.genus.mg"].set_index("term")
    assert p.loc["group", "distance"] == "Bray-Curtis" and 0 < p.loc["group", "r2"] < 1
    assert P[P["layer"] == "prot.genus.intra"]["distance"].iloc[0] == "Euclidean (CLR)"
    v = Vt[Vt["layer"] == "kraken.genus.mg"].set_index("term")
    assert list(Vt[Vt["layer"] == "kraken.genus.mg"]["term"])[:5] == ["group", "site", "age", "sex", "depth"]
    assert v.loc["(residual)", "r2_beta"] > 0.3
    assert read_manifest(str(rel))["cohort"]["paper"]["model"] == "group+site+age+sex+depth"
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import variance
    app = create_app(str(rel))
    d = app._imp_data
    assert "Variance" in [p_.name for p_ in app._imp_pages]
    assert variance.terms(d) == ["group", "site", "age", "sex", "depth"]
    vt = variance.table(d, [])
    for m, _, _ in variance.MEASURES:
        # a measure without values (e.g. Jaccard on a fixture where every taxon is in every sample) gives an empty
        # figure
        want = 1 if vt[vt["term"].isin(variance.terms(d))][m].notna().any() else 0
        assert len(variance.heatmap(d, vt, m, variance.terms(d)).data) == want
        assert len(variance.ranking(vt, m, variance.terms(d)).data) >= (2 if want else 0)
    assert len(variance.unexplained(d, vt, "r2_beta").data[0].x) == 4
    s_, hits = variance.sig_features(d, "kraken.genus.mg", "group", 0.1)
    assert set(s_["term"]) == {"group", "site", "age", "sex", "depth"} and len(hits) == 10
    assert variance.layout(d) is not None


def test_concordance(tmp_path):
    """cohort --concordance: presence, Shannon correlation, Mantel and feature correlations between layers"""
    import numpy as np
    from impexplorer import cohort, proteomics
    from impexplorer.cohort.concord import feature_cor, mantel, parse
    from impexplorer.cohort.stats import bray_curtis
    rng = np.random.default_rng(1)
    X = rng.random((25, 12))
    D = bray_curtis(X / X.sum(1, keepdims=True))
    r, p = mantel(D, D, 99)
    assert abs(r - 1) < 1e-9 and p == 0.01
    r, p = mantel(D, bray_curtis(rng.random((25, 12))), 99)
    assert abs(r) < 0.3 and p > 0.05
    A = pd.DataFrame(X, columns=list("abcdefghijkl"))
    fc = feature_cor(A, A * 3, 0.1)
    assert len(fc) == 12 and np.allclose(fc["rho"], 1)
    assert parse("auto")["pfam"][0] == "pfam.mg" and parse("g=a,b; f=c")["f"] == ["c"]
    root = make_fixture.main(str(tmp_path), n=30)
    rel = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(rel), "--threads", "2"])
    make_prot_tables(str(tmp_path / "prot"), pd.read_csv(tmp_path / "metadata.tsv", sep="\t"))
    proteomics.main(["--data", str(rel), "--prot", str(tmp_path / "prot"), "--id-case", "upper"])
    rc = cohort.main(["--data", str(rel), "--permutations", "49", "--no-report", "--layers", "kraken.genus.mg",
                      "--concordance", "genus=kraken.genus.mg,kraken.genus.mt,prot.genus.intra,prot.genus.extra"])
    assert rc == 0
    pr = read_table(str(rel), "cohort_concord_presence")
    assert set(pr["layer"]) == {"kraken.genus.mg", "kraken.genus.mt", "prot.genus.intra", "prot.genus.extra"}
    assert pr["prevalence"].between(0, 1).all() and (pr["samples"] <= pr["of"]).all()
    m = read_table(str(rel), "cohort_concord_mantel")
    assert len(m) == 6 and m["r"].between(-1, 1).all() and m["q"].notna().all()
    al = read_table(str(rel), "cohort_concord_alpha")
    assert len(al) == 6 and set(al["n"]) == {29, 30}
    fe = read_table(str(rel), "cohort_concord_features")
    assert {"Akkermansia"} <= set(fe["feature"]) and fe["rho"].between(-1, 1).all()
    assert read_manifest(str(rel))["cohort"]["concordance"].startswith("genus=")
    w = read_table(str(rel), "cohort_concord_within")
    assert len(w) and w["rho"].between(-1, 1).all() and set(w["layer_a"]) <= set(m["layer_a"])
    from impexplorer.cohort.concord import within
    P = pd.DataFrame(rng.random((20, 8)), columns=list("abcdefgh"))
    wv = within(P, P, 0.1)
    assert np.allclose(wv["rho"], 1) and (wv["rho_others"] < 1).all()
    try:
        import dash  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import concordance as cp
    app = create_app(str(rel))
    d = app._imp_data
    assert "Concordance" in [p_.name for p_ in app._imp_pages]
    keys = cp.layers_of(d, "genus")
    assert keys == ["kraken.genus.mg", "kraken.genus.mt", "prot.genus.intra", "prot.genus.extra"]
    assert len(cp.upset(d, "genus", keys).data) >= 5
    assert len(cp.top_features(d, "genus", keys).data) == 1
    assert len(cp.pair_matrix(d, "cohort_concord_mantel", "r", "genus", keys).data) == 1
    assert len(cp.within_fig(d, "genus").data) == 2
    assert len(cp.sparsity(d, "genus", keys).data) == 2 and len(cp.feature_summary(d, "genus", keys).data) == 2
    assert cp.layout(d) is not None


def test_fraction(tmp_path):
    """imp-explorer fraction: extracellular IMP3 runs (mg_ext) and reads remapped to the main assembly
    (mt_ext_remap) next to the main release; QC layers and cohort layers of the new omics"""
    import shutil
    from impexplorer import cohort, fraction, sampleqc
    root = make_fixture.main(str(tmp_path), n=24)
    rel = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(rel), "--threads", "2"])
    ext_mg, ext_mt = tmp_path / "imp_ext_mg", tmp_path / "imp_ext_mt"
    ids = sorted(read_table(str(rel), "samples")["sample_id"].astype(str))
    for i, sid in enumerate(ids[:20]):
        src = os.path.join(root, sorted(os.listdir(root))[i])
        shutil.copytree(src, ext_mg / sid)                                   # an IMP3 run of the fraction
        ann = ext_mt / sid / "remapping" / "annotation"                      # remapped reads only
        os.makedirs(ann)
        for f in os.listdir(os.path.join(src, "Analysis", "annotation")):
            if f.startswith("mt.mantis.") and ".counts.tsv" in f:
                shutil.copy(os.path.join(src, "Analysis", "annotation", f), ann / f)
    os.makedirs(ext_mg / "contigs")                                          # not a sample folder
    assert fraction.main(["--data", str(rel), "--imp-root", str(ext_mg), "--threads", "2"]) == 0
    assert fraction.main(["--data", str(rel), "--imp-root", str(ext_mt), "--remap-only", "--threads", "2"]) == 0
    assert fraction.main(["--data", str(rel), "--imp-root", str(ext_mg), "--threads", "2"]) == 0   # again: replaced
    tax = read_table(str(rel), "taxonomy")
    assert {"mg", "mt", "mg_ext", "mt_ext"} <= set(tax["omic"])
    fun = read_table(str(rel), "functions")
    assert {"mg", "mt", "mg_ext", "mt_ext", "mt_ext_remap"} <= set(fun["omic"])
    assert fun[fun["omic"] == "mt_ext_remap"]["sample_id"].nunique() == 20
    a = fun[(fun["omic"] == "mt_ext_remap") & (fun["sample_id"] == ids[0])].set_index(["db", "feature"])["reads"]
    b = fun[(fun["omic"] == "mt") & (fun["sample_id"] == ids[0])].set_index(["db", "feature"])["reads"]
    assert (a == b.reindex(a.index)).all()
    bins = read_table(str(rel), "bins")
    assert bins["bin_id"].is_unique and bins["bin_id"].str.contains(":ext:").sum() > 0
    s = read_table(str(rel), "samples")
    assert s["has_mg_ext"].sum() == 20 and s["has_mt_ext_remap"].sum() == 20 and len(s) == 24
    m = read_manifest(str(rel))["fractions"]
    assert m["mg_ext"]["label"] == "extracellular metagenome" and m["mt_ext_remap"]["samples"] == 20
    assert sampleqc.main(["--data", str(rel)]) == 0
    q = read_table(str(rel), "sample_qc")
    assert {"mg_ext", "mt_ext", "mt_ext_remap"} <= set(q["layer"])
    assert (q[q["layer"] == "mg_ext"]["status"] == "missing").sum() == 4
    rc = cohort.main(["--data", str(rel), "--permutations", "19", "--no-report", "--paper-model", "group+depth"])
    assert rc == 0
    st = read_manifest(str(rel))["cohort"]["layers"]
    assert st["kraken.genus.mg_ext"]["label"] == "Kraken2/Bracken genus, extracellular metagenome"
    assert st["kraken.genus.mg"]["label"] == "Kraken2/Bracken genus, intracellular metagenome"
    assert "kegg_ko.mt_ext_remap" in st and "kraken.genus.mt_ext_remap" not in st
    assert "has_mg_ext" not in read_manifest(str(rel))["cohort"]["covariates"]
    pv = read_table(str(rel), "cohort_paper_variance")
    assert "kraken.genus.mg_ext" in set(pv["layer"])
    # a whole layer flagged FAIL ('*' sample) and intra / extra per feature
    flags = tmp_path / "flags.tsv"
    flags.write_text("sample_id\tlayer\tstatus\treason\n*\tmt_ext_remap\tFAIL\tnot usable\n"
                     "%s\tmt_ext_remap\tWARN\tsingle sample overrides\n" % ids[1])
    assert sampleqc.main(["--data", str(rel), "--flags", str(flags)]) == 0
    q = read_table(str(rel), "sample_qc")
    x = q[q["layer"] == "mt_ext_remap"].set_index("sample_id")["status"]
    assert x[ids[0]] == "FAIL" and x[ids[1]] == "WARN" and x[ids[-1]] == "missing"
    rc = cohort.main(["--data", str(rel), "--permutations", "19", "--no-report", "--layers", "kraken.genus.mg",
                      "--fraction-pairs", "auto", "--concordance", "auto"])
    assert rc == 0
    sm = read_table(str(rel), "cohort_fraction_summary")
    assert ("kraken.genus.mg", "kraken.genus.mg_ext") in set(zip(sm["layer_a"], sm["layer_b"]))
    assert (sm["min_r"] == 0.5).all() and (sm["higher_in_a"] <= sm["higher_in_a_any"]).all()
    fd = read_table(str(rel), "cohort_fraction_diff")
    assert fd["rbc"].between(-1, 1).all() and fd["q"].between(0, 1).all()
    # same sample folders copied as the extracellular run: kraken genera identical -> no differences
    k = fd[fd["layer_b"] == "kraken.genus.mg_ext"]
    assert (k["q"] > 0.1).all()
    cm = read_table(str(rel), "cohort_concord_mantel")
    assert not any("mt_ext" in x for x in set(cm["layer_a"]) | set(cm["layer_b"]))


def test_wilcoxon_paired():
    import numpy as np
    from scipy.stats import wilcoxon
    from impexplorer.cohort.fracdiff import wilcoxon_paired
    rng = np.random.default_rng(3)
    D = np.round(rng.normal(0.3, 1, (40, 6)), 1)       # ties and zeros
    D[:5, 0] = 0
    wp, wm, n, z, p = wilcoxon_paired(D)
    for j in range(D.shape[1]):
        r = wilcoxon(D[:, j], zero_method="wilcox", correction=True, method="approx")
        assert abs(r.pvalue - p[j]) < 1e-10
        assert abs(min(wp[j], wm[j]) - r.statistic) < 1e-9


def test_kraken_db(tmp_path):
    """--kraken-db: export and fraction read a Kraken2 / Bracken rerun (bracken_<db>/<omic>/<omic>.combined.<rank>
    .bracken, domain = R1) instead of IMP3's output, also for a fraction without an IMP3 run (--remap-only)"""
    import glob
    import shutil
    from impexplorer import fraction
    db = "k2_gtdb_test"
    root = make_fixture.main(str(tmp_path), n=24)

    def rerun(base, omics, tag):
        for o in omics:
            for rc, x in (("G", "G"), ("P", "P"), ("S", "S"), ("D", "R1")):
                src = glob.glob(os.path.join(base, "Analysis", "taxonomy", "bracken", o, "%s.bracken*" % rc))
                d = os.path.join(base, "Analysis", "taxonomy", "bracken_%s" % db, o)
                os.makedirs(d, exist_ok=True)
                lines = ["name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\t"
                         "fraction_total_reads\n", "%sTaxon\t1\t%s\t10\t0\t10\t1.0\n" % (tag, x)]
                if src and rc == "G":
                    import gzip
                    op = gzip.open if src[0].endswith(".gz") else open
                    with op(src[0], "rt") as fh:
                        lines = [fh.readline()] + [tag + l for l in fh]
                for kind in ("combined", "pe"):
                    with open(os.path.join(d, "%s.%s.%s.bracken" % (o, kind, x)), "w") as fh:
                        fh.write("".join(lines) if kind == "combined" else lines[0])

    dirs = sorted(os.path.join(root, d) for d in os.listdir(root))
    for b in dirs:
        rerun(b, ("mg", "mt"), "re_")
    rel = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(rel), "--threads", "2",
                 "--kraken-db", db])
    tax = read_table(str(rel), "taxonomy")
    kr = tax[tax["source"] == "kraken2_bracken"]
    assert len(kr) and kr["taxon"].astype(str).str.startswith("re_").all()     # only the rerun, no IMP3 output
    assert set(kr["rank"]) >= {"genus", "domain"}
    assert read_manifest(str(rel))["sources"]["kraken_db"] == db
    # a fraction with remapped counts and a Kraken2 rerun only (single-end ext mt): taxonomy as mt_ext
    ext_mt = tmp_path / "imp_ext_mt"
    ids = sorted(read_table(str(rel), "samples")["sample_id"].astype(str))
    for i, sid in enumerate(ids[:20]):
        src = dirs[i]
        ann = ext_mt / sid / "remapping" / "annotation"
        os.makedirs(ann)
        for f in os.listdir(os.path.join(src, "Analysis", "annotation")):
            if f.startswith("mt.mantis.") and ".counts.tsv" in f:
                shutil.copy(os.path.join(src, "Analysis", "annotation", f), ann / f)
        os.makedirs(ext_mt / sid / "Analysis" / "taxonomy")
        shutil.copytree(os.path.join(src, "Analysis", "taxonomy", "bracken_%s" % db, "mt"),
                        ext_mt / sid / "Analysis" / "taxonomy" / ("bracken_%s" % db) / "mt")
        rerun(str(ext_mt / sid), (), "")
    assert fraction.main(["--data", str(rel), "--imp-root", str(ext_mt), "--remap-only", "--threads", "2"]) == 0
    tax = read_table(str(rel), "taxonomy")
    assert tax[tax["omic"] == "mt_ext"]["sample_id"].nunique() == 20
    fr = read_manifest(str(rel))["fractions"]
    assert fr["mt_ext"]["tables"] == ["taxonomy"] and fr["mt_ext"]["kraken_db"] == db
    assert "functions" in fr["mt_ext_remap"]["tables"]
    assert read_table(str(rel), "samples")["has_mt_ext"].sum() == 20


def test_contig_taxonomy(tmp_path):
    """--contig-taxonomy: mmseqs2 easy-taxonomy LCA of the contigs (GTDB), weighted by the reads on the contigs"""
    import gzip
    from impexplorer import fraction
    t = imp3._gtdb_names("d_Bacteria;p_Bacillota;c_Clostridia;o_Lachnospirales;f_Lachnospiraceae;g_Blautia A;"
                         "s_Blautia A sp000")
    assert t["genus"] == "Blautia_A" and t["species"] == "Blautia_A sp000" and t["domain"] == "Bacteria"
    assert imp3.match_contigs(["S1_merged_C01", "S1_merged_C02"], {"C01": 1, "C02": 2}) == \
        {"S1_merged_C01": "C01", "S1_merged_C02": "C02"}
    root = make_fixture.main(str(tmp_path), n=24)
    rel = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(rel), "--threads", "2"])
    ext = tmp_path / "imp_ext_mg"
    import shutil
    ids = sorted(read_table(str(rel), "samples")["sample_id"].astype(str))
    folders = sorted(os.listdir(root))
    for i, sid in enumerate(ids[:12]):
        shutil.copytree(os.path.join(root, folders[i]), ext / sid)
        rc = imp3.contig_reads(str(ext / sid), "mg")
        lca = ext / "contigs" / ("%sext" % sid)
        os.makedirs(lca)
        lines = []
        for j, c in enumerate(sorted(rc)):
            g = ("Blautia A", "Faecousia")[j % 2]
            lines.append("S%s_merged_%s\t1\tgenus\t%s\t1\t1\t1\t1.0\td_Bacteria;p_Bacillota;g_%s\n" % (sid, c, g, g))
        lines.append("S%s_merged_X\t0\tno rank\tunclassified\t1\t0\t0\t0.000\t\n" % sid)
        with open(lca / ("%sext.mg.GTDB_lca.tsv" % sid), "w") as fh:
            fh.write("".join(lines))
    assert fraction.main(["--data", str(rel), "--imp-root", str(ext), "--threads", "2", "--contig-taxonomy",
                          str(ext / "contigs" / "{folder}ext" / "{folder}ext.{omic}.GTDB_lca.tsv")]) == 0
    tax = read_table(str(rel), "taxonomy")
    ct = tax[tax["source"] == "mmseqs2_gtdb"]
    assert set(ct["omic"]) == {"mg_ext"} and ct["sample_id"].nunique() == 12
    g = ct[ct["rank"] == "genus"]
    assert set(g["taxon"]) == {"Blautia_A", "Faecousia"}
    s0 = ct[(ct["sample_id"] == ids[0]) & (ct["rank"] == "domain")]["reads"].sum()
    assert s0 == sum(v for v in imp3.contig_reads(str(ext / ids[0]), "mg").values())
    from impexplorer import cohort
    assert cohort.main(["--data", str(rel), "--permutations", "9", "--no-report", "--layers",
                        "kraken.genus.mg,contig.genus.mg_ext", "--contig-min-share", "0.3"]) == 0
    st = read_manifest(str(rel))["cohort"]
    assert st["layers"]["contig.genus.mg_ext"]["features"] <= 2 and st["contig_min_share"] == 0.3
    assert any("contig.genus.mg_ext:" in n and "taxa kept" in n for n in st["notes"])


def test_flags_spaces(tmp_path):
    """flags pasted into a terminal (tabs became spaces), blank lines, reasons with spaces"""
    from impexplorer.sampleqc import read_flags
    p = tmp_path / "f.tsv"
    p.write_text("sample_id\tlayer\tstatus\treason\nKPL16\tmetab.bile_acids\tFAIL\tmeasured twice\n\n"
                 "*   mt_ext   FAIL   extracellular mt: single-end, too shallow\n")
    f = read_flags(str(p))
    assert list(f["status"]) == ["FAIL", "FAIL"] and f["reason"].iloc[1].startswith("extracellular mt: single")
    assert f["sample_id"].iloc[1] == "*" and f["layer"].iloc[1] == "mt_ext"


def test_permanova_margin_vegan():
    """multivariable PERMANOVA as vegan::adonis2(by = "margin"): marginal SS, reduced-model permutations
    (checked on Euclidean distances of one variable, where it must equal type II ANOVA and Freedman-Lane)"""
    import numpy as np
    from impexplorer.cohort.stats import design_matrix, jaccard, permanova, permanova_margin
    rng = np.random.default_rng(7)
    n = 60
    g = np.repeat(["A", "B", "C"], 20)
    site = np.where(rng.random(n) < np.where(g == "A", 0.5, np.where(g == "B", 0.9, 0.1)), "K", "B")  # confounded
    age = rng.normal(50, 10, n)
    y = (g == "B") * 1.0 + (site == "K") * 0.8 + 0.03 * age + rng.normal(0, 1, n)
    rows = [{"g": a, "site": b, "age": c} for a, b, c in zip(g, site, age)]
    X, _, owner, _ = design_matrix(rows, ["g", "site", "age"], {"age": "numeric"})
    D = np.abs(y[:, None] - y[None, :])
    out, (df_res, ss_res), sst = permanova_margin(D, X, owner, perms=199, seed=3)
    H = X @ np.linalg.pinv(X) ; yc = y - y.mean()
    assert abs(sst - yc @ yc) < 1e-8 and abs(ss_res - y @ (np.eye(n) - H) @ y) < 1e-8
    perms_rng = np.random.default_rng(3)
    perms = [perms_rng.permutation(n) for _ in range(199)]
    for t, df, ss, r2, F, p in out:
        keep = [j for j, o in enumerate(owner) if o != t]
        Hr = X[:, keep] @ np.linalg.pinv(X[:, keep])
        ss2 = y @ (H - Hr) @ y                                        # type II SS of the term
        assert abs(ss - ss2) < 1e-8 and abs(F - (ss2 / df) / (ss_res / df_res)) < 1e-8
        yr = y - Hr @ y                                               # Freedman-Lane: permute reduced residuals
        ge = 0
        for pp in perms:
            ys = Hr @ y + yr[pp]
            ssp = ys @ (H - Hr) @ ys
            rsp = ys @ (np.eye(n) - H) @ ys
            ge += (ssp / df) / (rsp / df_res) >= F - 1e-12
        assert abs(p - (ge + 1) / 200) < 1e-12, (t, p, (ge + 1) / 200)
    # one term: the classic one-way PERMANOVA
    B = rng.random((30, 12))
    Db = np.array([[np.abs(a - b).sum() / (a + b).sum() for b in B] for a in B])
    lab = np.repeat(["x", "y", "z"], 10)
    F1, r21, _ = permanova(Db, lab, perms=9)
    rows1 = [{"grp": v} for v in lab]
    X1, _, own1, _ = design_matrix(rows1, ["grp"], {})
    o1, _, _ = permanova_margin(Db, X1, own1, perms=9)
    assert abs(F1 - o1[0][4]) < 1e-8 and abs(r21 - o1[0][3]) < 1e-8
    try:                                         # the app's wrappers (need the app's packages, e.g. dash)
        from impexplorer.app.stats import permanova as app_permanova, permanova_terms
    except ImportError:
        app_permanova = None
    if app_permanova is not None:
        F2, r22, _ = app_permanova(Db, lab, perms=9)
        assert abs(F1 - F2) < 1e-8 and abs(r21 - r22) < 1e-8
        t = permanova_terms(Db, {"grp": lab, "x": rng.normal(size=30)}, perms=19)
        assert list(t["term"]) == ["grp", "x", "(residual)", "(total)"] and abs(t["R2"].iloc[-1] - 1) < 1e-12
    # Jaccard (presence / absence) and the quantitative form
    P = np.array([[1, 0, 2, 0], [3, 1, 0, 0], [0, 0, 0, 0]], float)
    J = jaccard(P)
    assert abs(J[0, 1] - (1 - 1 / 3)) < 1e-12 and J[2, 2] == 0 and J[0, 2] == 1 and np.allclose(J, J.T)
    Jq = jaccard(P, binary=False)
    bc = np.abs(P[0] - P[1]).sum() / (P[0] + P[1]).sum()
    assert abs(Jq[0, 1] - 2 * bc / (1 + bc)) < 1e-12


def test_kegg_module_scores():
    from impexplorer import modules as M
    t = M.parse("(K00844,K12407) (K01810,K06859) K01803 ((K00134,K00150) K00927,K11389)")
    assert M.score(t, {"K00844", "K01810", "K01803", "K00134", "K00927"})[0] == 1.0
    assert M.score(t, {"K00844", "K01810", "K01803", "K11389"})[0] == 1.0          # the shorter alternative
    r = M.score(t, {"K00844", "K01810", "K01803", "K00134"})
    assert abs(r[0] - 0.8) < 1e-9 and r[2] == {"K00927"}
    r = M.score(M.parse("K00036 (K01057,K07404) K01690 (K01625,K17463)"), {"K00036", "K01057", "K01625"})
    assert abs(r[0] - 0.75) < 1e-9 and r[2] == {"K01690"}                           # as Mantis' M00008
    t = M.parse("K00001+K00002-K00003 -K00004+K00005 (K00006,--) M00002")
    assert t == ("and", [("and", [("ko", "K00001"), ("ko", "K00002")]), ("ko", "K00005"),
                         ("or", [("ko", "K00006"), ("none",)]), ("mod", "M00002")])
    res = M.score_all({"M00001": M.parse("K00001 M00002"), "M00002": M.parse("K00002+K00003")},
                      {"K00001", "K00002", "K00003"})
    assert res["M00001"][0] == 1.0 and "M00002" in res["M00001"][1]


def test_modules_layer(tmp_path):
    from impexplorer.cli import main as cli
    root, _ = build(tmp_path / "fx")
    rel = tmp_path / "rel"
    assert cli(["export", "--imp-root", str(root), "--out", str(rel), "--format", "tsv", "--threads", "1"]) == 0
    defs = tmp_path / "defs.tsv"
    defs.write_text("module\tname\tclass\tdefinition\n" + "".join(
        "%s\t%s\tfixture\t%s\n" % (m, n, d) for m, (n, d) in make_fixture.MODULE_DEFS.items()))
    assert cli(["modules", "--release", str(rel), "--imp-root", str(root), "--definitions", str(defs),
                "--format", "tsv", "--threads", "1"]) == 0
    m = read_table(str(rel), "modules")
    com = m[m["scope"] == "community"]
    assert set(com["module"]) == {"M00001", "M00002", "M00003"} and (m["source"] == "kegg").all()
    mag = m[m["scope"] == "bin"]
    bins = read_table(str(rel), "bins")
    assert set(mag["bin_id"]) <= set(bins["bin_id"]) and len(set(mag["bin_id"])) == len(bins)
    gl = mag.merge(bins[["bin_id", "genus"]], on="bin_id")
    even = {g[0] for i, g in enumerate(make_fixture.GENERA) if i % 2 == 0}
    m1 = gl[gl["module"] == "M00001"]
    assert set(m1.loc[m1["completeness"] == 1.0, "genus"]) <= even
    assert (gl.loc[gl["module"] == "M00002", "completeness"] == 1.0).all()           # K00134 path, not K00150
    m3 = gl[gl["module"] == "M00003"]
    assert ((m3["completeness"] - 2 / 3).abs() < 0.01).all() and (m3["missing"] == "K00001").all()
    info = read_table(str(rel), "module_info")
    assert set(info["module"]) == {"M00001", "M00002", "M00003"} and (info["class"] == "fixture").all()
    assert "modules" in read_manifest(str(rel))["tables"]
    # without definitions: Mantis' community scores
    assert cli(["modules", "--release", str(rel), "--imp-root", str(root), "--format", "tsv", "--threads", "1"]) == 0
    m0 = read_table(str(rel), "modules")
    assert (m0["scope"] == "community").all() and (m0["source"] == "mantis").all()
    assert cli(["modules", "--release", str(rel), "--imp-root", str(root), "--definitions", str(defs),
                "--format", "tsv", "--threads", "1"]) == 0
    # the app page: layout and callbacks run on the release (skipped without dash)
    try:
        import dash  # noqa: F401
        import duckdb  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import modules as page
    app = create_app(str(rel))
    assert "Modules" in [p.name for p in app._imp_pages]

    class Fake:
        fns = {}

        def callback(self, *outs, **kw):
            def deco(f):
                o = outs[0]
                self.fns["%s.%s" % (o.component_id, o.component_property)] = f
                return f
            return deco
    fk = Fake()
    page.register(fk, app._imp_data)
    assert page.layout(app._imp_data) is not None
    heat, tests, opts, first = fk.fns["mo-heat.figure"](0.25, "", "", [])
    assert first in {"M00001", "M00002", "M00003"} and len(opts) == 3
    box, carriers = fk.fns["mo-box.figure"]("M00001", "genus", ["high", "medium", "low"], 1.0, "", "", [])
    assert len(carriers.data) == 1 and carriers.data[0].z is not None
    sp = fk.fns["mo-species.figure"]("genus", ["high", "medium", "low"], 1.0, "", [])
    assert len(sp.data) == 1


def test_networks_layer(tmp_path):
    """imp-explorer networks: IMP-metabolic outputs (folder names in lower case) -> met_* tables of a release"""
    from impexplorer.cli import main as cli
    root, md = build(tmp_path / "fx")
    rel = tmp_path / "rel"
    assert cli(["export", "--imp-root", str(root), "--metadata", md, "--out", str(rel), "--format", "tsv",
                "--threads", "1"]) == 0
    sids = list(read_table(str(rel), "samples")["sample_id"])
    nets, mp, ref = tmp_path / "nets", tmp_path / "map", tmp_path / "refdb"
    for d in (nets, mp, ref):
        d.mkdir()
    rows, hubs, cov, com = [], [], [], []
    for i, s in enumerate(sids):
        for rset, k in (("specific", 1), ("all", 2), ("active", 1)):
            rows.append({"set": rset, "level": "community", "id": s.lower(), "sample_id": s.lower(),
                         "reactions": 100 * k + i, "metabolites": 90 * k, "components": 5, "giant_share": 0.8,
                         "mean_degree": 3.0, "clustering": 0.05, "mean_path_length": 5.0,
                         "scope_metabolites": 40 + i, "scope_reaction_share": 0.4})
            rows.append({"set": rset, "level": "bin", "id": s.lower() + ":bin.1", "sample_id": s.lower(),
                         "reactions": 50 * k, "metabolites": 40, "components": 3, "giant_share": 0.7,
                         "mean_degree": 2.9, "clustering": 0.03, "mean_path_length": 6.0,
                         "scope_metabolites": 20, "scope_reaction_share": 0.3})
            hubs.append({"set": rset, "level": "community", "id": s.lower(), "metabolite": "MNXM23@MNXD1",
                         "name": "pyruvate", "degree": 40, "betweenness": 0.1})
            cov.append({"sample_id": s.lower(), "community_reactions": 100, "in_mags": 90, "share_in_mags": 0.9,
                        "set": rset})
        for r in ["MNXR1", "MNXR2"] + (["MNXR3"] if i % 2 else []):
            com.append({"sample_id": s.lower(), "mnx_id": r, "n_genes": 1, "n_specific_genes": 1,
                        "mg_reads": 50 + 10 * i, "mt_reads": 20 + 7 * i * (r == "MNXR1"), "confidence": "specific",
                        "variants": 1})
    pd.DataFrame(rows).to_csv(nets / "topology.tsv.gz", sep="\t", index=False)
    pd.DataFrame([{"set": "active", "id": s.lower(), "mnx_id": "MNXR1", "degree": 4, "betweenness": 0.3,
                   "load": 0.075, "mta": 2.0, "keystone": i % 2 == 0} for i, s in enumerate(sids)]
                 ).to_csv(nets / "keystones.tsv.gz", sep="\t", index=False)
    pd.DataFrame(hubs).to_csv(nets / "hubs.tsv.gz", sep="\t", index=False)
    pd.DataFrame(cov).to_csv(nets / "mag_coverage.tsv.gz", sep="\t", index=False)
    pd.DataFrame([{"taxon": "Bacteroides uniformis", "rank": "species", "n_mags": 3, "pan": 100, "core": 80,
                   "accessory": 20, "rare": 0, "set": "specific"}]).to_csv(nets / "pan_summary.tsv.gz", sep="\t",
                                                                          index=False)
    pd.DataFrame(com).to_csv(mp / "community_reactions.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"sample_id": [s.lower() for s in sids], "genes": [100000 + 5000 * i for i in range(len(sids))]}
                 ).to_csv(mp / "stats.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"mnx_id": ["MNXR1", "MNXR2", "MNXR3"],
                  "equation": ["1 MNXM99@MNXD1 = 1 MNXM100@MNXD1", "1 MNXM100@MNXD1 = 1 MNXM101@MNXD1",
                               "1 MNXM99@MNXD2 = 1 MNXM99@MNXD1"], "ec_list": ["2.7.1.1", "5.3.1.9", ""]}
                 ).to_csv(ref / "reactions.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"mnx_id": ["MNXM99", "MNXM100", "MNXM101"], "name": ["D-glucose", "G6P", "F6P"]}
                 ).to_csv(ref / "metabolites.tsv.gz", sep="\t", index=False)
    act = tmp_path / "act"
    act.mkdir()
    pd.DataFrame([{"sample_id": s.lower(), "rank": "genus", "taxon": tx, "unit": "pathway", "feature": pw,
                   "name": "x", "n_genes": 3, "mg_reads": 40 + 10 * i + j, "mt_reads": 15 + 5 * i * (tx == "Blautia"),
                   "mg_tpm": 1.0, "mt_tpm": 1.0, "mta": 1.0}
                  for i, s in enumerate(sids) for j, (tx, pw) in enumerate(
                      [("Blautia", "map00010"), ("Blautia", "map00071"), ("Bacteroides", "map00010"),
                       ("Bacteroides", "map00500")])]).to_csv(act / "taxon_activity.tsv.gz", sep="\t", index=False)
    assert cli(["networks", "--data", str(rel), "--networks", str(nets), "--mapping", str(mp), "--refdb", str(ref),
                "--activity", str(act), "--id-case", "upper", "--format", "tsv"]) == 0
    assert set(read_table(str(rel), "met_taxon_activity")["sample_id"]) == set(sids)
    t = read_table(str(rel), "met_topology")
    assert set(t.loc[t["level"] == "community", "id"]) == set(sids)
    assert set(t.loc[t["level"] == "bin", "id"]) == {s + ":bin.1" for s in sids}
    assert set(read_table(str(rel), "met_community_reactions")["sample_id"]) == set(sids)
    eq = read_table(str(rel), "met_reactions").set_index("mnx_id")["equation"]
    assert eq["MNXR1"] == "1 D-glucose <=> 1 G6P" and eq["MNXR3"] == "1 D-glucose[e] <=> 1 D-glucose"
    assert "met_topology" in read_manifest(str(rel))["tables"]
    assert set(read_table(str(rel), "met_keystones")["id"]) == set(sids)
    assert set(read_table(str(rel), "met_stats")["sample_id"]) == set(sids)
    # cohort: reaction groups as layers (counts, mt/mg ratio) and network properties as metrics
    try:
        import scipy  # noqa: F401
    except ImportError:
        scipy = None
    if scipy is not None:
        from impexplorer.cohort.data import Cohort
        from impexplorer.cohort import settings
        a = settings.parse(["--data", str(rel), "--out", str(tmp_path / "coh"), "--group-col", "group",
                            "--layers", "met.reactions.mg,met.reactions.mt,ratio.met.reactions,met.taxon.mg,"
                                        "met.taxon.mt,ratio.met.taxon"])
        C = Cohort(a)
        C.load_layers(a.layers)
        assert {"met.reactions.mg", "met.reactions.mt", "ratio.met.reactions", "met.taxon.mg",
                "ratio.met.taxon"} <= set(C.layers)
        assert "Blautia | map00010 x" in C.layers["met.taxon.mg"].M.columns
        assert {"net_specific_reactions", "net_active_reactions", "net_all_share_in_mags"} <= set(C.metric_names)
    try:
        import dash  # noqa: F401
        import duckdb  # noqa: F401
    except ImportError:
        return
    from impexplorer.app import create_app
    from impexplorer.app.pages import networks as page
    app = create_app(str(rel))
    assert "Networks" in [p.name for p in app._imp_pages]

    class Fake:
        fns = {}

        def callback(self, *outs, **kw):
            def deco(f):
                self.fns["%s.%s" % (outs[0].component_id, outs[0].component_property)] = f
                return f
            return deco
    fk = Fake()
    page.register(fk, app._imp_data)
    assert page.layout(app._imp_data) is not None
    box, tab, size = fk.fns["nw-box.figure"]("specific", "reactions", "", "group", "", [])
    assert len(box.data) >= 2 and tab is not None and len(size.data) >= 2
    box2, tab2, _ = fk.fns["nw-box.figure"]("specific", "share_in_mags", "genes", "group", "", [])
    assert len(box2.data) >= 2
    rx = fk.fns["nw-rx.children"]("specific", 0.1, "group", "", [])
    assert rx is not None
    pan, pantab = fk.fns["nw-pan.figure"]("specific", "species")
    assert len(pan.data) == 1
    assert fk.fns["nw-hubs.children"]("specific", "", []) is not None
    assert [o["value"] for o in page.set_options(app._imp_data)] == ["specific", "all", "active"]
    assert fk.fns["nw-keys.children"]("active", "group", "", []) is not None


def test_mantis_module_layouts(tmp_path):
    """kegg_modules.tsv of other Mantis versions: other column names, completeness in %, unknown layout"""
    from impexplorer import modules as M
    d = tmp_path / "s" / M.MANTIS_DIR
    d.mkdir(parents=True)
    (d / "kegg_modules.tsv").write_text("Module\tName\tCompleteness (%)\tKOs\nM00001\tGlycolysis\t75\tK00844,K01810\n"
                                        "M00002\tcore\t100\tK00134\n")
    mm = M.mantis_modules(str(tmp_path / "s"))
    assert list(mm["module"]) == ["M00001", "M00002"] and list(mm["completeness"]) == [0.75, 1.0]
    assert mm["kos"].iloc[0] == "K00844 K01810"
    (d / "kegg_modules.tsv").write_text("a\tb\nx\ty\n")
    mm = M.mantis_modules(str(tmp_path / "s"))
    assert mm.empty and mm.attrs["columns"] == ["a", "b"]


def test_ratio_missing_without_gene_copies():
    # mt/mg ratio: missing where the feature has < 10 metagenome reads; compared only with >= --ratio-min-n per side
    import argparse
    import numpy as np
    from impexplorer.cohort.data import Cohort, Layer
    from impexplorer.cohort.engine import Analysis
    rng = np.random.default_rng(1)
    ss = ["S%02d" % i for i in range(40)]
    mg = pd.DataFrame(rng.integers(50, 200, (40, 4)), index=ss, columns=list("abcd")).astype(float)
    mt = mg * rng.uniform(0.5, 2, (40, 4))
    mg.loc[ss[:8], "c"] = 0                       # absent in 8 samples of group A
    mg.loc[ss[:15], "d"] = 0                      # present in only 5 of group A
    mt.loc[ss[:4], "c"] = 0
    C = Cohort.__new__(Cohort)
    C.a = argparse.Namespace(prevalence=0.1, ratio_min_n=10)
    Y = C.ratio(Layer("x.mg", "x", "mg", "counts", mg), Layer("x.mt", "x", "mt", "counts", mt))
    assert Y["c"].isna().sum() == 8 and Y["d"].isna().sum() == 15 and Y["a"].notna().all()

    class Stub:
        groups, ref, block = ["A", "B"], "B", ""
        group = staticmethod(lambda s: "A" if s < "S20" else "B")
        block_of = staticmethod(lambda s: "all")
    E = Analysis.__new__(Analysis)
    E.C, E.a = Stub(), C.a
    t = E.test_matrix(Y, ss, "ratio.x")
    w = t[t["kind"] != "kruskal"].set_index("feature")
    assert set(w.index) == {"a", "b", "c"}                     # d: 5 samples with a ratio in A < 10
    assert w.loc["c", "n_a"] == 12 and w.loc["a", "n_a"] == 20


def make_qc_release(out, seed=7):
    """synthetic release for the study checks: 20 participants x 2 visits, groups A / B, one mt library of P03
    swapped with P07 (mix-up), Delftia in the mt only (reagent RNA), Ralstonia and Faecalitalea depending on the mg
    flowcell, the mt plate confounded with the group, human reads in every profile, one mt library too shallow"""
    import numpy as np
    from impexplorer.release import write_table
    rng = np.random.default_rng(seed)
    os.makedirs(out, exist_ok=True)
    genera = ["Gen%02d" % i for i in range(60)]
    species = ["%s sp%d" % (g, j) for g in genera for j in range(5)]
    persons = ["P%02d" % i for i in range(20)]
    base = {}
    for p in persons:
        pick = rng.choice(len(species), 80, replace=False)
        base[p] = dict(zip([species[i] for i in pick], rng.lognormal(0, 1.5, 80)))
    rows, samples, qc = [], [], []
    for p in persons:
        grp = "A" if int(p[1:]) < 10 else "B"
        for v in (1, 2):
            sid = "%s_V%d" % (p, v)
            fc = rng.choice(["FC1", "FC2"])
            samples.append({"sample_id": sid, "imp_dir": os.path.join(out, "imp", sid), "has_mg": True, "has_mt": True,
                            "group": grp, "subject": p, "mg_flowcell": fc, "mt_plate": "plate_" + grp})
            for omic in ("mg", "mt"):
                src = "P07" if (sid == "P03_V1" and omic == "mt") else p
                prof = {s: a * rng.lognormal(0, 0.3) for s, a in base[src].items() if rng.random() > 0.1}
                tot = sum(prof.values())
                reads = {s: a / tot * 1e6 for s, a in prof.items()}
                if omic == "mt":
                    reads["Delftia acidovorans"] = 3e3
                    reads["Candida albicans"] = 400.0             # fungus: transcripts, little DNA
                    reads["Cucumis sativus"] = 400.0              # dietary plant RNA
                    if p != "P00":
                        reads["Megamonas funiformis"] = 300.0     # cross-talk from the carrier P00
                if p == "P00":
                    reads["Megamonas funiformis"] = 5e4           # gut resident of P00 (mg and mt, both visits)
                if omic == "mg" and fc == "FC2":
                    reads["Ralstonia pickettii"] = 2e3
                    reads["Faecalitalea cylindroides"] = 4e3
                reads["Homo sapiens"] = 5e4
                for s, r in reads.items():
                    rows.append((sid, omic, "species", s, r))
                gsum = {}
                for s, r in reads.items():
                    gsum[s.split(" ")[0]] = gsum.get(s.split(" ")[0], 0) + r
                for g, r in gsum.items():
                    rows.append((sid, omic, "genus", g, r))
                pairs = 1e6 if (sid == "P11_V2" and omic == "mt") else 2e7
                qc.append({"sample_id": sid, "omic": omic, "metric": "trimmed:pairs", "value": pairs})
    kdir = os.path.join(out, "imp", "P00_V1", "Analysis", "taxonomy", "kraken")
    os.makedirs(kdir, exist_ok=True)
    with open(os.path.join(kdir, "mt.kraken.report"), "w") as fh:
        for depth, rank, taxid, name in [(0, "R", 1, "root"), (1, "D", 2759, "Eukaryota"), (2, "K", 4751, "Fungi"),
                                         (4, "G", 5475, "Candida"), (2, "K", 33090, "Viridiplantae"),
                                         (5, "G", 3655, "Cucumis"), (1, "D", 2, "Bacteria"),
                                         (4, "G", 158846, "Megamonas"), (4, "G", 80865, "Delftia")]:
            fh.write("0.10\t100\t10\t%s\t%d\t%s%s\n" % (rank, taxid, "  " * depth, name))
    t = pd.DataFrame(rows, columns=["sample_id", "omic", "rank", "taxon", "reads"])
    t["source"] = "kraken2_bracken"
    t["taxid"] = 0
    t["rel_abundance"] = t["reads"] / t.groupby(["sample_id", "omic", "rank"])["reads"].transform("sum")
    write_table(t[["sample_id", "omic", "source", "rank", "taxon", "taxid", "reads", "rel_abundance"]], out,
                "taxonomy", "tsv")
    write_table(pd.DataFrame(samples), out, "samples", "tsv")
    write_table(pd.DataFrame(qc), out, "qc", "tsv")
    return out


def test_qc_checks(tmp_path):
    """imp-explorer qc study checks: MG-MT identity, contaminants, balance, confounding; flags in sample_qc"""
    from impexplorer import qcchecks, sampleqc
    out = make_qc_release(str(tmp_path / "rel"))
    assert sampleqc.main(["--data", out, "--participant", "subject", "--batch", "mg=mg_flowcell,mt=mt_plate",
                          "--format", "tsv"]) == 0
    idt = read_table(out, "qc_identity").set_index("sample_id")
    assert len(idt) == 40
    assert idt.loc["P03_V1", "category"] == "strong_check"
    assert idt.loc["P03_V1", "other_participant"] == "P07"
    assert idt.loc["P11_V2", "category"] == "not_assessable"
    ok = idt["category"].isin(["own_sample", "own_participant"])
    assert ok.sum() == 38
    assert not idt["own_best"].astype(str).str.contains("Homo").any()
    rules = read_table(out, "qc_contaminant_rules")
    st = rules.set_index(["omic", "genus"])["status"]
    assert st[("mt", "Delftia")] == "contaminant"
    assert rules.set_index(["omic", "genus"]).loc[("mt", "Delftia"), "rna_no_dna"]
    assert st[("mg", "Ralstonia")] == "contaminant"           # kit list + batch
    assert st[("mg", "Faecalitalea")] == "suspect"            # batch only
    assert "Homo" not in set(rules["genus"])
    assert st[("mt", "Candida")] == "suspect" and st[("mt", "Cucumis")] == "non_microbial"
    assert st[("mt", "Megamonas")] == "suspect"               # resident in P00: cross-talk, not reagent
    rr = rules.set_index(["omic", "genus"])
    assert rr.loc[("mt", "Candida"), "domain"] == "Eukaryota" and "eukaryote" in rr.loc[("mt", "Candida"), "rules"]
    assert rr.loc[("mt", "Megamonas"), "mg_resident"] >= 2
    assert not (st.drop([("mt", "Delftia"), ("mg", "Ralstonia"), ("mg", "Faecalitalea")], errors="ignore")
                == "contaminant").any()
    # --exempt: never a contaminant
    assert sampleqc.main(["--data", out, "--participant", "subject", "--exempt", "Delftia", "--format", "tsv"]) == 0
    st2 = read_table(out, "qc_contaminant_rules").set_index(["omic", "genus"])["status"]
    assert st2[("mt", "Delftia")] == "exempt"
    assert sampleqc.main(["--data", out, "--participant", "subject", "--batch", "mg=mg_flowcell,mt=mt_plate",
                          "--format", "tsv"]) == 0
    load = read_table(out, "qc_contaminant_load")
    assert set(load["omic"]) == {"mg", "mt"}
    assert (load[load["omic"] == "mt"]["share"] > 0).all()
    conf = read_table(out, "qc_confounding").set_index("batch")
    assert bool(conf.loc["mt_plate", "flag"]) and conf.loc["mt_plate", "cramers_v"] > 0.99
    assert not bool(conf.loc["mg_flowcell", "flag"])
    bal = read_table(out, "qc_balance")
    assert set(bal["unit"]) == {"participant"} and "mt_identity_margin" in set(bal["metric"])
    q = read_table(out, "sample_qc").set_index(["sample_id", "layer"])
    assert q.loc[("P03_V1", "mt"), "status"] == "FAIL" and "identity" in q.loc[("P03_V1", "mt"), "source"]
    assert q.loc[("P03_V1", "mg"), "status"] == "PASS"
    assert (q.xs("mt", level="layer")["status"] == "FAIL").sum() == 1
    assert qcchecks.contaminant_taxa(out) == {"mg": {"Ralstonia"}, "mt": {"Delftia"}}
    man = read_manifest(out)["sample_qc"]["checks"]
    assert man["identity"]["strong_check"] == 1 and man["contaminants"]["mt"] == ["Delftia"]
    # without participant ids: visits are other persons, the swapped library is still caught
    i2 = qcchecks.identity(qcchecks.profiles(out, "species")["mg"], qcchecks.profiles(out, "species")["mt"])
    assert i2.set_index("sample_id").loc["P03_V1", "category"] in ("check", "strong_check")
    # --no-checks: only the old rules
    assert sampleqc.main(["--data", out, "--no-checks", "--format", "tsv"]) == 0
    q = read_table(out, "sample_qc").set_index(["sample_id", "layer"])
    assert q.loc[("P03_V1", "mt"), "status"] == "PASS"


def test_qc_identity_sourmash(tmp_path):
    """--sourmash confirmation of the identity check: sketches of flagged mt, own mg, partner mg and controls;
    a confirmed swap stays FAIL, a strong check the reads do not support becomes WARN (sourmash itself faked)"""
    import gzip
    from impexplorer import qcchecks, sampleqc
    out = make_qc_release(str(tmp_path / "rel"))
    smp = read_table(out, "samples")
    dirs = dict(zip(smp["sample_id"].astype(str), smp["imp_dir"]))
    for sid, d in dirs.items():
        os.makedirs(os.path.join(d, "Preprocessing"), exist_ok=True)
        for o in ("mg", "mt"):
            with gzip.open(os.path.join(d, "Preprocessing", "%s.r1.preprocessed.fq.gz" % o), "wt") as fh:
                fh.write("@r\nACGT\n+\nIIII\n")
    sp = qcchecks.profiles(out, "species")
    ident = qcchecks.identity(sp["mg"], sp["mt"], dict(zip(smp["sample_id"], smp["subject"])),
                              qcchecks.qc_value(out, "mt", "trimmed:pairs"))
    sketched = []

    def fake_sketch(fq, sig, k, scaled):
        sketched.append(os.path.basename(sig))
        return sig

    def truth(sig):
        sid, o = os.path.basename(sig).split(".")[:2]
        return ("P07" if (sid == "P03_V1" and o == "mt") else sid.split("_")[0])

    def fake_contain(a, b):
        return 0.30 if truth(a) == truth(b) else 0.02

    t, sm = qcchecks.confirm_identity(ident, dirs, str(tmp_path / "sm"), threads=2, controls=3,
                                      sketch_fn=fake_sketch, contain_fn=fake_contain)
    r = t.set_index("sample_id").loc["P03_V1"]
    assert r["sm_verdict"] == "confirmed" and r["sm_other"] > r["sm_own"]
    assert sm["control_own_median"] == 0.30 and sm["control_cross_median"] == 0.02
    assert abs(r["sm_shift"] - 1.0) < 1e-9

    # Expobiome-like values: 0.21 own vs 0.37 other is below 2x, but 0.54 of the control gap (0.44 own, 0.14 cross)
    def expo(a, b):
        sa, oa = os.path.basename(a).split(".")[:2]
        sb = os.path.basename(b).split(".")[0]
        if sa == "P03_V1":
            return 0.37 if sb.startswith("P07") else 0.206
        return 0.442 if sa == sb else 0.136
    t3, _ = qcchecks.confirm_identity(ident, dirs, str(tmp_path / "sm"), controls=3, sketch_fn=fake_sketch,
                                      contain_fn=expo)
    r3 = t3.set_index("sample_id").loc["P03_V1"]
    assert r3["sm_verdict"] == "confirmed" and 0.5 < r3["sm_shift"] < 0.6
    assert "P03_V1.mt.k31.s1000.sig" in sketched and len(set(sketched)) <= 3 + 6
    q, _ = sampleqc.build(out, identity=t)
    assert q.set_index(["sample_id", "layer"]).loc[("P03_V1", "mt"), "status"] == "FAIL"
    # reads say it is the own library: the strong check becomes a WARN
    t2, _ = qcchecks.confirm_identity(ident, dirs, str(tmp_path / "sm"), controls=0, sketch_fn=fake_sketch,
                                      contain_fn=lambda a, b: 0.3 if os.path.basename(a).split(".")[0] ==
                                      os.path.basename(b).split(".")[0] else 0.02)
    assert t2.set_index("sample_id").loc["P03_V1", "sm_verdict"] == "not_confirmed"
    q2, _ = sampleqc.build(out, identity=t2)
    row = q2.set_index(["sample_id", "layer"]).loc[("P03_V1", "mt")]
    assert row["status"] == "WARN" and "not confirmed" in row["reasons"]
    # without sourmash installed the option is skipped, not an error
    if not qcchecks.sourmash_available():
        assert sampleqc.main(["--data", out, "--sourmash", "--format", "tsv"]) == 0


def test_qc_relative_imp_dirs(tmp_path):
    """releases exported with relative imp_dir (export --paths relative): qc finds the IMP3 folders with --imp-root,
    the root recorded in the manifest, or next to the release"""
    import json
    from impexplorer import qcchecks
    from impexplorer.release import write_table
    out = make_qc_release(str(tmp_path / "rel"))
    smp = read_table(out, "samples")
    root = os.path.join(out, "imp")
    smp["imp_dir"] = [os.path.relpath(p, root) for p in smp["imp_dir"]]
    write_table(smp, out, "samples", "tsv")
    d = qcchecks.imp_dirs(out, root)
    assert os.path.isdir(d["P00_V1"]) and qcchecks.lineage(out, ["Candida"], dirs=d) == {
        "Candida": ("Eukaryota", "Fungi")}
    assert not os.path.isdir(qcchecks.imp_dirs(out)["P00_V1"])          # parent of the release: not there
    with open(os.path.join(out, "manifest.json"), "w") as fh:
        json.dump({"sources": {"imp_root": root}}, fh)
    assert os.path.isdir(qcchecks.imp_dirs(out)["P00_V1"])


def test_parse_kreport_layouts(tmp_path):
    """Kraken2 reports with 6 columns and with --report-minimizer-data (8 columns), gzipped"""
    import gzip
    from impexplorer import qcchecks
    lines = [(0, "R", 1, "root"), (1, "D", 2759, "Eukaryota"), (2, "K", 33090, "Viridiplantae"),
             (5, "G", 3655, "Cucumis"), (1, "D", 2, "Bacteria"), (2, "K", 0, "Bacillati"),
             (4, "G", 158846, "Megamonas")]
    p6, p8 = str(tmp_path / "r6.report"), str(tmp_path / "r8.report.gz")
    with open(p6, "w") as fh:
        for d, r, t, n in lines:
            fh.write("0.10\t100\t10\t%s\t%d\t%s%s\n" % (r, t, "  " * d, n))
    with gzip.open(p8, "wt") as fh:
        for d, r, t, n in lines:
            fh.write("0.10\t100\t10\t5000\t3000\t%s\t%d\t%s%s\n" % (r, t, "  " * d, n))
    want = {"Cucumis": ("Eukaryota", "Viridiplantae"), "Megamonas": ("Bacteria", "Bacillati")}
    assert qcchecks.parse_kreport(p6, set(want)) == want
    assert qcchecks.parse_kreport(p8, set(want)) == want


def test_cohort_small_levels(tmp_path):
    """a model term with a level of < 3 samples: those samples are left out and the model is fitted (it used to be
    skipped for the whole layer), and the overview says which level was left out"""
    from impexplorer import cohort
    root = make_fixture.main(str(tmp_path), n=30)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    ids = ["S%02d" % i for i in range(1, 31)]
    pd.DataFrame({"sample_id": ids, "visit": ["M6" if i < 2 else ("M0" if i % 2 else "M3") for i in range(30)]}) \
        .to_csv(tmp_path / "visits.tsv", sep="\t", index=False)
    rc = cohort.main(["--data", str(out), "--metadata", str(tmp_path / "visits.tsv"), "--model", "visit+sex",
                      "--permutations", "9", "--nmds", "", "--layers", "kraken.genus.mg", "--no-report",
                      "--no-release-tables", "--out", str(tmp_path / "c")])
    assert rc == 0
    ov = pd.read_csv(tmp_path / "c" / "stats" / "cohort.models_overview.tsv", sep="\t")
    r = ov[(ov["model"] == "M1") & (ov["layer"] == "kraken.genus.mg")].iloc[0]
    assert r["features"] > 0 and "left out: visit = M6 (2 samples < 3)" in r.iloc[-1]


def test_cohort_missing_package_checked_first():
    from impexplorer.cohort import missing_packages
    import argparse
    assert isinstance(missing_packages(argparse.Namespace(no_report=True)), list)


def test_cohort_several_group_columns(tmp_path):
    """cohort --group-col group,subgroup: one analysis per column in <out>/<column>/, samples without a value in a
    column left out of its analysis, release tables with group_col, settings per column in the manifest"""
    from impexplorer import cohort
    root = make_fixture.main(str(tmp_path), n=30)
    out = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(out),
                 "--threads", "2"])
    meta = pd.read_csv(tmp_path / "metadata.tsv", sep="\t", dtype=str)
    idc = meta.columns[0]
    sub = pd.DataFrame({"sample_id": meta[idc],
                        "subgroup": ["early" if i % 2 else "late" if i % 3 else "" for i in range(len(meta))]})
    sub.to_csv(tmp_path / "subgroups.tsv", sep="\t", index=False)
    n_sub = int((sub["subgroup"] != "").sum())
    rc = cohort.main(["--data", str(out), "--metadata", str(tmp_path / "subgroups.tsv"),
                      "--group-col", "group,subgroup", "--group-order", "group:control,case_a,case_b; subgroup:late,early",
                      "--permutations", "9", "--nmds", "", "--layers", "kraken.genus.mg", "--no-report"])
    assert rc == 0
    c = out / "cohort"
    assert (c / "group" / "stats" / "cohort.feature_tests.tsv").exists()
    assert (c / "subgroup" / "stats" / "cohort.feature_tests.tsv").exists()
    man = read_manifest(str(out))
    assert set(man["cohort_designs"]) == {"group", "subgroup"} and man["cohort"]["group_col"] == "group"
    st = man["cohort_designs"]["subgroup"]
    assert st["groups"] == ["late", "early"] and st["reference"] == "late"
    assert st["kept"] <= n_sub and st["not_in_groups"] == len(sub) - n_sub - (st["samples"] - len(sub))
    ft = read_table(str(out), "cohort_tests")
    assert set(ft["group_col"]) == {"group", "subgroup"}
    assert any("early" in x for x in ft[ft["group_col"] == "subgroup"]["comparison"])
    assert not any("NA" in x.split(" vs ") for x in ft[ft["group_col"] == "subgroup"]["comparison"])


def test_qc_identity_libraries(tmp_path):
    """identity of the further libraries: mg_ext (species) and sRNA-Int (genus of the rRNA reads) profiles against
    every mg, and the mapping to the own assembly (ext remap, sRNA-IMP); flags in sample_qc of those layers"""
    import numpy as np
    from impexplorer import qcchecks, sampleqc
    from impexplorer.release import write_table
    out = make_qc_release(str(tmp_path / "rel"))
    rng = np.random.default_rng(3)
    tax = read_table(out, "taxonomy")
    smp = read_table(out, "samples")
    qc = read_table(out, "qc")
    mg = tax[tax["omic"] == "mg"]
    # mg_ext: a copy of the mg profiles with noise; P05_V1 gets the mg_ext of P09_V1 (mix-up)
    ext = []
    for sid in smp["sample_id"]:
        src = "P09_V1" if sid == "P05_V1" else sid
        x = mg[mg["sample_id"] == src].copy()
        x["sample_id"], x["omic"] = sid, "mg_ext"
        x["reads"] = x["reads"] * rng.lognormal(0, 0.3, len(x))
        ext.append(x)
    # sRNA-Int: genus profile of the rRNA reads; P12_V2 is the library of P15_V2
    feats, sq, ss = [], [], []
    for sid in smp["sample_id"]:
        src = "P15_V2" if sid == "P12_V2" else sid
        g = mg[(mg["sample_id"] == src) & (mg["rank"] == "genus")]
        r = g["reads"].values * rng.lognormal(0, 0.4, len(g))
        feats.append(pd.DataFrame({"sample_id": sid, "omic": "srna_int", "set": "genus", "feature": g["taxon"].values,
                                   "reads": r, "rel": r / r.sum()}))
        sq.append({"sample_id": sid, "omic": "srna_int", "metric": "assembly_mapped_fraction",
                   "value": 0.05 if sid == "P12_V2" else float(np.clip(rng.normal(0.45, 0.04), 0, 1))})
        ss.append({"sample_id": sid, "omic": "srna_int", "qc": "PASS"})
        qc.loc[len(qc)] = {"sample_id": sid, "omic": "mg_ext_remap", "metric": "mapped_fraction",
                           "value": 0.15 if sid == "P05_V1" else float(np.clip(rng.normal(0.8, 0.03), 0, 1))}
        qc.loc[len(qc)] = {"sample_id": sid, "omic": "mt", "metric": "mapped_fraction",
                           "value": float(np.clip(rng.normal(0.7, 0.03), 0, 1))}
    write_table(pd.concat([tax] + ext, ignore_index=True), out, "taxonomy", "tsv")
    smp["has_mg_ext"] = True
    write_table(smp, out, "samples", "tsv")
    write_table(qc, out, "qc", "tsv")
    write_table(pd.concat(feats, ignore_index=True), out, "srna_features", "tsv")
    write_table(pd.DataFrame(sq), out, "srna_qc", "tsv")
    write_table(pd.DataFrame(ss), out, "srna_samples", "tsv")
    assert sampleqc.main(["--data", out, "--participant", "subject", "--format", "tsv"]) == 0
    t = read_table(out, "qc_identity_libraries")
    t["map_low"] = t["map_low"].astype(str).str.lower().isin(("true", "1"))
    li = t.set_index(["library", "sample_id"])
    assert set(t["library"]) == {"mg_ext", "srna_int", "mt"}
    assert li.loc[("mg_ext", "P05_V1"), "category"] == "strong_check"
    assert li.loc[("mg_ext", "P05_V1"), "other_participant"] == "P09" and li.loc[("mg_ext", "P05_V1"), "map_low"]
    assert li.loc[("srna_int", "P12_V2"), "rank"] == "genus"
    assert li.loc[("srna_int", "P12_V2"), "category"] == "check"            # genus profile: never strong
    assert li.loc[("srna_int", "P12_V2"), "map_low"]
    ok = t[t["library"] == "mg_ext"]["category"].isin(["own_sample", "own_participant"]).sum()
    assert ok == 39
    assert t[t["library"] == "mt"]["category"].fillna("").eq("").all() and not t[t["library"] == "mt"]["map_low"].any()
    q = read_table(out, "sample_qc").set_index(["sample_id", "layer"])
    assert q.loc[("P05_V1", "mg_ext"), "status"] == "FAIL"
    assert q.loc[("P12_V2", "srna_int"), "status"] == "WARN" and "identity" in q.loc[("P12_V2", "srna_int"), "source"]
    assert q.loc[("P06_V1", "mg_ext"), "status"] == "PASS"
    man = read_manifest(out)["sample_qc"]["checks"]["identity_libraries"]
    assert man["mg_ext"]["strong_check"] == 1 and man["srna_int"]["map_low"] == 1


def test_fraction_remap_mapping(tmp_path):
    """imp-explorer fraction: remapping/Stats/<omic>/<omic>.flagstat.txt -> qc mapped_fraction of <omic>_ext_remap"""
    from impexplorer.fraction import remap_mapping
    d = tmp_path / "S01" / "remapping" / "Stats" / "mt"
    d.mkdir(parents=True)
    (d / "mt.flagstat.txt").write_text(
        "1000 + 0 in total (QC-passed reads + QC-failed reads)\n900 + 0 primary\n100 + 0 secondary\n"
        "0 + 0 supplementary\n0 + 0 duplicates\n0 + 0 primary duplicates\n700 + 0 mapped (70.00% : N/A)\n"
        "630 + 0 primary mapped (70.00% : N/A)\n")
    r = remap_mapping(str(tmp_path / "S01"), "S01", "ext").set_index("metric")["value"]
    assert abs(r["mapped_fraction"] - 0.7) < 1e-9 and r["flagstat:primary"] == 900


def test_fraction_remap_mapping_featurecounts(tmp_path):
    """older IMP3 remap runs without flagstat: featureCounts CDS summaries (paired + single) -> mapped_fraction"""
    from impexplorer.fraction import remap_mapping
    d = tmp_path / "S01" / "remapping" / "annotation"
    d.mkdir(parents=True)
    for kind, a, u, nf in (("paired", 600, 200, 100), ("single", 50, 40, 10)):
        (d / ("mg.ID.CDS.%s_counts.tsv.summary" % kind)).write_text(
            "Status\tmg.reads.%s.sorted.bam\nAssigned\t%d\nUnassigned_Unmapped\t%d\nUnassigned_NoFeatures\t%d\n"
            "Unassigned_Ambiguity\t0\n" % (kind, a, u, nf))
    (d / "mg.Name.CDS.paired_counts.tsv.summary").write_text("Status\tx\nAssigned\t1\nUnassigned_Unmapped\t999\n")
    r = remap_mapping(str(tmp_path / "S01"), "S01", "ext")
    assert set(r["omic"]) == {"mg_ext_remap"}
    r = r.set_index("metric")["value"]
    assert abs(r["mapped_fraction"] - (1 - 240 / 1000)) < 1e-9 and r["featurecounts:alignments"] == 1000



def test_contaminants_confounded_batch_and_unknown_lineage():
    """batch alone gives no suspect when the batch column is confounded with the group (Cramer's V >= 0.5); a
    rna_no_dna genus without a lineage (others have one) is a suspect, not a contaminant (could be a eukaryote)"""
    import numpy as np
    from impexplorer import qcchecks
    rng = np.random.default_rng(1)
    ids = ["S%02d" % i for i in range(40)]
    meta = pd.DataFrame({"group": ["A"] * 20 + ["B"] * 20,
                         "plate": (["p1"] * 15 + ["p2"] * 5) + (["p1"] * 5 + ["p2"] * 15)}, index=ids)
    mt = pd.DataFrame(rng.uniform(0.01, 0.02, (40, 3)), index=ids, columns=["Bacteroides", "Adlercreutzia", "Histomonas"])
    mt["Adlercreutzia"] = np.where(meta["plate"] == "p1", 0.05, 0.001) * rng.uniform(0.8, 1.2, 40)
    mg = mt.copy()
    mg["Histomonas"] = 0.0
    gen = {"mt": mt, "mg": mg}
    lin = {"Bacteroides": ("Bacteria", ""), "Adlercreutzia": ("Bacteria", "")}
    v = qcchecks.confounding(meta, "group", ["plate"]).set_index("batch")["cramers_v"]["plate"]
    assert v >= 0.5
    kw = dict(batch={"mt": "plate"}, group="group", kit=set(), lineage=lin)
    r0 = qcchecks.contaminants(gen, meta, **kw).query("omic == 'mt'").set_index("genus")
    r1 = qcchecks.contaminants(gen, meta, batch_v={"plate": v}, **kw).query("omic == 'mt'").set_index("genus")
    assert r0.loc["Adlercreutzia", "batch"] and r0.loc["Adlercreutzia", "status"] == "suspect"
    assert r1.loc["Adlercreutzia", "status"] == "" and "confounded" in r1.loc["Adlercreutzia", "rules"]
    assert r1.loc["Histomonas", "rna_no_dna"] and r1.loc["Histomonas", "status"] == "suspect"
    assert "lineage unknown" in r1.loc["Histomonas", "rules"]
    lin2 = {**lin, "Histomonas": ("Bacteria", "")}
    r2 = qcchecks.contaminants(gen, meta, batch_v={"plate": v}, **{**kw, "lineage": lin2}).set_index("genus")
    assert r2.loc["Histomonas", "status"] == "contaminant"


def test_lineage_targeted_reports(tmp_path):
    """a rare genus (a plant in two samples) not in the first reports: its lineage is read from a sample that has it"""
    from impexplorer import qcchecks
    dirs = {}
    for i in range(5):
        d = tmp_path / ("S%d" % i) / "Analysis" / "taxonomy" / "kraken"
        d.mkdir(parents=True)
        lines = [(0, "R", "root"), (1, "D", "Bacteria"), (4, "G", "Megamonas")]
        if i == 4:
            lines += [(1, "D", "Eukaryota"), (2, "K", "Viridiplantae"), (5, "G", "Oryza")]
        (d / "mt.kraken.report").write_text("".join("0.1\t10\t1\t%s\t1\t%s%s\n" % (r, "  " * k, n)
                                                    for k, r, n in lines))
        dirs["S%d" % i] = str(tmp_path / ("S%d" % i))
    assert "Oryza" not in qcchecks.lineage("", ["Megamonas", "Oryza"], max_reports=1, dirs=dirs)
    got = qcchecks.lineage("", ["Megamonas", "Oryza"], max_reports=1, dirs=dirs, where={"Oryza": ["S4"]})
    assert got["Oryza"] == ("Eukaryota", "Viridiplantae") and got["Megamonas"][0] == "Bacteria"


def test_write_release_mixed_types(tmp_path):
    """cohort tables of two designs where a column is numeric in one and object in the other (n_a): one type"""
    from impexplorer.cohort import write_release, RELEASE_TABLES
    from impexplorer.release import read_table
    os.makedirs(tmp_path / "rel")
    name, tab = next(iter(RELEASE_TABLES.items()))
    a = pd.DataFrame({"feature": ["x", "y"], "n_a": [3, 4]})
    b = pd.DataFrame({"feature": ["x", "y"], "n_a": [None, "5"]})
    write_release(str(tmp_path / "rel"), [("g2", {name: a}, {}), ("g4", {name: b}, {})])
    t = read_table(str(tmp_path / "rel"), tab)
    assert len(t) == 4 and set(t["group_col"]) == {"g2", "g4"}


def test_contig_taxonomy_imp3_auto(tmp_path):
    """export finds IMP3's own contig taxonomy (imp3 contigtax) without a pattern; 'none' switches it off; the
    classified shares of Analysis/taxonomy/mmseqs2/<ass>.mmseqs2.contig.stats.tsv go to the qc table"""
    import gzip
    root = make_fixture.main(str(tmp_path), n=6)
    folders = sorted(os.listdir(root))
    with_ct = folders[:3]
    for f in with_ct:
        base = os.path.join(root, f)
        ass = imp3.assembly_prefix(base)
        rc = imp3.contig_reads(base, "mg")
        d = os.path.join(base, "Analysis", "taxonomy", "mmseqs2")
        os.makedirs(d)
        with gzip.open(os.path.join(d, "%s.mmseqs2.contig.lca.tsv.gz" % ass), "wt") as fh:
            for j, c in enumerate(sorted(rc)):
                g = ("Blautia A", "Faecousia")[j % 2]
                fh.write("%s\t1\tgenus\t%s\t1\t1\t1\t1.0\td_Bacteria;p_Bacillota;g_%s\n" % (c, g, g))
        with open(os.path.join(d, "%s.mmseqs2.contig.stats.tsv" % ass), "w") as fh:
            fh.write("sample\tassembly\tlevel\tcontigs\tcontigs_pct\tbp\tbp_pct\n")
            fh.write("%s\t%s\tall\t10\t100.0\t1000\t100.0\n" % (f, ass))
            fh.write("%s\t%s\tclassified\t9\t90.0\t980\t98.0\n" % (f, ass))
            fh.write("%s\t%s\tgenus\t8\t80.0\t900\t90.0\n" % (f, ass))
    rel = tmp_path / "release"
    assert export.main(["--imp-root", root, "--out", str(rel), "--threads", "2"]) == 0
    tax = read_table(str(rel), "taxonomy")
    ct = tax[tax["source"] == "mmseqs2_gtdb"]
    assert ct["sample_id"].nunique() == 3 and set(ct["omic"]) <= {"mg", "mt"}
    assert set(ct[ct["rank"] == "genus"]["taxon"]) == {"Blautia_A", "Faecousia"}
    qc = read_table(str(rel), "qc")
    m = qc[qc["metric"] == "contigtax:classified:contigs_pct"]
    assert len(m) == 3 and set(m["value"].astype(float)) == {90.0}
    assert len(qc[qc["metric"] == "contigtax:genus:bp_pct"]) == 3
    assert read_manifest(str(rel))["sources"]["contig_taxonomy"] == "auto"
    rel2 = tmp_path / "release_none"
    assert export.main(["--imp-root", root, "--out", str(rel2), "--threads", "2", "--contig-taxonomy", "none"]) == 0
    assert (read_table(str(rel2), "taxonomy")["source"] == "mmseqs2_gtdb").sum() == 0


def _smorf_fixture(base, name, contigs, extra_seq="MKKLLV"):
    """an imp3 smorf output for a fixture sample: 4 smORFs on the first contigs (one with a Pfam pair, two GMSC
    families, one homolog), protein MAAAAA shared by all samples"""
    d = os.path.join(base, "Analysis", "smORF")
    os.makedirs(d, exist_ok=True)
    cols = ["smORF", "sample", "set", "found_by", "copies", "contig", "start", "end", "strand", "length_aa",
            "region", "start_status", "rbs_status", "rbs_motif", "rbs_spacer", "imp3_locus_tag", "status",
            "unique_peptides", "overlaps", "pfam", "gmsc_class", "gmsc_family", "gmsc_identity", "gmsc_coverage",
            "gmsc_quality", "gmsc_habitat", "gmsc_taxonomy", "gmsc_cdd", "mg_reads", "mt_reads", "support"]
    rows = [("1", "imp3", "PF00001,PF00002", "family", "GMSC10.90AA.000_000_001", "validated", "4.00", "2.00", "MG+MT"),
            ("2", "new", "", "family", "GMSC10.90AA.000_000_002", "predicted", "3.00", "0.00", "MG only"),
            ("3", "new", "", "homolog", "GMSC10.90AA.000_000_003", "predicted", "1.00", "0.00", "MG only"),
            ("4", "new", "", "", "", "predicted", "0.00", "0.00", "none")]
    seqs = {"1": "MAAAAA*", "2": extra_seq, "3": "MCCCCC", "4": "MDDDDD"}
    with open(os.path.join(d, "%s.smorf_table.tsv" % name), "w") as fh, \
            open(os.path.join(d, "%s.smorf.faa" % name), "w") as fa:
        fh.write("\t".join(cols) + "\n")
        for k, (i, st, pf, gc, gf, status, mg, mt, sup) in enumerate(rows):
            sid = "%s_smORF_%s" % (name, i)
            v = dict(smORF=sid, sample=name, set=st, contig=contigs[k], start="100", end="118", strand="+",
                     length_aa="6", status=status, unique_peptides="1" if status == "validated" else "0", pfam=pf,
                     gmsc_class=gc, gmsc_family=gf, gmsc_identity="95.0" if gc else "", mg_reads=mg, mt_reads=mt,
                     support=sup)
            fh.write("\t".join(v.get(c, "") for c in cols) + "\n")
            fa.write(">%s %s:100-118(+) set=%s\n%s\n" % (sid, contigs[k], st, seqs[i]))


def test_smorfs(tmp_path):
    """imp3 smorf output -> smorfs table (protein ids shared across samples, bin ids, numbers), functions rows
    smorf_gmsc_family (class family only) and smorf_pfam (domains split); --smorfs supported / none; fraction"""
    root = make_fixture.main(str(tmp_path), n=6)
    folders = sorted(os.listdir(root))
    for f in folders[:2]:
        base = os.path.join(root, f)
        c2b = imp3.contig2bin(base)
        binned = [c for c in sorted(c2b)][:2]
        unbinned = [c for c in sorted(imp3.contig_reads(base, "mg")) if c not in c2b][:2]
        _smorf_fixture(base, f, binned + unbinned)
    rel = tmp_path / "release"
    assert export.main(["--imp-root", root, "--out", str(rel), "--threads", "2", "--protein-prefix", "EXPO"]) == 0
    sm = read_table(str(rel), "smorfs")
    assert len(sm) == 8 and sm["sample_id"].nunique() == 2 and set(sm["fraction"].fillna("")) == {""}
    p1 = sm[sm["smorf_id"].str.endswith("_smORF_1")]["protein_id"]
    assert p1.nunique() == 1 and p1.iloc[0].startswith("EXPO_") and len(p1.iloc[0]) == 21
    assert p1.iloc[0] == imp3.protein_id("MAAAAA", "EXPO")                      # trailing * ignored
    assert sm["bin_id"].fillna("").astype(str).str.contains(":").sum() == 4
    assert pd.to_numeric(sm["mg_reads"]).sum() == 16
    fun = read_table(str(rel), "functions")
    fam = fun[fun["db"] == "smorf_gmsc_family"]
    assert set(fam["feature"]) == {"GMSC10.90AA.000_000_001", "GMSC10.90AA.000_000_002"}    # homolog left out
    assert set(fam[fam["omic"] == "mt"]["feature"]) == {"GMSC10.90AA.000_000_001"}
    pf = fun[(fun["db"] == "smorf_pfam") & (fun["omic"] == "mg")]
    assert set(pf["feature"]) == {"PF00001", "PF00002"} and set(pd.to_numeric(pf["reads"])) == {2.0}
    m = read_manifest(str(rel))
    assert m["sources"]["smorfs"] == "all" and m["sources"]["protein_prefix"] == "EXPO"
    rel2 = tmp_path / "release_sup"
    assert export.main(["--imp-root", root, "--out", str(rel2), "--threads", "2", "--smorfs", "supported"]) == 0
    sm2 = read_table(str(rel2), "smorfs")
    assert len(sm2) == 6 and "none" not in set(sm2["support"])
    assert len(read_table(str(rel2), "functions").query("db == 'smorf_pfam'")) == 8    # 2 samples x 2 domains x mg, mt
    rel3 = tmp_path / "release_none"
    assert export.main(["--imp-root", root, "--out", str(rel3), "--threads", "2", "--smorfs", "none"]) == 0
    assert len(read_table(str(rel3), "smorfs")) == 0
    # fraction with its own assembly: smORFs added with fraction 'ext', the main ones kept; a rerun replaces them
    from impexplorer import fraction
    import shutil
    ext = tmp_path / "imp_ext"
    ids = sorted(read_table(str(rel), "samples")["sample_id"].astype(str))
    for i, sid in enumerate(ids[:2]):
        shutil.copytree(os.path.join(root, folders[i]), ext / sid)
    for _ in range(2):
        assert fraction.main(["--data", str(rel), "--imp-root", str(ext), "--threads", "2"]) == 0
        sm = read_table(str(rel), "smorfs")
        assert (sm["fraction"].fillna("") == "").sum() == 8 and (sm["fraction"] == "ext").sum() == 8
        assert sm[sm["fraction"] == "ext"]["bin_id"].astype(str).str.contains(":ext:").sum() == 4
        assert sm[sm["fraction"] == "ext"]["protein_id"].str.startswith("EXPO_").all()


def test_spool(tmp_path):
    """tables written piece by piece (export, fraction): column order of the model, rows of all pieces, mixed types
    between pieces unified (int / float / text / empty), the temporary folder removed"""
    from impexplorer.release import parquet_ok
    from impexplorer.stream import Spool, iter_table
    a = pd.DataFrame({"sample_id": ["A", "A"], "omic": ["mg", "mg"], "db": ["kegg_ko"] * 2, "feature": ["K1", "K2"],
                      "reads": [1, 2]})
    b = pd.DataFrame({"reads": [2.5], "feature": [7], "db": ["pfam"], "omic": ["mt"], "sample_id": ["B"]})
    c = pd.DataFrame({"sample_id": ["C"], "omic": ["mg"], "db": [None], "feature": ["K3"], "reads": [None]})
    for fmt in ("tsv", "parquet"):
        if fmt == "parquet" and not parquet_ok():
            continue
        out = tmp_path / fmt
        with Spool(str(out), fmt) as sp:
            for df in (a, b, c, a.iloc[:0]):
                sp.add("functions", df)
            rows, path = sp.finish("functions")
            sp.add("qc", None)
            rows_qc, path_qc = sp.finish("qc")
            assert sp.omics["functions"] == {"mg", "mt"}
        assert rows == 4 and rows_qc == 0 and os.path.exists(path_qc)
        assert not [x for x in os.listdir(str(out)) if x.startswith(".spool_")]
        t = read_table(str(out), "functions")
        assert list(t.columns) == ["sample_id", "omic", "db", "feature", "reads"] and len(t) == 4
        assert sorted(t["feature"].astype(str)) == ["7", "K1", "K2", "K3"]
        assert abs(pd.to_numeric(t["reads"]).sum() - 5.5) < 1e-9
        assert sum(len(x) for x in iter_table(str(out), "functions", batch_rows=3)) == 4


def test_fraction_remap_bin_abundance(tmp_path):
    """imp-explorer fraction: remapping/Stats/<omic>/<omic>.bin_abundance.tsv -> bin_abundance of <omic>_ext_remap
    with the main run's bin ids, and the cohort layer mag.genus.<omic>_ext_remap"""
    import gzip
    from impexplorer import fraction
    root = make_fixture.main(str(tmp_path), n=6)
    rel = tmp_path / "release"
    export.main(["--imp-root", root, "--metadata", str(tmp_path / "metadata.tsv"), "--out", str(rel), "--threads", "1",
                 "--format", "tsv"])
    bins = read_table(str(rel), "bins")
    ext = tmp_path / "imp_ext_mt"
    for sid in sorted(bins["sample_id"].astype(str).unique())[:3]:
        own = sorted(bins.loc[bins["sample_id"].astype(str) == sid, "bin"].astype(str))[:2]
        d = ext / sid / "remapping" / "Stats" / "mt"
        d.mkdir(parents=True)
        with gzip.open(str(d / "mt.bin_abundance.tsv.gz"), "wt") as fh:
            fh.write("bin\tcontigs\tlength\treads\tshare_mapped\tmean_depth\n%s\t3\t10000\t600\t0.6\t5.5\n"
                     "unbinned\t9\t5000\t300\t0.3\t1.0\n%s\t1\t2000\t100\t0.1\t2.0\n" % (own[0], own[1]))
    assert fraction.main(["--data", str(rel), "--imp-root", str(ext), "--remap-only", "--threads", "1",
                          "--format", "tsv"]) == 0
    ab = read_table(str(rel), "bin_abundance")
    r = ab[ab["omic"] == "mt_ext_remap"]
    assert len(r) == 6 and r["sample_id"].nunique() == 3, r
    assert set(r["bin_id"]) <= set(bins["bin_id"]), "remap bins must be the main run's bins"
    one = r.iloc[0]
    assert abs(r["share_mapped"].groupby(r["sample_id"]).sum() - 0.7).max() < 1e-9
    big = r[r["reads"] == 600].iloc[0]
    assert abs(big["rpkm"] - 600 / 10 / (1000 / 1e6)) < 1e-6 and big["length_bp"] == 10000, big
    m = read_manifest(str(rel))["fractions"]["mt_ext_remap"]
    assert "bin_abundance" in m["tables"], m
    assert len(ab[ab["omic"] == "mg"]) > 0, "main bin abundance kept"
