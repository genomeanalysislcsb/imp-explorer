"""imp-explorer command line: export | modules | cohort | srna | proteomics | metabolomics | run"""
import sys


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print("usage: imp-explorer {export,fraction,cohort,metadata,modules,networks,srna,proteomics,metabolomics,qc,run} ...\n  export  IMP3 outputs -> release tables\n"
              "  fraction  add a second fraction of the samples (e.g. extracellular IMP3 runs, remapped reads)\n"
              "  cohort  cohort analysis of a release (tables, PDF/HTML report, app page)\n"
              "  metadata  template (dictionary) for the sample metadata, and checks of a metadata table\n"
              "  modules  KEGG module completeness of the community (Mantis) and of every MAG\n"
              "  networks  add the metabolic networks of IMP-metabolic (topology, pan-reactomes, community reactions)\n"
              "  srna    add the results of an sRNA-IMP cohort analysis to a release (optional layer)\n"
              "  proteomics    add metaproteomics results (taxa / KEGG per fraction, protein catalogue) to a release\n"
              "  metabolomics  add metabolomics results (generic assay / feature / value tables) to a release\n"
              "  qc      QC status of every sample per layer (flags; manual exclusions, e.g. of a paper)\n"
              "  run     start the explorer on a release directory\n"
              "  doctor  versions, code commit and the optional packages each command needs")
        return 0
    cmd, rest = argv[0], argv[1:]
    if cmd == "doctor":
        return doctor()
    if cmd == "export":
        from .export import main as m
    elif cmd == "modules":
        from .modules import main as m
    elif cmd == "networks":
        from .networks import main as m
    elif cmd == "srna":
        from .srna import main as m
    elif cmd == "proteomics":
        from .proteomics import main as m
    elif cmd == "metabolomics":
        from .metabolomics import main as m
    elif cmd == "fraction":
        from .fraction import main as m
    elif cmd == "qc":
        from .sampleqc import main as m
    elif cmd == "metadata":
        from .metadata import main as m
    elif cmd == "cohort":
        from .cohort import main as m
    elif cmd == "run":
        from .app import main as m
    else:
        print("unknown command %s" % cmd, file=sys.stderr)
        return 1
    return m(rest)


NEEDS = {"export": ["pyarrow (Parquet; else TSV.gz)"], "cohort": ["scipy", "matplotlib (report; --no-report without)"],
         "qc": ["sourmash (only --sourmash)"], "metadata": ["openpyxl (only .xlsx)"],
         "run": ["dash", "dash-ag-grid", "plotly", "duckdb", "pyarrow", "scipy"]}


def doctor():
    """imp-explorer doctor: which code runs, and which optional packages each command finds"""
    import importlib.util
    from .release import provenance
    pv = provenance([])
    print("imp-explorer %s%s, Python %s on %s" % (pv["impexplorer"], " (commit %s)" % pv["commit"] if pv["commit"]
                                                 else "", pv["python"], pv["host"]))
    ok = True
    for cmd, pkgs in NEEDS.items():
        miss = [p for p in pkgs if importlib.util.find_spec(p.split()[0].replace("-", "_")) is None]
        ok &= not [p for p in miss if "(" not in p]
        print("  %-9s %s" % (cmd, "ok" if not miss else "missing: " + ", ".join(miss)))
    print("  packages: " + ", ".join("%s %s" % kv for kv in pv["packages"].items()))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
