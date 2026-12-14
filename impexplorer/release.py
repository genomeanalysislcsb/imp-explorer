"""Release directory: one file per table (Parquet if pyarrow is installed, else TSV.gz) + manifest.json."""
import datetime
import importlib.metadata
import json
import os
import platform
import socket
import subprocess
import sys

import pandas as pd

from . import __version__
from .model import TABLES


def parquet_ok():
    try:
        import pyarrow  # noqa: F401
        return True
    except ImportError:
        return False


def write_table(df, outdir, name, fmt="auto"):
    fmt = ("parquet" if parquet_ok() else "tsv") if fmt == "auto" else fmt
    path = os.path.join(outdir, name + (".parquet" if fmt == "parquet" else ".tsv.gz"))
    if fmt == "parquet":
        df.to_parquet(path, index=False)
    else:
        df.to_csv(path, sep="\t", index=False, compression="gzip")
    return path


def read_table(release, name):
    for ext in (".parquet", ".tsv.gz", ".tsv"):
        p = os.path.join(release, name + ext)
        if os.path.exists(p):
            return pd.read_parquet(p) if ext == ".parquet" else pd.read_csv(p, sep="\t")
    return pd.DataFrame(columns=TABLES.get(name, {}).get("columns", []))


def table_path(release, name):
    for ext in (".parquet", ".tsv.gz", ".tsv"):
        p = os.path.join(release, name + ext)
        if os.path.exists(p):
            return p
    return None


PACKAGES = ("pandas", "numpy", "pyarrow", "scipy", "matplotlib", "dash", "dash-ag-grid", "plotly", "duckdb",
            "sourmash")


def code_commit():
    """git commit of the imp-explorer code that runs (with '-dirty' for local changes), or '' (installed package)"""
    d = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    try:
        c = subprocess.run(["git", "-C", d, "describe", "--always", "--dirty", "--abbrev=10"], stdout=subprocess.PIPE,
                           stderr=subprocess.DEVNULL, universal_newlines=True, timeout=10)
        return c.stdout.strip() if c.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError):
        return ""


def package_versions(names=PACKAGES):
    out = {}
    for n in names:
        try:
            out[n] = importlib.metadata.version(n)
        except importlib.metadata.PackageNotFoundError:
            pass
    return out


def provenance(argv=None):
    """which code made a result: imp-explorer version and commit, Python and package versions, command line"""
    return {"impexplorer": __version__, "commit": code_commit(), "python": platform.python_version(),
            "packages": package_versions(), "command": " ".join(["imp-explorer"] + list(sys.argv[1:] if argv is None
                                                                                       else argv)),
            "host": socket.gethostname(), "time": datetime.datetime.now().isoformat(timespec="seconds")}


def write_manifest(outdir, tables, study, sources, extra=None):
    m = {"release": os.path.basename(os.path.abspath(outdir)), "study": study,
         "created": datetime.datetime.now().isoformat(timespec="seconds"), "impexplorer": __version__,
         "provenance": provenance(),
         "tables": {k: {"rows": int(v if isinstance(v, int) else len(v)), "file": os.path.basename(p),
                        "doc": TABLES.get(k, {}).get("doc", "")}
                    for k, (v, p) in tables.items()},     # v: the table, or its number of rows
         "sources": sources}
    m.update(extra or {})
    with open(os.path.join(outdir, "manifest.json"), "w") as fh:
        json.dump(m, fh, indent=2)
    return m


def read_manifest(release):
    p = os.path.join(release, "manifest.json")
    return json.load(open(p)) if os.path.exists(p) else {}
