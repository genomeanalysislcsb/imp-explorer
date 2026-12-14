"""Write large release tables piece by piece instead of holding every sample in memory (export, fraction).

A Spool collects the pieces of each table (one DataFrame per sample, or batches of an existing table) as files in a
temporary folder next to the release; finish() then writes each table once, reading one piece at a time:

  Parquet: one row group per piece; the column types are unified over all pieces first (the same column can be int in
           one sample and float or text in another, or empty), so every piece is cast to one schema.
  TSV.gz:  pieces appended under one header.

The peak memory of the main process is then about one piece (one sample's table), not the whole cohort.
"""
import gzip
import os
import shutil
import tempfile

import pandas as pd

from .model import TABLES
from .release import parquet_ok


class Spool:
    def __init__(self, outdir, fmt="auto"):
        self.outdir = outdir
        self.fmt = ("parquet" if parquet_ok() else "tsv") if fmt == "auto" else fmt
        os.makedirs(outdir, exist_ok=True)
        self.tmp = tempfile.mkdtemp(prefix=".spool_", dir=outdir)
        self.parts = {}            # table -> [piece file, ...]
        self.columns = {}          # table -> columns in first-seen order
        self.rows = {}             # table -> rows
        self.omics = {}            # table -> set of 'omic' values seen (manifest of fraction)

    def add(self, name, df):
        """add one piece of table `name` (written to the temporary folder, not kept in memory)"""
        if df is None or not len(df):
            return
        p = os.path.join(self.tmp, "%s.%06d.pkl" % (name, len(self.parts.get(name, []))))
        df.to_pickle(p)
        self.parts.setdefault(name, []).append(p)
        cols = self.columns.setdefault(name, [])
        cols += [c for c in df.columns if c not in cols]
        self.rows[name] = self.rows.get(name, 0) + len(df)
        if "omic" in df.columns:
            self.omics.setdefault(name, set()).update(df["omic"].astype(str).unique())

    def n(self, name):
        return self.rows.get(name, 0)

    def _order(self, name):
        base = TABLES.get(name, {}).get("columns", [])
        seen = self.columns.get(name, [])
        return [c for c in base if c in seen or not seen] + [c for c in seen if c not in base]

    def finish(self, name):
        """write table `name` into the release (replacing it) -> (rows, path)"""
        cols = self._order(name)
        ext = ".parquet" if self.fmt == "parquet" else ".tsv.gz"
        path = os.path.join(self.outdir, name + ext)
        part = path + ".part"
        parts = self.parts.get(name, [])
        if not parts:
            df = pd.DataFrame(columns=cols)
            if self.fmt == "parquet":
                df.to_parquet(part, index=False)
            else:
                df.to_csv(part, sep="\t", index=False, compression="gzip")
        elif self.fmt == "parquet":
            _parquet(parts, cols, part)
        else:
            with gzip.open(part, "wt", newline="") as fh:
                for i, p in enumerate(parts):
                    pd.read_pickle(p).reindex(columns=cols).to_csv(fh, sep="\t", index=False, header=(i == 0))
        os.replace(part, path)
        for old in (".parquet", ".tsv.gz", ".tsv"):       # the table in the other format, from an earlier run
            q = os.path.join(self.outdir, name + old)
            if old != ext and os.path.exists(q):
                os.remove(q)
        return self.n(name), path

    def close(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def _target_type(types):
    """one Arrow type for a column from the types of its pieces (null pieces left out)"""
    import pyarrow as pa
    ts = [t for t in types if not pa.types.is_null(t)]
    if not ts:
        return pa.null()
    if all(t == ts[0] for t in ts):
        return ts[0]
    if all(pa.types.is_integer(t) for t in ts):
        return pa.int64()
    if all(pa.types.is_integer(t) or pa.types.is_floating(t) or pa.types.is_boolean(t) for t in ts):
        return pa.float64()
    return pa.string()


def _arrow(df, cols):
    import pyarrow as pa
    return pa.Table.from_pandas(df.reindex(columns=cols), preserve_index=False)


def _parquet(parts, cols, path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    types = {c: [] for c in cols}
    for p in parts:                                   # pass 1: the column types of every piece
        sch = _arrow(pd.read_pickle(p), cols).schema
        for c in cols:
            types[c].append(sch.field(c).type)
    schema = pa.schema([(c, _target_type(types[c])) for c in cols])
    with pq.ParquetWriter(path, schema) as w:         # pass 2: cast and write, one piece at a time
        for p in parts:
            t = _arrow(pd.read_pickle(p), cols)
            arrays = []
            for c in cols:
                a = t.column(c)
                f = schema.field(c).type
                if a.type != f:
                    if pa.types.is_string(f) and not pa.types.is_null(a.type):
                        a = pa.chunked_array([x.cast(pa.string()) if not pa.types.is_dictionary(x.type)
                                              else x.dictionary_decode().cast(pa.string()) for x in a.chunks],
                                             type=pa.string())
                    else:
                        a = a.cast(f)
                arrays.append(a)
            w.write_table(pa.Table.from_arrays(arrays, schema=schema))


def iter_table(release, name, batch_rows=500000):
    """an existing release table in batches (DataFrames), without reading the whole file at once"""
    for ext in (".parquet", ".tsv.gz", ".tsv"):
        p = os.path.join(release, name + ext)
        if not os.path.exists(p):
            continue
        if ext == ".parquet":
            import pyarrow.parquet as pq
            f = pq.ParquetFile(p)
            for b in f.iter_batches(batch_size=batch_rows):
                yield b.to_pandas()
        else:
            for chunk in pd.read_csv(p, sep="\t", chunksize=batch_rows):
                yield chunk
        return
