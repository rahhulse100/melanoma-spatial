"""Readers that cope with how GEO depositors actually store Visium output."""
import os, re, gzip
import pandas as pd

NOHDR = ["barcode", "in_tissue", "array_row", "array_col",
         "pxl_row_in_fullres", "pxl_col_in_fullres"]
BARCODE = re.compile(r"^[ACGT]{8,}-\d+$")

def _is_parquet(path):
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rb") as f:
            return f.read(4) == b"PAR1"
    except OSError:
        return False

def read_positions(path):
    """Return a DataFrame indexed by barcode with array_row / array_col."""
    if _is_parquet(path):
        if path.endswith(".gz"):
            import shutil, tempfile
            with gzip.open(path, "rb") as fin, tempfile.NamedTemporaryFile(
                    suffix=".parquet", delete=False) as fout:
                shutil.copyfileobj(fin, fout); tmp = fout.name
            try:
                df = pd.read_parquet(tmp)
            finally:
                os.unlink(tmp)
        else:
            df = pd.read_parquet(path)
    else:
        df = pd.read_csv(path)
        if BARCODE.match(str(df.columns[0])):          # header row was data
            df = pd.read_csv(path, header=None, names=NOHDR)
    df.columns = [str(c).strip().lower() for c in df.columns]
    bc = next((c for c in df.columns if c in ("barcode", "barcodes")), df.columns[0])
    df = df.set_index(bc)
    df.index = df.index.astype(str)
    need = [c for c in ("array_row", "array_col") if c in df.columns]
    if len(need) != 2:
        raise ValueError(f"no array_row/array_col in positions ({list(df.columns)[:8]})")
    return df

def grid_kind(pos):
    """'hex' for standard Visium, 'square' for HD-style bin grids."""
    rows = pos["array_row"].astype(int); cols = pos["array_col"].astype(int)
    span_r = rows.max() - rows.min() + 1
    span_c = cols.max() - cols.min() + 1
    # standard Visium is 78 rows x 128 cols with odd/even column offset
    parity = (rows + cols) % 2
    one_parity = parity.nunique() == 1
    if one_parity and span_c > span_r:
        return "hex"
    if span_r > 200 or span_c > 200:
        return "square"
    return "hex" if one_parity else "square"
