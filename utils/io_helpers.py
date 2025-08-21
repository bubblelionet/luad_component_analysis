import pandas as pd

def load_positions(positions_csv: str, has_header: bool, barcode_col: int, x_col: int, y_col: int):
    """Load positions file and return DataFrame with index=barcode and columns ['x','y']."""
    if has_header:
        df = pd.read_csv(positions_csv)
        # Assume user provided column names by index; coerce to names if needed
        columns = df.columns
        barcode_name = columns[barcode_col]
        x_name = columns[x_col]
        y_name = columns[y_col]
        out = df[[barcode_name, x_name, y_name]].copy()
        out.columns = ["barcode", "x", "y"]
    else:
        df = pd.read_csv(positions_csv, header=None)
        out = df[[barcode_col, x_col, y_col]].copy()
        out.columns = ["barcode", "x", "y"]
    out.set_index("barcode", inplace=True)
    return out
