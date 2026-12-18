"""Read CSV files as pandas up to version 3.0 read them (see src/tgrn_paper/NOTICE).

The original figure scripts ran with pandas 3.0.5. Its read_csv parses decimal numbers with
precise_xstrtod, which keeps at most 17 digits (leading zeros included). The result can differ from
the nearest double by one unit in the last place. Since pandas 3.1, read_csv returns the nearest
double. The community tables of the original figure build were also written from values that
pandas 3.0 had read. To get the same numbers, this stage reads its CSV inputs with read_csv() of
this module.

precise_xstrtod is the port of stage 17f (pandas, BSD 3-Clause, see LICENSE-pandas in this folder).
"""
from __future__ import annotations

import io
import math

import numpy as np
import pandas as pd

#: Powers of ten 1e0 to 1e308, as in precise_xstrtod of pandas.
_E = [float(f"1e{i}") for i in range(309)]


def precise_xstrtod(s: str) -> float:
    """A decimal number of a CSV file, read as the "high" float parser of pandas up to 3.0 reads it
    (precise_xstrtod of pandas/_libs/src/parser/tokenizer.c, the default of read_csv). It keeps at most 17
    digits, the leading zero included, then scales by a power of ten. The result can differ from the
    nearest double by one unit in the last place. The published table was read with this parser. Since
    pandas 3.1, read_csv reads the nearest double. Ported from pandas (BSD 3-Clause, see LICENSE-pandas).
    """
    p, n = 0, len(s)
    negative = p < n and s[p] == "-"
    if p < n and s[p] in "+-":
        p += 1
    number, exponent, num_digits, num_decimals, max_digits = 0.0, 0, 0, 0, 17
    while p < n and s[p].isdigit():
        if num_digits < max_digits:
            number = number * 10.0 + (ord(s[p]) - 48)
            num_digits += 1
        else:
            exponent += 1
        p += 1
    if p < n and s[p] == ".":
        p += 1
        while num_digits < max_digits and p < n and s[p].isdigit():
            number = number * 10.0 + (ord(s[p]) - 48)
            p, num_digits, num_decimals = p + 1, num_digits + 1, num_decimals + 1
        if num_digits >= max_digits:            # the extra decimal digits are dropped
            while p < n and s[p].isdigit():
                p += 1
        exponent -= num_decimals
    if num_digits == 0:
        raise ValueError(f"not a number: {s!r}")
    if negative:
        number = -number
    if p < n and s[p] in "eE":
        p += 1
        negative_exp = p < n and s[p] == "-"
        if p < n and s[p] in "+-":
            p += 1
        e = 0
        while p < n and s[p].isdigit():
            e = e * 10 + (ord(s[p]) - 48)
            p += 1
        exponent += -e if negative_exp else e
    if p != n or exponent > 308:
        raise ValueError(f"not a number in range: {s!r}")
    if exponent > 0:
        return number * _E[exponent]
    if exponent < -308:
        return 0.0 if exponent < -616 else number / _E[-308 - exponent] / _E[308]
    return number / _E[-exponent]


_NA = {"", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>",
       "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"}
_INF = {"inf": math.inf, "+inf": math.inf, "-inf": -math.inf, "infinity": math.inf, "+infinity": math.inf,
        "-infinity": -math.inf}


def legacy_float(s: str) -> float:
    """One CSV field as pandas 3.0 reads it into a float column."""
    if s in _NA:
        return math.nan
    low = s.strip().lower()
    if low in _INF:
        return _INF[low]
    return precise_xstrtod(s.strip())


def read_csv(path, **kw) -> pd.DataFrame:
    """pandas.read_csv, with the float columns parsed as pandas 3.0 parsed them. The other columns
    are those of pandas.read_csv. Not for index_col (the index is not parsed again)."""
    df = pd.read_csv(path, **kw)
    floats = [c for c in df.columns if df[c].dtype.kind == "f"]
    if not floats:
        return df
    kw2 = {k: v for k, v in kw.items() if k not in ("dtype", "converters", "na_values", "keep_default_na",
                                                     "float_precision")}
    if kw2.get("index_col") is not None:
        raise ValueError("legacy_csv.read_csv: index_col is not supported")
    if isinstance(path, io.StringIO):
        path.seek(0)
    s = pd.read_csv(path, dtype=str, keep_default_na=False, **kw2)
    for c in floats:
        df[c] = np.fromiter((legacy_float(v) for v in s[c].to_numpy()), dtype=float, count=len(s))
    return df


def roundtrip(df: pd.DataFrame, **to_csv_kw) -> pd.DataFrame:
    """The table written as CSV by pandas and read again with read_csv(): what a script of the
    original build saw when it read a table that an earlier script had written."""
    buf = io.StringIO()
    df.to_csv(buf, index=False, **to_csv_kw)
    buf.seek(0)
    return read_csv(buf)
