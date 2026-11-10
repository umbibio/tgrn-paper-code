import numpy as np
import pandas as pd


def make_interval_labels(
    times: pd.Series,
    trange: tuple,
    window_width: float,
    n_frames: int,
    label_format="{:.1f}",
    col_suffix: str = "",
    word_separator: str = "_",
    units: str = "",
    periodic: bool = False,
) -> pd.DataFrame:
    tmin, tmax = trange
    stride = window_width / n_frames
    bins = np.arange(tmin, tmax + stride / 2, stride)
    n_groups = bins.size - 1

    labels_template = label_format + word_separator + label_format
    labels = np.array(
        [labels_template.format(i, j) for i, j in zip(bins[:-1], bins[1:])]
    )

    series: pd.Series = pd.cut(
        times.sort_values(), bins=bins, labels=labels, include_lowest=True
    )
    series.name = f"segment{col_suffix}"
    outs: list[pd.Series]
    outs = [
        pd.Series(
            index=series.index,
            name=f"interval{col_suffix}_{i + 1}",
            dtype=str,
        )
        for i in range(n_frames)
    ]
    for i in range(n_groups):
        if periodic:
            gr_lbls = labels[[(i + j) % n_groups for j in range(n_frames)]]
        else:
            gr_lbls = labels[i : i + n_frames]
        key = word_separator.join(gr_lbls)
        start, *_, end = key.split(word_separator)
        key = f"{word_separator}to{word_separator}".join(
            [f"{start}{units}", f"{end}{units}"]
        )
        outs[i % n_frames].loc[series.isin(gr_lbls)] = key

    df = pd.DataFrame([series] + outs).T.astype("category")

    return df
