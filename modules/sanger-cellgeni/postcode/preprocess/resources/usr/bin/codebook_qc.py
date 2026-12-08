#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2025 Wellcome Sanger Institute

import pandas as pd
from starfish.core.codebook.codebook import Codebook
from starfish.types import Axes, Features
import numpy as np
import re


def channel_slots(channel_orders) -> dict:
    """Map image channel index (within a cycle) -> 0-based decoded channel.

    channel_orders[j] is the 1-based position of image channel j on the decoded
    channel axis; 0 drops the channel (e.g. DAPI/anchor). This is the single
    description of the channel layout: reorder_profile uses it for the profile
    and to_starfish_codebook for the codebook, so the two always agree.
    e.g. [0, 1, 2, 3, 4] -> {1: 0, 2: 1, 3: 2, 4: 3} (DAPI in channel 0 dropped)
         [1, 2, 3, 4]    -> {0: 0, 1: 1, 2: 2, 3: 3}
    """
    channel_orders = np.asarray(channel_orders, dtype=int)
    kept = np.flatnonzero(channel_orders)
    slots = {int(j): int(channel_orders[j]) - 1 for j in kept}
    assert sorted(slots.values()) == list(range(len(slots))), (
        f"channel_orders={channel_orders.tolist()} must number the kept channels "
        f"1..{len(slots)} exactly once"
    )
    return slots


def to_starfish_codebook(
    codebook: pd.DataFrame,
    target_col: str,
    code_col: str,
    is_merfish: bool = False,
    channel_orders: list = [0, 1, 2, 3, 4],
) -> Codebook:
    """Build a starfish Codebook from a tabular (gene, code, ...) codebook.

    ISS-like (Cartana) codes: digit d in round r selects image channel d of that
    cycle, i.e. the codebook column cycle{r}_channel{d}_* (what qc_codebook
    checks). It is mapped to the decoded channel through channel_orders, the same
    map used to reshape the profile, so there is no guessing whether codes are
    0- or 1-based: a Cartana codebook with DAPI in channel 0 and codes 1-4 uses
    the default [0, 1, 2, 3, 4]; a codebook without DAPI and codes 0-3 uses
    [1, 2, 3, 4].

    Readout (MERFISH-like) codes: one channel per round (round = readout), the
    digit is the presence value; channel_orders is not used here.
    """
    all_codes = codebook[code_col]
    all_codes_lengths = [len(str(code)) for code in all_codes]
    n_round = max(all_codes_lengths)
    assert len(set(all_codes_lengths)) == 1, (
        "All codes in the codebook must have the same length. "
        f"Found lengths: {set(all_codes_lengths)}"
    )
    if is_merfish:
        n_channel = 1
    else:
        slots = channel_slots(channel_orders)
        n_channel = len(slots)
    mappings = []
    for _, row in codebook.iterrows():
        mapping = {}
        mapping[Features.TARGET] = row[target_col]
        codeward = []
        for r, c in enumerate(str(row[code_col])):
            if is_merfish:
                # single channel per round; the digit itself is the presence value
                channel = 0
                code_value = c
            else:
                # digit selects which image channel is active this round; the
                # active channel is always marked present (1)
                if int(c) not in slots:
                    raise ValueError(
                        f"{row[target_col]}: code digit {c} in round {r + 1} points at "
                        f"image channel {c}, which channel_orders="
                        f"{np.asarray(channel_orders).tolist()} drops or does not have "
                        f"(kept image channels: {sorted(slots)})"
                    )
                channel = slots[int(c)]
                code_value = 1
            codeward.append(
                {
                    Axes.ROUND.value: r,
                    Axes.CH.value: channel,
                    Features.CODE_VALUE: code_value,
                }
            )
        mapping[Features.CODEWORD] = codeward
        mappings.append(mapping)
    return Codebook.from_code_array(mappings, n_round=n_round, n_channel=n_channel)


def filter_columns_by_regex(df: pd.DataFrame, pattern: str) -> pd.DataFrame:
    regex = re.compile(pattern)
    return df.loc[:, df.columns.to_series().apply(lambda x: bool(regex.match(x)))]


def load_tabular_codebook(codebook_path: str, codebook_code_col: str) -> pd.DataFrame:
    """
    Read codebook from a file.

    Args:
        codebook_path (str): A file path to the codebook.

    Returns:
        pd.DataFrame: A pandas DataFrame containing the codebook.
    """
    if codebook_path.endswith(".xlsx"):
        codebook = pd.read_excel(codebook_path, dtype={codebook_code_col: str})
    elif codebook_path.endswith(".csv"):
        codebook = pd.read_csv(codebook_path, dtype={codebook_code_col: str})
    elif codebook_path.endswith(".tsv"):
        codebook = pd.read_csv(codebook_path, sep="\t", dtype={codebook_code_col: str})
    else:
        raise ValueError("Codebook file must be in .xlsx, .csv or .tsv format")
    return codebook.dropna()
    # codebook.to_json(f"{Path(codebook_p).stem}.json")


def filter_columns_by_regex(df: pd.DataFrame, pattern: str) -> pd.DataFrame:
    regex = re.compile(pattern)
    return df.loc[:, df.columns.to_series().apply(lambda x: bool(regex.match(x)))]


def qc_codebook(
    codebook, code_col: str, coding_col_prefix: str = "cycle\d_channel\d_*"
):
    df = filter_columns_by_regex(codebook, coding_col_prefix).astype(int)
    _, n_code = df.shape
    if "channel" not in coding_col_prefix:
        for i, code in enumerate(codebook[code_col]):
            assert code == "".join(
                df.iloc[i, :].values.astype(str)
            ), "ISS-like Codebook is not consistent with the coding columns"
    else:
        for i, code in enumerate(codebook[code_col]):
            current_code = np.zeros(n_code, dtype=int)
            for j, char in enumerate(code):
                current_code[j * n_code // len(code) + int(char)] = 1
            assert "".join(df.iloc[i, :].values.astype(str)) == "".join(
                current_code.astype(str)
            ), "Merifish-like Codebook is not consistent with the coding columns"
