import numpy as np
import pandas as pd
import pytest

from src.evaluation.simulate import TOOLS, simulate_dataset


@pytest.fixture(scope="session")
def sim():
    return simulate_dataset(n_genomes=9, contigs_per_genome=40, seed=7)


@pytest.fixture
def tools():
    return list(TOOLS)


def make_df(rows, tools=TOOLS, **extra):
    """rows: list of tuples of bin labels (None = unassigned) per tool."""
    df = pd.DataFrame(rows, columns=list(tools))
    df.insert(0, "contig_id", [f"c{i}" for i in range(len(df))])
    for k, v in extra.items():
        df[k] = v
    return df
