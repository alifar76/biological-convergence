"""Pytest configuration and fixtures."""

from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from bioconvergence.config import BioConvergenceConfig


@pytest.fixture
def test_data_dir() -> Path:
    """Return path to test data directory."""
    return Path(__file__).parent / "test_data"


@pytest.fixture
def mock_otu_table() -> pd.DataFrame:
    """Create a mock OTU table for testing."""
    data = {
        "Sample1": [100, 50, 10, 0, 5],
        "Sample2": [110, 55, 12, 1, 6],
        "Sample3": [90, 45, 8, 0, 4],
        "Sample4": [10, 100, 50, 20, 2],
        "Sample5": [12, 110, 52, 22, 3],
        "Sample6": [8, 90, 48, 18, 1],
        "taxonomy": [
            "k__Bacteria; p__Firmicutes; c__Bacilli",
            "k__Bacteria; p__Bacteroidetes; c__Bacteroidia",
            "k__Bacteria; p__Proteobacteria; c__Gammaproteobacteria",
            "k__Bacteria; p__Actinobacteria; c__Actinobacteria",
            "k__Bacteria; p__Firmicutes; c__Clostridia",
        ],
    }
    df = pd.DataFrame(data, index=[f"OTU{i}" for i in range(1, 6)])
    return df


@pytest.fixture
def mock_mapping_file() -> pd.DataFrame:
    """Create a mock mapping file for testing."""
    data = {
        "Treatment": ["Group1", "Group1", "Group1", "Group2", "Group2", "Group2"],
        "Age": [25, 30, 28, 35, 40, 32],
        "Sex": ["M", "F", "M", "F", "M", "F"],
    }
    df = pd.DataFrame(
        data,
        index=[f"Sample{i}" for i in range(1, 7)],
    )
    df.index.name = "SampleID"
    return df


@pytest.fixture
def test_config(tmp_path: Path) -> BioConvergenceConfig:
    """Create a test configuration."""
    config = BioConvergenceConfig(
        output_dir=tmp_path / "output",
        n_cores=2,
        q_value_threshold=0.05,
        log_level="DEBUG",
        r_timeout=300,
    )
    return config


@pytest.fixture
def create_test_files(
    tmp_path: Path,
    mock_otu_table: pd.DataFrame,
    mock_mapping_file: pd.DataFrame,
) -> dict[str, Path]:
    """Create temporary test files."""
    # Create OTU table file
    otu_path = tmp_path / "otu_table.txt"
    with open(otu_path, "w") as f:
        f.write("# OTU table\n")
    mock_otu_table.to_csv(otu_path, sep="\t", mode="a")

    # Create mapping file
    mapping_path = tmp_path / "mapping.txt"
    mock_mapping_file.to_csv(mapping_path, sep="\t")

    return {
        "otu_table": otu_path,
        "mapping_file": mapping_path,
        "output_dir": tmp_path / "output",
    }


@pytest.fixture
def mock_three_model_results() -> pd.DataFrame:
    """Create mock three-model analysis results."""
    data = {
        "OTU_IDs": ["OTU1", "OTU2", "OTU3", "OTU4", "OTU5"],
        "Poiss_qval": [0.01, 0.02, 0.10, 0.30, 0.001],
        "NB_qval": [0.02, 0.03, 0.12, 0.25, 0.002],
        "ZINB_qval": [0.03, 0.04, 0.15, 0.20, 0.003],
        "bic.pois": [100.5, 105.2, 110.1, 95.3, 88.7],
        "bic.nb": [98.2, 103.5, 108.9, 93.1, 86.4],
        "bic.zinb": [99.1, 104.3, 109.5, 94.2, 87.5],
        "Group1_minus_Group2_mean": [50.0, -30.0, 10.0, -5.0, 40.0],
        "taxonomy": [
            "k__Bacteria; p__Firmicutes",
            "k__Bacteria; p__Bacteroidetes",
            "k__Bacteria; p__Proteobacteria",
            "k__Bacteria; p__Actinobacteria",
            "k__Bacteria; p__Firmicutes",
        ],
    }
    return pd.DataFrame(data)


@pytest.fixture
def mock_elastic_net_results() -> pd.DataFrame:
    """Create mock Elastic Net/Lasso results."""
    data = [
        ["Treatment", "Lasso", 0.5, "OTU1", "k__Bacteria; p__Firmicutes", "Group1"],
        ["Treatment", "EN_0.5", 0.3, "OTU1", "k__Bacteria; p__Firmicutes", "Group1"],
        ["Treatment", "Lasso", -0.4, "OTU2", "k__Bacteria; p__Bacteroidetes", "Group2"],
        ["Treatment", "Lasso", 0.6, "OTU5", "k__Bacteria; p__Firmicutes", "Group1"],
        ["Treatment", "EN_0.9", 0.2, "OTU5", "k__Bacteria; p__Firmicutes", "Group1"],
    ]
    df = pd.DataFrame(data)
    df.columns = ["comparison_id", "method", "coefficient", "otu_id", "taxonomy", "enriched_group"]
    return df


@pytest.fixture(autouse=True)
def reset_logging() -> None:
    """Reset logging configuration between tests."""
    import logging

    # Remove all handlers
    root_logger = logging.getLogger()
    for handler in root_logger.handlers[:]:
        root_logger.removeHandler(handler)

    # Reset level
    root_logger.setLevel(logging.WARNING)
