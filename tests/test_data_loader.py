"""Tests for data loader module."""

from pathlib import Path

import pandas as pd
import pytest

from bioconvergence.core.data_loader import DataLoader
from bioconvergence.utils.exceptions import DataLoadError, ValidationError


def test_data_loader_initialization(create_test_files: dict[str, Path]) -> None:
    """Test DataLoader initialization."""
    loader = DataLoader(
        otu_table_path=create_test_files["otu_table"],
        mapping_file_path=create_test_files["mapping_file"],
        treatment_column="Treatment",
        treatment_groups=("Group1", "Group2"),
    )

    assert loader.otu_table_path == create_test_files["otu_table"]
    assert loader.mapping_file_path == create_test_files["mapping_file"]
    assert loader.treatment_column == "Treatment"
    assert loader.treatment_groups == ("Group1", "Group2")


def test_load_and_validate_success(create_test_files: dict[str, Path]) -> None:
    """Test successful data loading and validation."""
    loader = DataLoader(
        otu_table_path=create_test_files["otu_table"],
        mapping_file_path=create_test_files["mapping_file"],
        treatment_column="Treatment",
        treatment_groups=("Group1", "Group2"),
    )

    processed = loader.load_and_validate()

    assert processed.otu_table is not None
    assert processed.metadata is not None
    assert len(processed.otu_table.columns) == 6  # 6 samples
    assert len(processed.metadata) == 6  # 6 samples
    assert processed.treatment_column == "Treatment"
    assert processed.treatment_groups == ("Group1", "Group2")


def test_extract_taxonomy(mock_otu_table: pd.DataFrame) -> None:
    """Test taxonomy extraction."""
    loader = DataLoader(
        otu_table_path=Path("dummy.txt"),
        mapping_file_path=Path("dummy.txt"),
        treatment_column="Treatment",
        treatment_groups=("Group1", "Group2"),
    )

    taxonomy = loader._extract_taxonomy(mock_otu_table)

    assert taxonomy is not None
    assert len(taxonomy) == 5
    assert "taxonomy" not in mock_otu_table.columns


def test_align_samples(
    mock_otu_table: pd.DataFrame,
    mock_mapping_file: pd.DataFrame,
) -> None:
    """Test sample alignment."""
    loader = DataLoader(
        otu_table_path=Path("dummy.txt"),
        mapping_file_path=Path("dummy.txt"),
        treatment_column="Treatment",
        treatment_groups=("Group1", "Group2"),
    )

    # Remove taxonomy for this test
    if "taxonomy" in mock_otu_table.columns:
        mock_otu_table.drop(columns=["taxonomy"], inplace=True)

    aligned_otu, aligned_mapping = loader._align_samples(
        mock_otu_table, mock_mapping_file
    )

    assert len(aligned_otu.columns) == len(aligned_mapping)
    assert set(aligned_otu.columns) == set(aligned_mapping.index)


def test_prepare_for_r(
    create_test_files: dict[str, Path],
    tmp_path: Path,
) -> None:
    """Test R input file preparation."""
    loader = DataLoader(
        otu_table_path=create_test_files["otu_table"],
        mapping_file_path=create_test_files["mapping_file"],
        treatment_column="Treatment",
        treatment_groups=("Group1", "Group2"),
    )

    processed = loader.load_and_validate()
    output_dir = tmp_path / "r_files"

    otu_path, mapping_path = loader.prepare_for_r(processed, output_dir)

    assert otu_path.exists()
    assert mapping_path.exists()
    assert otu_path.suffix == ".txt"
    assert mapping_path.suffix == ".txt"


def test_invalid_treatment_column(create_test_files: dict[str, Path]) -> None:
    """Test validation failure with invalid treatment column."""
    loader = DataLoader(
        otu_table_path=create_test_files["otu_table"],
        mapping_file_path=create_test_files["mapping_file"],
        treatment_column="NonexistentColumn",
        treatment_groups=("Group1", "Group2"),
    )

    with pytest.raises(ValidationError, match="not found"):
        loader.load_and_validate()


def test_invalid_treatment_groups(create_test_files: dict[str, Path]) -> None:
    """Test validation failure with invalid treatment groups."""
    loader = DataLoader(
        otu_table_path=create_test_files["otu_table"],
        mapping_file_path=create_test_files["mapping_file"],
        treatment_column="Treatment",
        treatment_groups=("InvalidGroup1", "InvalidGroup2"),
    )

    with pytest.raises(ValidationError, match="not found"):
        loader.load_and_validate()


def test_nonexistent_files() -> None:
    """Test error handling for nonexistent files."""
    from bioconvergence.utils.file_io import read_otu_table

    with pytest.raises(DataLoadError, match="not found"):
        read_otu_table(Path("/nonexistent/file.txt"))
