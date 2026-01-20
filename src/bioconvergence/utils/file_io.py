"""File I/O utilities for BioConvergence."""

from pathlib import Path
from typing import Any

import pandas as pd

from bioconvergence.utils.exceptions import DataLoadError
from bioconvergence.utils.logging_config import get_logger

logger = get_logger(__name__)


def read_otu_table(file_path: Path) -> pd.DataFrame:
    """Read OTU table from various formats.

    Supports:
    - QIIME 1.x tab-delimited format
    - BIOM format (JSON and HDF5)

    Args:
        file_path: Path to the OTU table file

    Returns:
        DataFrame with OTUs as rows and samples as columns

    Raises:
        DataLoadError: If file cannot be read or is in invalid format
    """
    logger.info(f"Reading OTU table from {file_path}")

    if not file_path.exists():
        raise DataLoadError(f"OTU table file not found: {file_path}")

    try:
        # Try BIOM format first
        if file_path.suffix in [".biom", ".hdf5", ".h5"]:
            return _read_biom_table(file_path)

        # Fall back to tab-delimited format
        return _read_tsv_otu_table(file_path)

    except Exception as e:
        raise DataLoadError(f"Failed to read OTU table from {file_path}: {e}") from e


def _read_biom_table(file_path: Path) -> pd.DataFrame:
    """Read BIOM format OTU table."""
    try:
        from biom import load_table

        table = load_table(str(file_path))
        df = table.to_dataframe(dense=True)
        logger.info(f"Loaded BIOM table with {df.shape[0]} OTUs and {df.shape[1]} samples")
        return df
    except ImportError:
        raise DataLoadError("biom-format package required for reading BIOM files")


def _read_tsv_otu_table(file_path: Path) -> pd.DataFrame:
    """Read tab-delimited OTU table (QIIME 1.x format)."""
    try:
        # QIIME format has a comment line, then header, then data
        df = pd.read_csv(
            file_path,
            sep="\t",
            index_col=0,
            comment="#",
            header=0,
        )
        logger.info(f"Loaded TSV table with {df.shape[0]} OTUs and {df.shape[1]} samples")
        return df
    except Exception as e:
        raise DataLoadError(f"Failed to parse TSV OTU table: {e}") from e


def read_mapping_file(file_path: Path) -> pd.DataFrame:
    """Read QIIME-style mapping/metadata file.

    Args:
        file_path: Path to the mapping file

    Returns:
        DataFrame with samples as rows and metadata as columns

    Raises:
        DataLoadError: If file cannot be read
    """
    logger.info(f"Reading mapping file from {file_path}")

    if not file_path.exists():
        raise DataLoadError(f"Mapping file not found: {file_path}")

    try:
        # QIIME mapping files use #SampleID as first column
        df = pd.read_csv(
            file_path,
            sep="\t",
            index_col=0,
            comment=None,  # Don't skip lines starting with #
        )

        # Handle the #SampleID header
        if df.index.name and df.index.name.startswith("#"):
            df.index.name = df.index.name.lstrip("#")

        logger.info(f"Loaded mapping file with {len(df)} samples and {len(df.columns)} metadata fields")
        return df

    except Exception as e:
        raise DataLoadError(f"Failed to read mapping file from {file_path}: {e}") from e


def safe_write_csv(df: pd.DataFrame, file_path: Path, **kwargs: Any) -> None:
    """Safely write DataFrame to CSV with error handling.

    Args:
        df: DataFrame to write
        file_path: Output file path
        **kwargs: Additional arguments passed to pd.DataFrame.to_csv()

    Raises:
        DataLoadError: If write operation fails
    """
    try:
        file_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(file_path, **kwargs)
        logger.debug(f"Wrote {len(df)} rows to {file_path}")
    except Exception as e:
        raise DataLoadError(f"Failed to write to {file_path}: {e}") from e


def safe_write_tsv(df: pd.DataFrame, file_path: Path, **kwargs: Any) -> None:
    """Safely write DataFrame to TSV with error handling.

    Args:
        df: DataFrame to write
        file_path: Output file path
        **kwargs: Additional arguments passed to pd.DataFrame.to_csv()

    Raises:
        DataLoadError: If write operation fails
    """
    kwargs.setdefault("sep", "\t")
    safe_write_csv(df, file_path, **kwargs)
