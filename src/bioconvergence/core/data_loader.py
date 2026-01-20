"""Data loading and preprocessing module."""

from pathlib import Path
from typing import NamedTuple

import pandas as pd

from bioconvergence.core.validators import (
    validate_mapping_file,
    validate_otu_table,
    validate_sample_overlap,
)
from bioconvergence.utils.exceptions import DataLoadError
from bioconvergence.utils.file_io import read_mapping_file, read_otu_table
from bioconvergence.utils.logging_config import get_logger

logger = get_logger(__name__)


class ProcessedData(NamedTuple):
    """Container for processed OTU and metadata."""

    otu_table: pd.DataFrame
    metadata: pd.DataFrame
    treatment_column: str
    treatment_groups: tuple[str, str]
    taxonomy: pd.Series | None


class DataLoader:
    """Handles loading and preprocessing of microbiome data."""

    def __init__(
        self,
        otu_table_path: Path,
        mapping_file_path: Path,
        treatment_column: str,
        treatment_groups: tuple[str, str],
    ):
        """Initialize DataLoader.

        Args:
            otu_table_path: Path to OTU table file
            mapping_file_path: Path to mapping/metadata file
            treatment_column: Name of column containing treatment groups
            treatment_groups: Tuple of (treatment1, treatment2) names
        """
        self.otu_table_path = otu_table_path
        self.mapping_file_path = mapping_file_path
        self.treatment_column = treatment_column
        self.treatment_groups = treatment_groups

    def load_and_validate(self) -> ProcessedData:
        """Load data and perform validation.

        Returns:
            ProcessedData with validated and aligned datasets

        Raises:
            DataLoadError: If loading fails
            ValidationError: If validation fails
        """
        logger.info("Loading and validating input data...")

        # Load raw data
        otu_df = read_otu_table(self.otu_table_path)
        mapping_df = read_mapping_file(self.mapping_file_path)

        # Extract taxonomy if present
        taxonomy = self._extract_taxonomy(otu_df)

        # Validate
        validate_otu_table(otu_df)
        validate_mapping_file(mapping_df, self.treatment_column, self.treatment_groups)

        # Align samples
        otu_df, mapping_df = self._align_samples(otu_df, mapping_df)

        # Filter to treatment groups
        mapping_df = self._filter_to_treatment_groups(mapping_df)
        otu_df = self._align_to_metadata(otu_df, mapping_df)

        logger.info(
            f"Data loaded successfully: {otu_df.shape[0]} OTUs × {otu_df.shape[1]} samples"
        )

        return ProcessedData(
            otu_table=otu_df,
            metadata=mapping_df,
            treatment_column=self.treatment_column,
            treatment_groups=self.treatment_groups,
            taxonomy=taxonomy,
        )

    def _extract_taxonomy(self, otu_df: pd.DataFrame) -> pd.Series | None:
        """Extract taxonomy column if present.

        Args:
            otu_df: OTU table DataFrame

        Returns:
            Taxonomy Series or None
        """
        taxonomy_cols = [col for col in otu_df.columns if col.lower() in ["taxonomy", "tax"]]

        if taxonomy_cols:
            taxonomy = otu_df[taxonomy_cols[0]].copy()
            otu_df.drop(columns=taxonomy_cols, inplace=True)
            logger.info(f"Extracted taxonomy information from column: {taxonomy_cols[0]}")
            return taxonomy

        logger.warning("No taxonomy column found in OTU table")
        return None

    def _align_samples(
        self,
        otu_df: pd.DataFrame,
        mapping_df: pd.DataFrame,
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Align OTU table and mapping file to same samples.

        Args:
            otu_df: OTU table DataFrame
            mapping_df: Mapping file DataFrame

        Returns:
            Tuple of (aligned_otu_df, aligned_mapping_df)
        """
        # Get sample names (assuming samples are columns in OTU table after taxonomy removal)
        otu_samples = list(otu_df.columns)
        mapping_samples = list(mapping_df.index)

        validate_sample_overlap(otu_samples, mapping_samples)

        # Find common samples
        common_samples = sorted(set(otu_samples) & set(mapping_samples))

        # Subset both datasets
        otu_df = otu_df[common_samples].copy()
        mapping_df = mapping_df.loc[common_samples].copy()

        logger.info(f"Aligned datasets to {len(common_samples)} common samples")

        return otu_df, mapping_df

    def _filter_to_treatment_groups(self, mapping_df: pd.DataFrame) -> pd.DataFrame:
        """Filter metadata to only include specified treatment groups.

        Args:
            mapping_df: Mapping file DataFrame

        Returns:
            Filtered DataFrame
        """
        trt1, trt2 = self.treatment_groups
        mask = mapping_df[self.treatment_column].isin([trt1, trt2])
        filtered = mapping_df[mask].copy()

        logger.info(
            f"Filtered to treatment groups: "
            f"{trt1}={mask.sum() if trt1 in mapping_df[self.treatment_column].values else 0}, "
            f"{trt2}={mask.sum() if trt2 in mapping_df[self.treatment_column].values else 0}"
        )

        return filtered

    def _align_to_metadata(
        self,
        otu_df: pd.DataFrame,
        mapping_df: pd.DataFrame,
    ) -> pd.DataFrame:
        """Align OTU table to filtered metadata.

        Args:
            otu_df: OTU table DataFrame
            mapping_df: Filtered mapping DataFrame

        Returns:
            Aligned OTU DataFrame
        """
        samples_to_keep = list(mapping_df.index)
        return otu_df[samples_to_keep].copy()

    def prepare_for_r(
        self,
        processed_data: ProcessedData,
        output_dir: Path,
    ) -> tuple[Path, Path]:
        """Prepare data files for R script consumption.

        Args:
            processed_data: Processed data container
            output_dir: Directory to write files

        Returns:
            Tuple of (otu_table_path, mapping_file_path)
        """
        output_dir.mkdir(parents=True, exist_ok=True)

        # Prepare OTU table with taxonomy
        otu_with_tax = processed_data.otu_table.copy()
        if processed_data.taxonomy is not None:
            otu_with_tax["taxonomy"] = processed_data.taxonomy

        # Write OTU table (QIIME format with comment line)
        otu_path = output_dir / "otu_table_processed.txt"
        with open(otu_path, "w") as f:
            f.write("# OTU table processed by BioConvergence\n")
        otu_with_tax.to_csv(otu_path, sep="\t", mode="a")

        # Write mapping file
        mapping_path = output_dir / "mapping_file_processed.txt"
        mapping_data = processed_data.metadata.copy()
        mapping_data.index.name = "#SampleID"
        mapping_data.to_csv(mapping_path, sep="\t")

        logger.debug(f"Prepared R input files in {output_dir}")

        return otu_path, mapping_path
