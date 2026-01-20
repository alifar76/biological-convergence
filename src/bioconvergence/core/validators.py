"""Data validation utilities."""

from pathlib import Path

import pandas as pd

from bioconvergence.utils.exceptions import ValidationError
from bioconvergence.utils.logging_config import get_logger

logger = get_logger(__name__)


def validate_otu_table(df: pd.DataFrame) -> None:
    """Validate OTU table format and contents.

    Args:
        df: OTU table DataFrame

    Raises:
        ValidationError: If validation fails
    """
    if df.empty:
        raise ValidationError("OTU table is empty")

    if df.shape[0] == 0:
        raise ValidationError("OTU table has no OTUs")

    if df.shape[1] == 0:
        raise ValidationError("OTU table has no samples")

    # Check for negative values
    numeric_cols = df.select_dtypes(include=["number"]).columns
    if (df[numeric_cols] < 0).any().any():
        raise ValidationError("OTU table contains negative values")

    logger.debug(f"OTU table validated: {df.shape[0]} OTUs × {df.shape[1]} columns")


def validate_mapping_file(
    df: pd.DataFrame,
    required_column: str,
    treatment_groups: tuple[str, str],
) -> None:
    """Validate mapping file format and contents.

    Args:
        df: Mapping file DataFrame
        required_column: Name of the treatment column
        treatment_groups: Tuple of (treatment1, treatment2) names

    Raises:
        ValidationError: If validation fails
    """
    if df.empty:
        raise ValidationError("Mapping file is empty")

    if required_column not in df.columns:
        raise ValidationError(
            f"Required column '{required_column}' not found in mapping file. "
            f"Available columns: {list(df.columns)}"
        )

    # Check treatment groups exist
    unique_values = df[required_column].unique()
    trt1, trt2 = treatment_groups

    if trt1 not in unique_values:
        raise ValidationError(
            f"Treatment group '{trt1}' not found in column '{required_column}'. "
            f"Available values: {list(unique_values)}"
        )

    if trt2 not in unique_values:
        raise ValidationError(
            f"Treatment group '{trt2}' not found in column '{required_column}'. "
            f"Available values: {list(unique_values)}"
        )

    # Check for sufficient sample sizes
    trt1_count = (df[required_column] == trt1).sum()
    trt2_count = (df[required_column] == trt2).sum()

    if trt1_count < 3:
        raise ValidationError(f"Insufficient samples for '{trt1}': {trt1_count} (minimum 3)")

    if trt2_count < 3:
        raise ValidationError(f"Insufficient samples for '{trt2}': {trt2_count} (minimum 3)")

    logger.debug(
        f"Mapping file validated: {trt1}={trt1_count} samples, {trt2}={trt2_count} samples"
    )


def validate_sample_overlap(
    otu_samples: list[str],
    mapping_samples: list[str],
) -> None:
    """Validate that OTU table and mapping file have overlapping samples.

    Args:
        otu_samples: List of sample IDs from OTU table
        mapping_samples: List of sample IDs from mapping file

    Raises:
        ValidationError: If there's insufficient overlap
    """
    otu_set = set(otu_samples)
    mapping_set = set(mapping_samples)

    overlap = otu_set & mapping_set

    if not overlap:
        raise ValidationError(
            "No overlapping samples between OTU table and mapping file. "
            f"OTU samples: {sorted(otu_set)[:5]}... "
            f"Mapping samples: {sorted(mapping_set)[:5]}..."
        )

    if len(overlap) < 6:  # Minimum for meaningful analysis
        raise ValidationError(
            f"Insufficient overlapping samples: {len(overlap)} (minimum 6 required)"
        )

    missing_in_mapping = otu_set - mapping_set
    missing_in_otu = mapping_set - otu_set

    if missing_in_mapping:
        logger.warning(
            f"{len(missing_in_mapping)} OTU samples not in mapping file: "
            f"{sorted(missing_in_mapping)[:5]}"
        )

    if missing_in_otu:
        logger.warning(
            f"{len(missing_in_otu)} mapping samples not in OTU table: "
            f"{sorted(missing_in_otu)[:5]}"
        )

    logger.info(f"Sample overlap validated: {len(overlap)} shared samples")


def validate_r_installation() -> None:
    """Validate that R and required packages are installed.

    Raises:
        ValidationError: If R or required packages are missing
    """
    import shutil
    import subprocess

    # Check R installation
    if not shutil.which("Rscript"):
        raise ValidationError(
            "Rscript not found. Please install R (https://www.r-project.org/)"
        )

    # Check required R packages
    required_packages = ["pscl", "MASS", "foreach", "doMC", "glmnet", "Matrix", "methods"]

    check_script = f"""
    missing <- character(0)
    for (pkg in c({", ".join(f'"{p}"' for p in required_packages)})) {{
        if (!require(pkg, character.only = TRUE, quietly = TRUE)) {{
            missing <- c(missing, pkg)
        }}
    }}
    if (length(missing) > 0) {{
        cat(paste(missing, collapse = ","))
        quit(status = 1)
    }}
    """

    try:
        result = subprocess.run(
            ["Rscript", "-e", check_script],
            capture_output=True,
            text=True,
            timeout=30,
        )

        if result.returncode != 0:
            missing_pkgs = result.stdout.strip().split(",") if result.stdout.strip() else []
            raise ValidationError(
                f"Missing required R packages: {', '.join(missing_pkgs)}. "
                f"Install with: install.packages(c({', '.join(repr(p) for p in missing_pkgs)}))"
            )

    except subprocess.TimeoutExpired:
        raise ValidationError("R package check timed out")
    except Exception as e:
        raise ValidationError(f"Failed to validate R installation: {e}")

    logger.debug("R installation validated")


def validate_inputs(
    otu_table_path: Path,
    mapping_file_path: Path,
    treatment_column: str,
    treatment_groups: tuple[str, str],
) -> None:
    """Run all validation checks.

    Args:
        otu_table_path: Path to OTU table
        mapping_file_path: Path to mapping file
        treatment_column: Name of treatment column
        treatment_groups: Tuple of (treatment1, treatment2)

    Raises:
        ValidationError: If any validation fails
    """
    logger.info("Running input validation...")

    # Validate R installation
    validate_r_installation()

    # Validate file existence
    if not otu_table_path.exists():
        raise ValidationError(f"OTU table not found: {otu_table_path}")

    if not mapping_file_path.exists():
        raise ValidationError(f"Mapping file not found: {mapping_file_path}")

    logger.info("All validation checks passed")
