"""Configuration management for BioConvergence."""

from pathlib import Path
from typing import Literal, Optional

from pydantic import Field, field_validator
from pydantic_settings import BaseSettings, SettingsConfigDict


class BioConvergenceConfig(BaseSettings):
    """Configuration for BioConvergence analysis.

    All settings can be overridden via environment variables with BC_ prefix.
    Example: BC_Q_VALUE_THRESHOLD=0.01
    """

    model_config = SettingsConfigDict(
        env_prefix="BC_",
        env_file=".env",
        env_file_encoding="utf-8",
        extra="ignore",
    )

    # Analysis parameters
    q_value_threshold: float = Field(
        default=0.05,
        description="Q-value threshold for significance (FDR-corrected p-value)",
        ge=0.0,
        le=1.0,
    )

    outlier_iqr_multiplier: float = Field(
        default=5.0,
        description="IQR multiplier for outlier detection",
        gt=0.0,
    )

    # Elastic Net parameters
    elastic_net_alphas: list[float] = Field(
        default=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
        description="Alpha values for Elastic Net (1.0 = Lasso)",
    )

    cv_type_measure: Literal["deviance", "class", "auc", "mse", "mae"] = Field(
        default="deviance",
        description="Cross-validation measure type for glmnet",
    )

    family_distribution: Literal["gaussian", "binomial", "poisson", "multinomial"] = Field(
        default="binomial",
        description="Distribution family for glmnet",
    )

    # Computational parameters
    n_cores: int = Field(
        default=4,
        description="Number of CPU cores to use for parallel processing",
        ge=1,
    )

    # Model selection
    bic_preference: bool = Field(
        default=True,
        description="Use BIC for model selection (False = use AIC)",
    )

    # Output settings
    output_dir: Path = Field(
        default=Path("output_bioconvergence"),
        description="Directory for output files",
    )

    log_level: Literal["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"] = Field(
        default="INFO",
        description="Logging level",
    )

    save_intermediate: bool = Field(
        default=True,
        description="Save intermediate analysis files",
    )

    # R script settings
    r_timeout: int = Field(
        default=3600,
        description="Timeout for R script execution (seconds)",
        ge=60,
    )

    @field_validator("elastic_net_alphas")
    @classmethod
    def validate_alphas(cls, v: list[float]) -> list[float]:
        """Validate that all alpha values are between 0 and 1."""
        if not all(0 <= alpha <= 1 for alpha in v):
            raise ValueError("All elastic_net_alphas must be between 0 and 1")
        if not v:
            raise ValueError("elastic_net_alphas cannot be empty")
        return sorted(set(v))  # Remove duplicates and sort

    @field_validator("output_dir", mode="before")
    @classmethod
    def validate_output_dir(cls, v: str | Path) -> Path:
        """Convert string to Path."""
        return Path(v)

    def create_output_dir(self) -> None:
        """Create output directory if it doesn't exist."""
        self.output_dir.mkdir(parents=True, exist_ok=True)
