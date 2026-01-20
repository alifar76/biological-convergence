"""Tests for configuration module."""

from pathlib import Path

import pytest
from pydantic import ValidationError

from bioconvergence.config import BioConvergenceConfig


def test_default_config() -> None:
    """Test default configuration values."""
    config = BioConvergenceConfig()

    assert config.q_value_threshold == 0.05
    assert config.outlier_iqr_multiplier == 5.0
    assert config.n_cores == 4
    assert config.cv_type_measure == "deviance"
    assert config.family_distribution == "binomial"
    assert config.log_level == "INFO"


def test_config_validation_q_value() -> None:
    """Test q-value validation."""
    # Valid values
    config = BioConvergenceConfig(q_value_threshold=0.01)
    assert config.q_value_threshold == 0.01

    # Invalid values
    with pytest.raises(ValidationError):
        BioConvergenceConfig(q_value_threshold=-0.1)

    with pytest.raises(ValidationError):
        BioConvergenceConfig(q_value_threshold=1.5)


def test_config_validation_cores() -> None:
    """Test n_cores validation."""
    config = BioConvergenceConfig(n_cores=8)
    assert config.n_cores == 8

    with pytest.raises(ValidationError):
        BioConvergenceConfig(n_cores=0)


def test_config_elastic_net_alphas() -> None:
    """Test elastic net alphas validation and sorting."""
    config = BioConvergenceConfig(elastic_net_alphas=[1.0, 0.5, 0.1])
    assert config.elastic_net_alphas == [0.1, 0.5, 1.0]

    # Test deduplication
    config = BioConvergenceConfig(elastic_net_alphas=[0.5, 0.5, 0.1])
    assert config.elastic_net_alphas == [0.1, 0.5]

    # Test invalid values
    with pytest.raises(ValidationError):
        BioConvergenceConfig(elastic_net_alphas=[0.5, 1.5])

    with pytest.raises(ValidationError):
        BioConvergenceConfig(elastic_net_alphas=[])


def test_config_output_dir(tmp_path: Path) -> None:
    """Test output directory configuration."""
    config = BioConvergenceConfig(output_dir=tmp_path / "test_output")
    assert config.output_dir == tmp_path / "test_output"

    # Test creation
    config.create_output_dir()
    assert config.output_dir.exists()


def test_config_from_env(monkeypatch: pytest.MonkeyPatch) -> None:
    """Test configuration from environment variables."""
    monkeypatch.setenv("BC_Q_VALUE_THRESHOLD", "0.01")
    monkeypatch.setenv("BC_N_CORES", "8")
    monkeypatch.setenv("BC_LOG_LEVEL", "DEBUG")

    config = BioConvergenceConfig()

    assert config.q_value_threshold == 0.01
    assert config.n_cores == 8
    assert config.log_level == "DEBUG"
