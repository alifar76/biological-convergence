"""Integration tests for complete analysis pipeline."""

from pathlib import Path

import pytest

from bioconvergence.config import BioConvergenceConfig
from bioconvergence.core.convergence_analyzer import ConvergenceAnalyzer


@pytest.mark.integration
@pytest.mark.slow
def test_full_pipeline_with_example_data() -> None:
    """Test complete pipeline with lean/obese example data."""
    # Use the actual example data from the repository
    example_dir = Path("src/lean_obese")

    if not example_dir.exists():
        pytest.skip("Example data not available")

    otu_table = example_dir / "219_otu_table.txt"
    mapping_file = example_dir / "lean_obese_mapfile.txt"

    if not otu_table.exists() or not mapping_file.exists():
        pytest.skip("Example data files not found")

    # Create test configuration
    config = BioConvergenceConfig(
        output_dir=Path("test_output_integration"),
        n_cores=2,
        q_value_threshold=0.05,
        r_timeout=1800,  # 30 minutes for integration test
    )

    try:
        # Run analysis
        analyzer = ConvergenceAnalyzer(
            otu_table_path=otu_table,
            mapping_file_path=mapping_file,
            treatment_column="obesitycat",
            treatment1="Lean",
            treatment2="Not_Lean",
            config=config,
        )

        results = analyzer.run_analysis()

        # Validate results
        assert results.convergent_otus is not None
        assert len(results.three_model_results.full_results) > 0
        assert len(results.elastic_net_results.results) >= 0

        # Check output files exist
        assert results.output_path.exists()
        assert results.three_model_results.output_path.exists()
        assert results.elastic_net_results.output_path.exists()

    finally:
        # Cleanup
        import shutil

        if config.output_dir.exists():
            shutil.rmtree(config.output_dir)


def test_convergence_analysis_mock_data(
    mock_three_model_results,
    mock_elastic_net_results,
    test_config,
) -> None:
    """Test convergence analysis with mock results."""
    from bioconvergence.core.convergence_analyzer import ConvergenceAnalyzer
    from bioconvergence.core.data_loader import ProcessedData
    from bioconvergence.core.statistical_models import (
        ElasticNetResults,
        ThreeModelResults,
    )

    # Create mock processed data
    import pandas as pd

    mock_processed = ProcessedData(
        otu_table=pd.DataFrame(),
        metadata=pd.DataFrame(),
        treatment_column="Treatment",
        treatment_groups=("Group1", "Group2"),
        taxonomy=None,
    )

    # Create analyzer
    analyzer = ConvergenceAnalyzer(
        otu_table_path=Path("dummy"),
        mapping_file_path=Path("dummy"),
        treatment_column="Treatment",
        treatment1="Group1",
        treatment2="Group2",
        config=test_config,
    )

    # Create mock results
    three_model = ThreeModelResults(
        full_results=mock_three_model_results,
        significant_otus=mock_three_model_results[mock_three_model_results["NB_qval"] < 0.05],
        output_path=Path("dummy"),
    )

    elastic_net = ElasticNetResults(
        results=mock_elastic_net_results,
        output_path=Path("dummy"),
    )

    # Run convergence analysis
    convergent = analyzer._analyze_convergence(
        three_model_results=three_model,
        elastic_net_results=elastic_net,
        processed_data=mock_processed,
    )

    # Validate
    assert len(convergent) > 0
    assert "OTU_ID" in convergent.columns
    assert "ThreeModel_Significant_Group" in convergent.columns
    assert "Taxonomy" in convergent.columns
