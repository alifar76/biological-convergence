"""Core convergence analysis module."""

from pathlib import Path
from typing import NamedTuple

import pandas as pd

from bioconvergence.config import BioConvergenceConfig
from bioconvergence.core.data_loader import DataLoader, ProcessedData
from bioconvergence.core.statistical_models import (
    ElasticNetResults,
    RScriptExecutor,
    ThreeModelResults,
)
from bioconvergence.utils.logging_config import get_logger

logger = get_logger(__name__)


class ConvergenceResults(NamedTuple):
    """Final convergence analysis results."""

    convergent_otus: pd.DataFrame
    three_model_results: ThreeModelResults
    elastic_net_results: ElasticNetResults
    output_path: Path


class ConvergenceAnalyzer:
    """Main class for performing convergence analysis."""

    def __init__(
        self,
        otu_table_path: Path,
        mapping_file_path: Path,
        treatment_column: str,
        treatment1: str,
        treatment2: str,
        config: BioConvergenceConfig | None = None,
    ):
        """Initialize ConvergenceAnalyzer.

        Args:
            otu_table_path: Path to OTU table file
            mapping_file_path: Path to mapping/metadata file
            treatment_column: Name of column containing treatment groups
            treatment1: First treatment group name
            treatment2: Second treatment group name
            config: Optional configuration object (uses defaults if None)
        """
        self.otu_table_path = Path(otu_table_path)
        self.mapping_file_path = Path(mapping_file_path)
        self.treatment_column = treatment_column
        self.treatment1 = treatment1
        self.treatment2 = treatment2
        self.config = config or BioConvergenceConfig()

        # Create output directory
        self.config.create_output_dir()

        # Initialize components
        self.data_loader = DataLoader(
            otu_table_path=self.otu_table_path,
            mapping_file_path=self.mapping_file_path,
            treatment_column=treatment_column,
            treatment_groups=(treatment1, treatment2),
        )
        self.r_executor = RScriptExecutor(self.config)

    def run_analysis(self) -> ConvergenceResults:
        """Execute complete convergence analysis pipeline.

        Returns:
            ConvergenceResults with all analysis outputs

        Raises:
            Various exceptions from data loading, validation, or R execution
        """
        logger.info("=" * 80)
        logger.info("Starting BioConvergence Analysis Pipeline v2.0")
        logger.info("=" * 80)

        # Step 1: Load and validate data
        logger.info("\n[Step 1/4] Loading and validating data...")
        processed_data = self.data_loader.load_and_validate()

        # Step 2: Prepare data for R
        logger.info("\n[Step 2/4] Preparing data for statistical analysis...")
        otu_path, mapping_path = self.data_loader.prepare_for_r(
            processed_data, self.config.output_dir
        )

        # Step 3: Run statistical models
        logger.info("\n[Step 3/4] Running statistical models...")

        # Three-model test
        three_model_results = self.r_executor.run_three_model_test(
            otu_table_path=otu_path,
            mapping_file_path=mapping_path,
            treatment1=self.treatment1,
            treatment2=self.treatment2,
            treatment_column=self.treatment_column,
        )

        # Elastic Net/Lasso
        elastic_net_results = self.r_executor.run_elastic_net_lasso(
            otu_table_path=otu_path,
            mapping_file_path=mapping_path,
            treatment1=self.treatment1,
            treatment2=self.treatment2,
        )

        # Step 4: Convergence analysis
        logger.info("\n[Step 4/4] Analyzing convergence between methods...")
        convergent_otus = self._analyze_convergence(
            three_model_results=three_model_results,
            elastic_net_results=elastic_net_results,
            processed_data=processed_data,
        )

        # Save results
        output_path = self.config.output_dir / f"convergence_{self.treatment1}_{self.treatment2}.txt"
        convergent_otus.to_csv(output_path, sep="\t", index=False)

        logger.info(f"\n{'=' * 80}")
        logger.info(f"Analysis complete! Found {len(convergent_otus)} convergent OTUs")
        logger.info(f"Results saved to: {output_path}")
        logger.info(f"{'=' * 80}\n")

        return ConvergenceResults(
            convergent_otus=convergent_otus,
            three_model_results=three_model_results,
            elastic_net_results=elastic_net_results,
            output_path=output_path,
        )

    def _analyze_convergence(
        self,
        three_model_results: ThreeModelResults,
        elastic_net_results: ElasticNetResults,
        processed_data: ProcessedData,
    ) -> pd.DataFrame:
        """Identify OTUs that are significant in both approaches.

        Args:
            three_model_results: Results from three-model test
            elastic_net_results: Results from Elastic Net/Lasso
            processed_data: Original processed data

        Returns:
            DataFrame of convergent OTUs
        """
        logger.info("Comparing results from both statistical approaches...")

        # Parse three-model results
        sig_otus = three_model_results.significant_otus
        sig_otu_dict = {}
        for _, row in sig_otus.iterrows():
            sig_otu_dict[row["OTU_ID"]] = {
                "mean_diff": row["Mean_Difference"],
                "sig_group": row["Significant_Group"],
                "model": row["Selected_Model"],
                "taxonomy": row["Taxonomy"],
            }

        logger.info(f"Three-model approach: {len(sig_otu_dict)} significant OTUs")

        # Parse Elastic Net results
        en_results = elastic_net_results.results

        # Expected format: comparison_id, method, coefficient, otu_id, taxonomy, enriched_group
        en_results.columns = [
            "comparison_id",
            "method",
            "coefficient",
            "otu_id",
            "taxonomy",
            "enriched_group",
        ]

        en_otu_selections = {}
        for _, row in en_results.iterrows():
            otu_id = row["otu_id"]
            if otu_id == "(Intercept)":
                continue

            if otu_id not in en_otu_selections:
                en_otu_selections[otu_id] = {
                    "selections": [],
                    "enriched_group": row["enriched_group"],
                    "taxonomy": row["taxonomy"],
                }

            en_otu_selections[otu_id]["selections"].append(row["method"])

        logger.info(f"Elastic Net/Lasso: {len(en_otu_selections)} OTUs selected")

        # Find convergent OTUs
        convergent_otus = []
        for otu_id in sig_otu_dict:
            if otu_id in en_otu_selections:
                # OTU is significant in both approaches
                three_model_info = sig_otu_dict[otu_id]
                en_info = en_otu_selections[otu_id]

                # Create convergence row
                convergent_row = {
                    "OTU_ID": otu_id,
                    "Mean_Difference": three_model_info["mean_diff"],
                    "ThreeModel_Significant_Group": three_model_info["sig_group"],
                    "ThreeModel_Best_Model": three_model_info["model"],
                }

                # Add EN selections for each alpha
                en_methods = en_info["selections"]
                for alpha in self.config.elastic_net_alphas:
                    if alpha == 1.0:
                        method_name = "Lasso"
                        col_name = "EN_1.0_(Lasso)"
                    else:
                        method_name = f"EN_{alpha}"
                        col_name = f"EN_{alpha}"

                    # Check if this method selected the OTU
                    if method_name in en_methods:
                        convergent_row[col_name] = en_info["enriched_group"]
                    else:
                        convergent_row[col_name] = "NA"

                convergent_row["Taxonomy"] = three_model_info["taxonomy"]

                convergent_otus.append(convergent_row)

        logger.info(f"Found {len(convergent_otus)} convergent OTUs across both methods")

        if not convergent_otus:
            logger.warning(
                "No convergent OTUs found! This may indicate:\n"
                "  1. The two methods have different sensitivities\n"
                "  2. The q-value threshold is too stringent\n"
                "  3. There are few true differential features\n"
                "  Consider adjusting the q_value_threshold in configuration."
            )

        return pd.DataFrame(convergent_otus)
