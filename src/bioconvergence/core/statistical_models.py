"""Statistical model execution and result handling."""

import subprocess
from pathlib import Path
from typing import NamedTuple

import pandas as pd

from bioconvergence.config import BioConvergenceConfig
from bioconvergence.utils.exceptions import RScriptError
from bioconvergence.utils.logging_config import get_logger

logger = get_logger(__name__)


class ThreeModelResults(NamedTuple):
    """Results from three-model statistical test."""

    full_results: pd.DataFrame
    significant_otus: pd.DataFrame
    output_path: Path


class ElasticNetResults(NamedTuple):
    """Results from Elastic Net/Lasso analysis."""

    results: pd.DataFrame
    output_path: Path


class RScriptExecutor:
    """Handles execution of R scripts with proper error handling."""

    def __init__(self, config: BioConvergenceConfig):
        """Initialize executor.

        Args:
            config: Configuration object
        """
        self.config = config
        self.r_scripts_dir = Path(__file__).parent.parent / "r_scripts"

    def run_three_model_test(
        self,
        otu_table_path: Path,
        mapping_file_path: Path,
        treatment1: str,
        treatment2: str,
        treatment_column: str,
    ) -> ThreeModelResults:
        """Execute three-model regression R script.

        Args:
            otu_table_path: Path to OTU table
            mapping_file_path: Path to mapping file
            treatment1: First treatment group name
            treatment2: Second treatment group name
            treatment_column: Column name for treatment variable

        Returns:
            ThreeModelResults container

        Raises:
            RScriptError: If R script fails
        """
        logger.info("Running three-model statistical test (Poisson, NB, ZINB)...")

        output_file = self.config.output_dir / f"three_model_output_{treatment1}_{treatment2}.txt"
        script_path = self.r_scripts_dir / "three_model_regression.R"

        cmd = [
            "Rscript",
            str(script_path),
            str(otu_table_path),
            str(mapping_file_path),
            treatment1,
            treatment2,
            treatment_column,
            str(output_file),
            str(self.config.n_cores),
        ]

        logger.debug(f"Executing: {' '.join(cmd)}")

        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=self.config.r_timeout,
                check=True,
            )

            logger.debug(f"R script stdout: {result.stdout}")

            if result.stderr:
                logger.warning(f"R script stderr: {result.stderr}")

        except subprocess.CalledProcessError as e:
            raise RScriptError("three_model_regression.R", e.returncode, e.stderr)
        except subprocess.TimeoutExpired:
            raise RScriptError(
                "three_model_regression.R",
                -1,
                f"Script timeout after {self.config.r_timeout} seconds",
            )

        # Load and filter results
        full_results = pd.read_csv(output_file, sep="\t")
        logger.info(f"Three-model test completed: {len(full_results)} OTUs analyzed")

        # Filter to significant OTUs
        significant_otus = self._filter_significant_otus(
            full_results, treatment1, treatment2
        )

        sig_output_file = (
            self.config.output_dir / f"significant_otus_{treatment1}_{treatment2}.txt"
        )
        significant_otus.to_csv(sig_output_file, sep="\t", index=False)

        logger.info(
            f"Found {len(significant_otus)} significant OTUs "
            f"(q-value < {self.config.q_value_threshold})"
        )

        return ThreeModelResults(
            full_results=full_results,
            significant_otus=significant_otus,
            output_path=output_file,
        )

    def run_elastic_net_lasso(
        self,
        otu_table_path: Path,
        mapping_file_path: Path,
        treatment1: str,
        treatment2: str,
    ) -> ElasticNetResults:
        """Execute Elastic Net/Lasso R script.

        Args:
            otu_table_path: Path to OTU table
            mapping_file_path: Path to mapping file
            treatment1: First treatment group name
            treatment2: Second treatment group name

        Returns:
            ElasticNetResults container

        Raises:
            RScriptError: If R script fails
        """
        logger.info("Running Elastic Net and Lasso regression...")

        output_file = self.config.output_dir / f"elastic_net_results_{treatment1}_{treatment2}.csv"
        script_path = self.r_scripts_dir / "elastic_net_lasso.R"

        cmd = [
            "Rscript",
            str(script_path),
            str(otu_table_path),
            str(mapping_file_path),
            str(output_file),
            self.config.cv_type_measure,
            self.config.family_distribution,
            str(self.config.n_cores),
        ]

        logger.debug(f"Executing: {' '.join(cmd)}")

        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=self.config.r_timeout,
                check=True,
            )

            logger.debug(f"R script stdout: {result.stdout}")

            if result.stderr:
                logger.warning(f"R script stderr: {result.stderr}")

        except subprocess.CalledProcessError as e:
            raise RScriptError("elastic_net_lasso.R", e.returncode, e.stderr)
        except subprocess.TimeoutExpired:
            raise RScriptError(
                "elastic_net_lasso.R",
                -1,
                f"Script timeout after {self.config.r_timeout} seconds",
            )

        # Load results
        results = pd.read_csv(output_file, header=None)
        logger.info(f"Elastic Net/Lasso completed: {len(results)} features selected")

        return ElasticNetResults(results=results, output_path=output_file)

    def _filter_significant_otus(
        self,
        results: pd.DataFrame,
        treatment1: str,
        treatment2: str,
    ) -> pd.DataFrame:
        """Filter results to significant OTUs based on q-value and BIC.

        Args:
            results: Full results DataFrame from three-model test
            treatment1: First treatment group name
            treatment2: Second treatment group name

        Returns:
            Filtered DataFrame with significant OTUs
        """
        significant = []

        # Column indices based on R script output
        qval_cols = {
            "Poisson": "Poiss_qval",
            "NB": "NB_qval",
            "ZINB": "ZINB_qval",
        }

        bic_cols = {
            "Poisson": "bic.pois",
            "NB": "bic.nb",
            "ZINB": "bic.zinb",
        }

        for _, row in results.iterrows():
            # Skip rows with missing BIC values
            if pd.isna(row[bic_cols["Poisson"]]) and \
               pd.isna(row[bic_cols["NB"]]) and \
               pd.isna(row[bic_cols["ZINB"]]):
                continue

            # Find best model by BIC
            bic_values = {
                model: row[col]
                for model, col in bic_cols.items()
                if col in row.index and not pd.isna(row[col])
            }

            if not bic_values:
                continue

            best_model = min(bic_values, key=bic_values.get)
            best_bic = bic_values[best_model]
            qval_col = qval_cols[best_model]

            # Check if significant
            if qval_col in row.index and not pd.isna(row[qval_col]):
                if row[qval_col] < self.config.q_value_threshold:
                    # Determine significant group
                    mean_diff_col = f"{treatment1}_minus_{treatment2}_mean"
                    if mean_diff_col in row.index:
                        mean_diff = row[mean_diff_col]
                        sig_group = treatment1 if mean_diff > 0 else treatment2
                    else:
                        sig_group = "Unknown"

                    sig_row = {
                        "Selected_Model": best_model,
                        "OTU_ID": row["OTU_IDs"],
                        "Mean_Difference": row.get(mean_diff_col, "NA"),
                        "Significant_Group": sig_group,
                        "BIC": best_bic,
                        "Q_Value": row[qval_col],
                        "Taxonomy": row.get("taxonomy", "Unassigned"),
                    }
                    significant.append(sig_row)

        return pd.DataFrame(significant)
