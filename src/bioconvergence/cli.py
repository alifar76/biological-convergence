"""Command-line interface for BioConvergence."""

from pathlib import Path
from typing import Annotated, Optional

import typer
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from bioconvergence import __version__
from bioconvergence.config import BioConvergenceConfig
from bioconvergence.core.convergence_analyzer import ConvergenceAnalyzer
from bioconvergence.core.validators import validate_inputs
from bioconvergence.utils.exceptions import BioConvergenceError
from bioconvergence.utils.logging_config import setup_logging

app = typer.Typer(
    name="bioconvergence",
    help="Production-ready microbiome biomarker discovery through statistical convergence analysis",
    add_completion=False,
)
console = Console()


def version_callback(value: bool) -> None:
    """Print version and exit."""
    if value:
        console.print(f"BioConvergence version {__version__}")
        raise typer.Exit()


@app.command()
def analyze(
    otu_table: Annotated[
        Path,
        typer.Option(
            "--otu-table",
            "-o",
            help="Path to OTU table file (QIIME format or BIOM)",
            exists=True,
            dir_okay=False,
        ),
    ],
    mapping_file: Annotated[
        Path,
        typer.Option(
            "--mapping-file",
            "-m",
            help="Path to QIIME mapping/metadata file",
            exists=True,
            dir_okay=False,
        ),
    ],
    treatment_column: Annotated[
        str,
        typer.Option(
            "--treatment-column",
            "-t",
            help="Name of metadata column containing treatment groups",
        ),
    ],
    treatment1: Annotated[
        str,
        typer.Option(
            "--treatment1",
            "-t1",
            help="Name of first treatment group",
        ),
    ],
    treatment2: Annotated[
        str,
        typer.Option(
            "--treatment2",
            "-t2",
            help="Name of second treatment group",
        ),
    ],
    output_dir: Annotated[
        Path,
        typer.Option(
            "--output-dir",
            "-d",
            help="Output directory for results",
        ),
    ] = Path("output_bioconvergence"),
    n_cores: Annotated[
        int,
        typer.Option(
            "--cores",
            "-c",
            help="Number of CPU cores to use",
            min=1,
        ),
    ] = 4,
    q_value: Annotated[
        float,
        typer.Option(
            "--q-value",
            "-q",
            help="Q-value threshold for significance (FDR-corrected p-value)",
            min=0.0,
            max=1.0,
        ),
    ] = 0.05,
    log_level: Annotated[
        str,
        typer.Option(
            "--log-level",
            "-l",
            help="Logging level",
        ),
    ] = "INFO",
    config_file: Annotated[
        Optional[Path],
        typer.Option(
            "--config",
            help="Optional configuration file (.env format)",
            exists=True,
        ),
    ] = None,
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            "-v",
            callback=version_callback,
            is_eager=True,
            help="Show version and exit",
        ),
    ] = False,
) -> None:
    """
    Run complete convergence analysis pipeline.

    Identifies microbiome biomarkers that are significant across multiple
    statistical approaches (three-model test and Elastic Net/Lasso).

    Example:

        bioconvergence analyze \\
            --otu-table data/otu_table.txt \\
            --mapping-file data/mapping.txt \\
            --treatment-column obesitycat \\
            --treatment1 Lean \\
            --treatment2 Not_Lean \\
            --cores 8
    """
    try:
        # Display header
        console.print()
        console.print(
            Panel.fit(
                f"[bold cyan]BioConvergence v{__version__}[/bold cyan]\n"
                "Statistical Convergence Analysis for Microbiome Biomarker Discovery",
                border_style="cyan",
            )
        )
        console.print()

        # Setup logging
        setup_logging(level=log_level, use_rich=True)

        # Create configuration
        if config_file:
            config = BioConvergenceConfig(_env_file=config_file)  # type: ignore
        else:
            config = BioConvergenceConfig()

        # Override with CLI arguments
        config.output_dir = output_dir
        config.n_cores = n_cores
        config.q_value_threshold = q_value
        config.log_level = log_level  # type: ignore

        # Display analysis parameters
        param_table = Table(title="Analysis Parameters", show_header=True)
        param_table.add_column("Parameter", style="cyan")
        param_table.add_column("Value", style="green")

        param_table.add_row("OTU Table", str(otu_table))
        param_table.add_row("Mapping File", str(mapping_file))
        param_table.add_row("Treatment Column", treatment_column)
        param_table.add_row("Treatment Groups", f"{treatment1} vs {treatment2}")
        param_table.add_row("Q-value Threshold", str(q_value))
        param_table.add_row("CPU Cores", str(n_cores))
        param_table.add_row("Output Directory", str(output_dir))

        console.print(param_table)
        console.print()

        # Validate inputs
        validate_inputs(
            otu_table_path=otu_table,
            mapping_file_path=mapping_file,
            treatment_column=treatment_column,
            treatment_groups=(treatment1, treatment2),
        )

        # Run analysis
        analyzer = ConvergenceAnalyzer(
            otu_table_path=otu_table,
            mapping_file_path=mapping_file,
            treatment_column=treatment_column,
            treatment1=treatment1,
            treatment2=treatment2,
            config=config,
        )

        results = analyzer.run_analysis()

        # Display summary
        console.print()
        summary_table = Table(title="Analysis Summary", show_header=True)
        summary_table.add_column("Metric", style="cyan")
        summary_table.add_column("Count", style="green", justify="right")

        summary_table.add_row(
            "Significant OTUs (Three-Model)",
            str(len(results.three_model_results.significant_otus)),
        )
        summary_table.add_row(
            "Selected OTUs (Elastic Net/Lasso)",
            str(len(results.elastic_net_results.results)),
        )
        summary_table.add_row(
            "[bold]Convergent OTUs[/bold]",
            f"[bold]{len(results.convergent_otus)}[/bold]",
        )

        console.print(summary_table)
        console.print()

        # Success message
        console.print(
            Panel.fit(
                f"[bold green]✓ Analysis completed successfully![/bold green]\n\n"
                f"Results saved to:\n"
                f"  [cyan]{results.output_path}[/cyan]",
                border_style="green",
            )
        )
        console.print()

    except BioConvergenceError as e:
        console.print(f"\n[bold red]Error:[/bold red] {e}\n", style="red")
        raise typer.Exit(code=1)
    except KeyboardInterrupt:
        console.print("\n[yellow]Analysis interrupted by user[/yellow]\n")
        raise typer.Exit(code=130)
    except Exception as e:
        console.print(f"\n[bold red]Unexpected error:[/bold red] {e}\n", style="red")
        raise typer.Exit(code=1)


@app.command()
def validate(
    otu_table: Annotated[
        Path,
        typer.Option(
            "--otu-table",
            "-o",
            help="Path to OTU table file",
            exists=True,
        ),
    ],
    mapping_file: Annotated[
        Path,
        typer.Option(
            "--mapping-file",
            "-m",
            help="Path to mapping/metadata file",
            exists=True,
        ),
    ],
    treatment_column: Annotated[
        str,
        typer.Option(
            "--treatment-column",
            "-t",
            help="Name of metadata column",
        ),
    ],
    treatment1: Annotated[
        str,
        typer.Option("--treatment1", "-t1", help="First treatment group"),
    ],
    treatment2: Annotated[
        str,
        typer.Option("--treatment2", "-t2", help="Second treatment group"),
    ],
) -> None:
    """
    Validate input files without running analysis.

    Checks:
    - File existence and format
    - R installation and packages
    - Sample overlap
    - Treatment group validity
    """
    try:
        console.print("\n[cyan]Validating inputs...[/cyan]\n")

        validate_inputs(
            otu_table_path=otu_table,
            mapping_file_path=mapping_file,
            treatment_column=treatment_column,
            treatment_groups=(treatment1, treatment2),
        )

        console.print("[bold green]✓ All validation checks passed![/bold green]\n")

    except BioConvergenceError as e:
        console.print(f"[bold red]Validation failed:[/bold red] {e}\n", style="red")
        raise typer.Exit(code=1)


@app.command()
def config_template() -> None:
    """Generate a template configuration file."""
    template = """# BioConvergence Configuration Template
# All settings can be overridden with BC_ environment variables

# Analysis parameters
BC_Q_VALUE_THRESHOLD=0.05
BC_OUTLIER_IQR_MULTIPLIER=5.0

# Elastic Net parameters (comma-separated)
BC_ELASTIC_NET_ALPHAS=[0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0]

# Cross-validation settings
BC_CV_TYPE_MEASURE=deviance  # Options: deviance, class, auc, mse, mae
BC_FAMILY_DISTRIBUTION=binomial  # Options: gaussian, binomial, poisson, multinomial

# Computational parameters
BC_N_CORES=4

# Model selection
BC_BIC_PREFERENCE=true  # Use BIC (true) or AIC (false)

# Output settings
BC_OUTPUT_DIR=output_bioconvergence
BC_LOG_LEVEL=INFO  # Options: DEBUG, INFO, WARNING, ERROR, CRITICAL
BC_SAVE_INTERMEDIATE=true

# R script settings
BC_R_TIMEOUT=3600  # Timeout in seconds
"""

    output_file = Path(".env.bioconvergence")
    output_file.write_text(template)

    console.print(
        f"\n[green]✓ Configuration template written to:[/green] {output_file}\n"
    )
    console.print("Edit this file and use it with: --config .env.bioconvergence\n")


if __name__ == "__main__":
    app()
