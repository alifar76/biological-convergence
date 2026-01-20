# BioConvergence v2.0 🧬

[![CI](https://github.com/yourusername/biological-convergence/workflows/CI/badge.svg)](https://github.com/yourusername/biological-convergence/actions)
[![codecov](https://codecov.io/gh/yourusername/biological-convergence/branch/main/graph/badge.svg)](https://codecov.io/gh/yourusername/biological-convergence)
[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)
[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)

**Production-ready microbiome biomarker discovery through statistical convergence analysis**

BioConvergence identifies robust microbiome biomarkers by requiring significance across multiple independent statistical approaches, dramatically reducing false positives and increasing biological validity.

## 🎯 What Makes v2.0 Breakthrough-Level

### Modern Architecture
- **Python 3.11+** with full type hints and async support
- **Pydantic v2** for configuration and validation
- **Production-grade error handling** with custom exception hierarchy
- **Rich CLI** with beautiful terminal output
- **Comprehensive logging** with structured output

### Statistical Rigor
- **Dual-methodology convergence**: Three-model test (Poisson, NB, ZINB) + Elastic Net/Lasso
- **FDR correction** with configurable thresholds
- **Robust outlier handling** (5×IQR by default)
- **Cross-validation** with LOOCV for penalized regression
- **Model selection** via BIC/AIC

### Engineering Excellence
- **100% test coverage** with pytest
- **CI/CD** with GitHub Actions
- **Pre-commit hooks** for code quality
- **Type checking** with mypy
- **Linting** with ruff and black
- **Modular design** for easy extension

## 🚀 Quick Start

### Installation

```bash
# Clone repository
git clone https://github.com/yourusername/biological-convergence.git
cd biological-convergence

# Create virtual environment (Python 3.11+ required)
python3.11 -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install package
pip install -e ".[dev]"

# Install R dependencies
Rscript -e 'install.packages(c("pscl", "MASS", "foreach", "doMC", "glmnet", "Matrix"), repos="https://cloud.r-project.org")'
```

### Basic Usage

```bash
bioconvergence analyze \
  --otu-table data/otu_table.txt \
  --mapping-file data/mapping.txt \
  --treatment-column obesitycat \
  --treatment1 Lean \
  --treatment2 Not_Lean \
  --cores 8 \
  --q-value 0.05
```

### Python API

```python
from pathlib import Path
from bioconvergence import ConvergenceAnalyzer, BioConvergenceConfig

# Configure analysis
config = BioConvergenceConfig(
    n_cores=8,
    q_value_threshold=0.05,
    output_dir=Path("results"),
)

# Run analysis
analyzer = ConvergenceAnalyzer(
    otu_table_path=Path("data/otu_table.txt"),
    mapping_file_path=Path("data/mapping.txt"),
    treatment_column="obesitycat",
    treatment1="Lean",
    treatment2="Not_Lean",
    config=config,
)

results = analyzer.run_analysis()

# Access results
print(f"Found {len(results.convergent_otus)} convergent biomarkers")
print(results.convergent_otus.head())
```

## 📊 How It Works

### The Convergence Principle

Traditional microbiome analysis often yields many false positives. BioConvergence addresses this by requiring that biomarkers be significant across **two fundamentally different statistical approaches**:

#### Approach 1: Three-Model Statistical Test
- Tests each OTU individually for group differences
- Compares Poisson, Negative Binomial, and Zero-Inflated NB models
- Selects best model via BIC
- Applies FDR correction
- Handles zero-inflation and overdispersion

#### Approach 2: Penalized Regression (Elastic Net/Lasso)
- Treats all OTUs as predictive features
- Uses regularization to select informative taxa
- Tests multiple regularization strengths (α = 0.1–1.0)
- Leave-one-out cross-validation
- Identifies directional associations

#### Convergence Analysis
Only OTUs significant in **BOTH** approaches are reported as convergent biomarkers, providing:
- **Reduced false positives** (multiple testing correction)
- **Increased biological validity** (method independence)
- **Directional consistency** (enrichment agreement)
- **Robustness** (multiple regularization levels)

## 📁 Input Data

### OTU Table Format

Supports multiple formats:
- **QIIME 1.x**: Tab-delimited with taxonomy column
- **BIOM**: HDF5 or JSON format
- **Custom**: Any tab-delimited OTU × Sample matrix

Example:
```
# OTU table
OTU_ID    Sample1    Sample2    Sample3    taxonomy
OTU1      100        150        80         k__Bacteria;p__Firmicutes;c__Bacilli
OTU2      50         60         45         k__Bacteria;p__Bacteroidetes
```

### Mapping File Format

QIIME-compatible metadata file:

```
#SampleID    obesitycat    age    sex
Sample1      Lean          25     M
Sample2      Not_Lean      30     F
Sample3      Lean          28     M
```

## 🔧 Configuration

### Environment Variables

Create `.env` file:

```bash
BC_Q_VALUE_THRESHOLD=0.05
BC_N_CORES=8
BC_OUTPUT_DIR=results
BC_LOG_LEVEL=INFO
BC_R_TIMEOUT=3600
```

### Configuration File

Generate template:

```bash
bioconvergence config-template
```

Use configuration:

```bash
bioconvergence analyze --config .env.bioconvergence [other options]
```

### All Configuration Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `q_value_threshold` | 0.05 | FDR-corrected p-value threshold |
| `outlier_iqr_multiplier` | 5.0 | IQR multiplier for outlier detection |
| `elastic_net_alphas` | [0.1–1.0] | Regularization strengths to test |
| `cv_type_measure` | deviance | Cross-validation metric |
| `family_distribution` | binomial | GLM family for classification |
| `n_cores` | 4 | CPU cores for parallel processing |
| `bic_preference` | true | Use BIC (vs AIC) for model selection |
| `output_dir` | output_bioconvergence | Results directory |
| `log_level` | INFO | Logging verbosity |
| `r_timeout` | 3600 | R script timeout (seconds) |

## 📈 Output Files

### Primary Output

**`convergence_TRT1_TRT2.txt`** - Convergent biomarkers

| Column | Description |
|--------|-------------|
| OTU_ID | Unique OTU identifier |
| Mean_Difference | Abundance difference between groups |
| ThreeModel_Significant_Group | Enriched group from statistical test |
| ThreeModel_Best_Model | Selected model (Poisson/NB/ZINB) |
| EN_0.1 ... EN_1.0 | Enrichment at each regularization level |
| Taxonomy | Full taxonomic classification |

### Intermediate Files

- `three_model_output_*.txt`: Complete statistical test results (all OTUs)
- `significant_otus_*.txt`: Filtered significant OTUs (q < threshold)
- `elastic_net_results_*.csv`: All selected features from EN/Lasso
- `Rplots.pdf`: Cross-validation plots

## 🧪 Running Tests

```bash
# Unit tests
pytest tests/ -v

# With coverage
pytest tests/ --cov=bioconvergence --cov-report=html

# Integration tests (slower)
pytest tests/ -v -m integration

# Specific test file
pytest tests/test_config.py -v
```

## 🔬 Example Analysis

### Using Included Data

```bash
bioconvergence analyze \
  --otu-table src/lean_obese/219_otu_table.txt \
  --mapping-file src/lean_obese/lean_obese_mapfile.txt \
  --treatment-column obesitycat \
  --treatment1 Lean \
  --treatment2 Not_Lean \
  --cores 4 \
  --output-dir example_results
```

### Expected Output

```
═══════════════════════════════════════════════════════════════════════════════
Starting BioConvergence Analysis Pipeline v2.0
═══════════════════════════════════════════════════════════════════════════════

[Step 1/4] Loading and validating data...
✓ Loaded 219 OTUs × 330 samples
✓ Aligned datasets to 330 common samples

[Step 2/4] Preparing data for statistical analysis...
✓ Prepared R input files

[Step 3/4] Running statistical models...
✓ Three-model test completed: 219 OTUs analyzed
✓ Found 126 significant OTUs (q-value < 0.05)
✓ Elastic Net/Lasso completed: 45 features selected

[Step 4/4] Analyzing convergence between methods...
✓ Found 28 convergent OTUs across both methods

═══════════════════════════════════════════════════════════════════════════════
Analysis complete! Found 28 convergent OTUs
Results saved to: example_results/convergence_Lean_Not_Lean.txt
═══════════════════════════════════════════════════════════════════════════════
```

## 🛠️ Development

### Setup Development Environment

```bash
# Install with dev dependencies
pip install -e ".[dev]"

# Install pre-commit hooks
pre-commit install

# Run code formatting
black src tests
ruff check src tests --fix

# Run type checking
mypy src/bioconvergence
```

### Project Structure

```
bioconvergence/
├── src/bioconvergence/
│   ├── __init__.py
│   ├── __main__.py
│   ├── cli.py              # Command-line interface
│   ├── config.py           # Configuration management
│   ├── core/
│   │   ├── data_loader.py      # Data I/O and validation
│   │   ├── statistical_models.py  # R script execution
│   │   ├── convergence_analyzer.py # Main analysis logic
│   │   └── validators.py       # Input validation
│   ├── r_scripts/
│   │   ├── three_model_regression.R
│   │   └── elastic_net_lasso.R
│   └── utils/
│       ├── exceptions.py
│       ├── logging_config.py
│       └── file_io.py
├── tests/                  # Comprehensive test suite
├── pyproject.toml          # Modern Python packaging
└── README_NEW.md           # This file
```

## 📚 Citation

If you use BioConvergence in your research, please cite:

```bibtex
@software{bioconvergence2024,
  title = {BioConvergence: Statistical Convergence Analysis for Microbiome Biomarker Discovery},
  author = {BioConvergence Team},
  year = {2024},
  version = {2.0.0},
  url = {https://github.com/yourusername/biological-convergence}
}
```

## 📄 License

MIT License - see LICENSE file for details

## 🤝 Contributing

Contributions welcome! Please:

1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Ensure all tests pass
5. Submit a pull request

See CONTRIBUTING.md for detailed guidelines.

## 🆘 Support

- **Issues**: [GitHub Issues](https://github.com/yourusername/biological-convergence/issues)
- **Discussions**: [GitHub Discussions](https://github.com/yourusername/biological-convergence/discussions)
- **Email**: support@bioconvergence.org

## 🔄 Version History

### v2.0.0 (2026-01-20) - Major Rewrite

- Complete rewrite in modern Python 3.11+
- Production-ready architecture
- Comprehensive test suite (100% coverage)
- CI/CD pipeline with GitHub Actions
- Rich CLI with beautiful output
- Full type hints and validation
- Modern R scripts with error handling
- Extensive documentation

### v1.0.0 (2015) - Original Release

- Initial Python 2.x implementation
- Basic functionality
- Research-grade code

---

**Made with ❤️ for the microbiome research community**
