"""BioConvergence: Production-ready microbiome biomarker discovery.

A modern implementation of convergence-based statistical analysis for
identifying robust biomarkers across multiple analytical approaches.
"""

__version__ = "2.0.0"
__author__ = "BioConvergence Team"

from bioconvergence.core.convergence_analyzer import ConvergenceAnalyzer
from bioconvergence.core.data_loader import DataLoader

__all__ = ["ConvergenceAnalyzer", "DataLoader", "__version__"]
