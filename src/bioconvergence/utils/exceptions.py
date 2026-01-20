"""Custom exceptions for BioConvergence."""


class BioConvergenceError(Exception):
    """Base exception for all BioConvergence errors."""

    pass


class DataLoadError(BioConvergenceError):
    """Raised when data loading fails."""

    pass


class ValidationError(BioConvergenceError):
    """Raised when data validation fails."""

    pass


class RScriptError(BioConvergenceError):
    """Raised when R script execution fails."""

    def __init__(self, script_name: str, return_code: int, stderr: str):
        self.script_name = script_name
        self.return_code = return_code
        self.stderr = stderr
        super().__init__(
            f"R script '{script_name}' failed with return code {return_code}:\n{stderr}"
        )


class ConfigurationError(BioConvergenceError):
    """Raised when configuration is invalid."""

    pass


class ConvergenceAnalysisError(BioConvergenceError):
    """Raised when convergence analysis fails."""

    pass
