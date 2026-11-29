"""Comparison experiments (milestone M4): a pipeline × cohorts → unit-level summaries."""
from .run import ExperimentPlan, Experiments
from .spec import ExperimentSpec, load

__all__ = ["ExperimentPlan", "ExperimentSpec", "Experiments", "load"]
