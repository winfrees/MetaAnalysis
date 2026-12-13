"""Unsupervised analysis across the atlas (extension E4): reduce, integrate and cluster cells of
many datasets, check the quality, and fit trajectories between user-defined cell states.

- `spec`: the analysis spec (`AnalysisSpec`, `load`);
- `methods`: the methods on arrays (PCA, Harmony, Leiden, stability, markers, LISI, diffusion
  maps, Slingshot through vtea-core);
- `states`: cell states (`CellState`, `StateRegistry`);
- `run`: `Analyses`, the registry of analysis versions and their runs.

Embeddings, clusters and pseudotime describe cells; comparisons between cohorts are made on
donor-level summaries (PLAN §6). Optional packages (the `unsupervised` extra): harmonypy,
leidenalg (with igraph), and vtea-core for trajectories.
"""
from .run import Analyses
from .spec import AnalysisSpec, load
from .states import CellState, StateRegistry

__all__ = ["Analyses", "AnalysisSpec", "CellState", "StateRegistry", "load"]
