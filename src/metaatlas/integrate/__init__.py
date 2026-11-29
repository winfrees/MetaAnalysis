"""Multimodal integration (milestone M6): harmonised cell types, the donor × modality table,
cross-modal concordance and integration plug-ins."""
from .hierarchy import Hierarchy, apply, build_mappings
from .run import Integrations
from .spec import IntegrationSpec, load

__all__ = ["Hierarchy", "IntegrationSpec", "Integrations", "apply", "build_mappings", "load"]
