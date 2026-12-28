"""Annotate SAGE variants with PAVE."""

from .inputs import PaveAnnotations, PaveReference
from .task import pave

__all__ = ["PaveAnnotations", "PaveReference", "pave"]
