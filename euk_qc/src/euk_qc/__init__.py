"""euk_qc: contamination and quality check for eukaryotic (algal) bins.

A rebuild, from Ryan Xu's published descriptions, of the eukaryote
confirmation step of his genome-discovery pipeline (Tiara domain labels,
BUSCO-style marker completeness, a two-stage host-DNA veto), extended for
algae: prokaryote decontamination that does not mistake plastids and
mitochondria for bacteria, organelle separation, a GUNC-style chimera check
from protein taxon votes, and an algal-identity call.

Pure Python standard library, so it runs unchanged on Windows and Linux.
"""

__version__ = "0.1.0"
