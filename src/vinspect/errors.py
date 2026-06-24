class VinspectError(Exception):
    """Base exception for vinspect."""


class SampleAlignmentError(VinspectError):
    """Raised when genotype and sample tables cannot be aligned safely."""


class GeneLookupError(VinspectError):
    """Raised when a gene identifier cannot be resolved."""


class VariantLookupError(VinspectError):
    """Raised when requested variants cannot be found."""


class MaskLookupError(VinspectError):
    """Raised when a mask cannot be resolved."""


class UnsupportedVCFError(VinspectError):
    """Raised when the loader encounters unsupported VCF content."""
