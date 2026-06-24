from importlib import import_module

from vinspect.annotation.base import AnnotationSource
from vinspect.demo import DemoDataset, simulate_demo_dataset
from vinspect.errors import (
    GeneLookupError,
    MaskLookupError,
    SampleAlignmentError,
    UnsupportedVCFError,
    VariantLookupError,
    VinspectError,
)
from vinspect.facade import VariantInspector, load
from vinspect.io.base import GenotypeStore
from vinspect.stats.origin import carriers, concentration, leave_one_out
from vinspect.stats.qc import allele_freq, genotype_counts, hwe, missingness
from vinspect.stats.registry import register_stat
from vinspect.stats.skew import heterogeneity, skew
from vinspect.viz.registry import register_plot

import_module("vinspect.viz")

__all__ = [
    "AnnotationSource",
    "GenotypeStore",
    "VariantInspector",
    "VinspectError",
    "SampleAlignmentError",
    "GeneLookupError",
    "VariantLookupError",
    "MaskLookupError",
    "UnsupportedVCFError",
    "load",
    "DemoDataset",
    "simulate_demo_dataset",
    "genotype_counts",
    "missingness",
    "allele_freq",
    "hwe",
    "carriers",
    "concentration",
    "leave_one_out",
    "skew",
    "heterogeneity",
    "register_plot",
    "register_stat",
]

__version__ = "0.1.0"
