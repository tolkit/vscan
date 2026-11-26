"""Classify DNA-virus loci as fossil, reactivatable or episomal.

Part of `vscan`.  The question this package answers, for a viral sequence
sitting in a eukaryotic genome, is which of three things it is:

``integrated_silenced``
    a fossil: integrated and not capable of reactivating
``integrated_reactivatable``
    integrated, intact and de-repressed enough to release virus
``episomal``
    a free, replicating molecule

and, when the evidence does not support any of them, ``unresolved``.

The modules:

`schema`
    the data contract — candidate loci, calls, truth rows, and their TSVs
`evidence`
    tool output in, channel states out; every numeric cutoff lives here
`classify`
    the decision procedure, including the rule that only host-flanking
    context and read circularity may settle integrated versus free
`benchmark`
    precision, recall, F1, the confusion matrix and the margin sweep
`lod`
    limit of detection from the spike-in series, and the depth it implies
`truthset`
    the fillable truth-set template and its validator
`plots`
    the two pilot figures
"""

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "benchmark",
    "classify",
    "evidence",
    "lod",
    "plots",
    "schema",
    "truthset",
]
