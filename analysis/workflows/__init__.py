"""
Workflow modules. Importing this package registers every available workflow.

Each workflow is added one at a time by importing its module here.
"""

from . import pcoa       # noqa: F401  PCoA (precomputed)
from . import fws        # noqa: F401  Fws by population
from . import njt        # noqa: F401  neighbour-joining tree
from . import plink_pca  # noqa: F401  PLINK2 PCA (recompute)
from . import freq_heatmap     # noqa: F401  allele-frequency heatmap (F3)
from . import fst             # noqa: F401  pairwise Fst (F3)
from . import diversity       # noqa: F401  diversity / Tajima's D (F3)
from . import selection_scan  # noqa: F401  selection scans H12/iHS/XP-EHH (F4)
from . import haplotype_network  # noqa: F401  haplotype network (F4)
from . import freq_space_time    # noqa: F401  frequencies over space & time (F4)
