"""
MPACT
Copyright 2026, Robert M. Samples

The settings of one analysis, as one typed value.

``MSFaST.analysis_parameters`` is an empty object that its callers (the
desktop app, MPACT Web, saved .mpct sessions) fill with attributes, and every
pipeline stage used to read the ones it needed straight off it, each with its
own default for the optional ones. ``AnalysisSettings`` lists all of them in
one place with those defaults, and ``from_params`` reads one in from such an
object. The stages themselves now take plain arguments, so this module is the
only code that knows the attribute names.

The defaults are the published method with every beta filter off. The
thresholds without a default in the old code (they had to be set) default to
MPACT Web's settings form; ``from_params`` still requires them, as before.
"""

from dataclasses import dataclass, field, fields
from typing import Any, Optional

# Read on every run, so the old code needed them set whatever was switched on
# (analysisinfo.txt prints the thresholds and plot choices even when their
# stage is off).
_ALWAYS = ('relfil', 'grpave', 'blnkfltr', 'CVfil', 'decon', 'prperr', 'FC', 'Ttest',
           'cvthresh', 'ringingwin', 'isopeakwin', 'dimerpeakwin', 'RTwin', 'maxisowin',
           'statstgrps', 'graphfilters', 'querylist',
           'MZRTplt', 'FC3Dplt', 'KMD', 'PCA', 'Dendrogram', 'Volcanoplt')

# Read only when the switch named alongside is on.
_WHEN_ON = {'merge': 'relfil', 'blnkgrp': 'blnkfltr', 'blankfilthresh': 'grpave',
            'cvparam': 'CVfil', 'deconthresh': 'decon'}


@dataclass
class AnalysisSettings:
    """Every setting the pipeline reads. Values are kept as given (no
    conversion), because analysisinfo.txt prints several of them as they are.
    """

    # --- stages of the published method ----------------------------------
    relfil: bool = True            # peak correction (mispicked peaks)
    merge: bool = True             # add corrected peaks' abundances to their parent
    grpave: bool = True            # group averages and the per-group ion lists
    blnkfltr: bool = False         # blank filter (needs blnkgrp)
    CVfil: bool = True             # CV (reproducibility) filter
    decon: bool = True             # in-source fragment deconvolution
    prperr: bool = True            # error propagation (needed by Ttest)
    FC: bool = False               # fold change between statstgrps
    Ttest: bool = False            # t-test and q-values between statstgrps

    # --- peak correction -------------------------------------------------
    ringingwin: float = 0.5
    isopeakwin: float = 0.01       # recorded in analysisinfo.txt only
    dimerpeakwin: float = 0.01
    RTwin: float = 0.005
    maxisowin: float = 4.0

    # --- blank filter and group ion lists ---------------------------------
    blnkgrp: str = ''
    blankfilthresh: float = 0.01

    # --- CV filter -------------------------------------------------------
    cvthresh: float = 0.2
    cvparam: str = 'median CV'     # or 'average CV'
    cvgate: bool = False           # beta: leave near-noise samples out of the CV
    cvgate_frac: float = 0.01

    # --- deconvolution ---------------------------------------------------
    deconthresh: float = 0.95

    # --- statistics ------------------------------------------------------
    statstgrps: list = field(default_factory=list)   # [group, reference group]

    # --- beta: mass defect filter ----------------------------------------
    mdfil: bool = False
    md_hi_slope: float = 0.00112
    md_hi_int: float = 0.03
    md_lo_slope: float = -0.00025
    md_lo_int: float = -0.03
    md_halogen: bool = False       # use the halogen lower bound below instead
    md_lo_slope_halogen: float = -0.0011
    md_lo_int_halogen: float = -0.05
    md_drop_early: bool = True

    # --- beta: peak correction ('beta' replaces the published filter) -----
    relfil_mode: str = 'legacy'
    iso_ppm: float = 3.0
    iso_max_n: int = 3
    iso_ratio_max: float = 0.70
    ring_ratio_max: float = 0.01
    ring_ppm: float = 800.0
    dimer_tol: float = 0.02
    corr_cut: float = 0.75         # also used by the adduct grouping
    corr_p: float = 0.05

    # --- beta: adduct grouping -------------------------------------------
    adductgrp: bool = False
    adduct_list: Optional[list] = None    # [(name, delta), ...]; None: positive defaults
    adduct_ppm: float = 3.0
    adduct_rt_win: Optional[float] = None  # None: RTwin
    adduct_mode: str = ''

    # --- beta: sample normalization --------------------------------------
    samplenorm: str = 'none'       # 'sum' or 'pqn' to switch it on
    samplenorm_skip: Optional[list] = None

    # --- Plot Feature Sets -----------------------------------------------
    querylist: list = field(default_factory=list)
    querydict: dict = field(default_factory=dict)

    # --- recorded in analysisinfo.txt only -------------------------------
    graphfilters: Any = field(default_factory=list)
    MZRTplt: bool = False
    FC3Dplt: bool = False
    KMD: bool = False
    PCA: bool = False
    Dendrogram: bool = False
    Volcanoplt: bool = False

    @classmethod
    def from_params(cls, params, check=True):
        """Read the settings off an ``analysis_parameters``-style object.

        Attributes it does not have keep their defaults. With ``check``, one
        the pipeline cannot do without raises AttributeError, as reading it
        off the object did before: the stage switches, the thresholds and
        plot choices recorded in analysisinfo.txt, and a stage's own settings
        when it is switched on. The file-based stage functions in filter.py
        and stats.py pass ``check=False``: they only ever read what they need.
        """
        values = {f.name: getattr(params, f.name) for f in fields(cls) if hasattr(params, f.name)}
        if check:
            needed = list(_ALWAYS)
            needed += [name for name, switch in _WHEN_ON.items() if values.get(switch)]
            if values.get('querylist'):
                needed.append('querydict')
            missing = [name for name in needed if name not in values]
            if missing:
                raise AttributeError('analysis parameters have no ' + ', '.join(missing))
        return cls(**values)

    @property
    def normalizing(self):
        """Whether the beta sample normalization runs."""
        return self.samplenorm in ('sum', 'pqn')

    def mass_defect_band(self):
        """(hi_slope, hi_int, lo_slope, lo_int) for filter.mass_defect_filter."""
        if self.md_halogen:
            return self.md_hi_slope, self.md_hi_int, self.md_lo_slope_halogen, self.md_lo_int_halogen
        return self.md_hi_slope, self.md_hi_int, self.md_lo_slope, self.md_lo_int

    def adduct_window(self):
        """The adduct grouping's retention time window."""
        return self.RTwin if self.adduct_rt_win is None else self.adduct_rt_win
