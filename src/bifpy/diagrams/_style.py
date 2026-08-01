"""Shared, private styling and layout helpers used by both
bifpy.diagrams._bifurcation and bifpy.diagrams._solution - the
handful of matplotlib mechanics the two diagram functions have in
common (which marker shape marks which kind of special point, how to
pick colors that respect the caller's own active matplotlib style, and
how to resolve a 2D-or-3D Axes to draw onto), factored out once so
neither module has to duplicate it, or risk the two drifting apart.

Nothing in this module is part of bifpy's public API - see
bifpy.diagrams's own __init__.py for what is.
"""

import itertools

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

from bifpy import results

DEFAULT_POINT_TYPE_MARKERS = {
    results.PointType.REGULAR: None,
    results.PointType.BRANCH_POINT: "s",
    results.PointType.FOLD: "^",
    results.PointType.HOPF_BIFURCATION: "o",
    results.PointType.PERIOD_DOUBLING: "d",
    results.PointType.TORUS: "D",
    results.PointType.END_POINT: "x",
    results.PointType.ABNORMAL_TERMINATION: "X",
    results.PointType.USER_SPECIFIED_OUTPUT: ".",
    results.PointType.USER_SPECIFIED_VALUE: "v",
    results.PointType.BOGDANOV_TAKENS: "P",
    results.PointType.CUSP: "*",
    results.PointType.ZERO_HOPF: "h",
    results.PointType.GENERALIZED_HOPF: "H",
    results.PointType.FOLD_FLIP: "<",
    results.PointType.FOLD_TORUS: ">",
    results.PointType.FLIP_TORUS: "p",
    results.PointType.TORUS_TORUS: "8",
    results.PointType.RESONANCE_1_1: "1",
    results.PointType.RESONANCE_1_2: "2",
    results.PointType.RESONANCE_1_3: "3",
    results.PointType.RESONANCE_1_4: "4",
}
"""bifpy's own default marker glyph for each kind of special point
(see results.PointType), used by both diagram functions whenever a
caller does not override one via their own point_markers argument.
REGULAR maps to None - an ordinary point is drawn as part of the plain
curve, never its own marker, since marking every one of the possibly
thousands of ordinary points a continuation run computes would
overwhelm the very special points these markers exist to highlight.

These are bifpy's own default choice, not a reproduction of any
particular Auto-07p installation's own PLAUT/PLAUT04 resource file -
the manual documents its own marker/color choices as end-user
configuration, not fixed values, so there is no single fixed default to
reproduce. Chosen only to be visually distinguishable from each other
using matplotlib's own built-in marker characters, with no custom
marker paths required.
"""

DEFAULT_POINT_TYPE_COLORS = {
    results.PointType.REGULAR: None,
    results.PointType.FOLD: "#E69F00",
    results.PointType.BRANCH_POINT: "#56B4E9",
    results.PointType.HOPF_BIFURCATION: "#009E73",
    results.PointType.PERIOD_DOUBLING: "#F0E442",
    results.PointType.TORUS: "#0072B2",
    results.PointType.END_POINT: "#000000",
    results.PointType.USER_SPECIFIED_VALUE: "#D55E00",
    results.PointType.ABNORMAL_TERMINATION: "#CC79A7",
    results.PointType.USER_SPECIFIED_OUTPUT: "#E69F00",
    results.PointType.BOGDANOV_TAKENS: "#56B4E9",
    results.PointType.CUSP: "#009E73",
    results.PointType.ZERO_HOPF: "#F0E442",
    results.PointType.GENERALIZED_HOPF: "#0072B2",
    results.PointType.FOLD_FLIP: "#000000",
    results.PointType.FOLD_TORUS: "#D55E00",
    results.PointType.FLIP_TORUS: "#CC79A7",
    results.PointType.TORUS_TORUS: "#E69F00",
    results.PointType.RESONANCE_1_1: "#56B4E9",
    results.PointType.RESONANCE_1_2: "#009E73",
    results.PointType.RESONANCE_1_3: "#F0E442",
    results.PointType.RESONANCE_1_4: "#0072B2",
}
"""bifpy's own default, *fixed* color for each kind of special point
(see results.PointType), used by coloring="type" (on both diagram
functions) whenever a caller does not override one via their own
point_colors argument. REGULAR maps to None, matching
DEFAULT_POINT_TYPE_MARKERS's own reasoning - an ordinary point has no
marker to color in the first place.

Deliberately a fixed mapping, not assign_category_colors's own "first
seen, drawn from an endlessly repeated color_list" scheme every other
coloring option uses: that scheme assigns colors by *draw order*, so
the same point type gets a different color from one diagram to the
next depending on which other types happen to appear alongside it and
in what order - a real inconsistency (the same PointType.END_POINT
marker rendering blue in one figure and orange in another) that
coloring="type" existing specifically to make a point type visually
identifiable would otherwise undermine. A fixed mapping instead gives
every call to either diagram function, in any script, the same color
for the same point type, independent of what else is on the plot.

The eight colors used are the Okabe-Ito palette (Okabe & Ito, "Color
Universal Design", 2008), chosen for the same reason
chemical_reaction_chain_hopf_continuation.py's own STABLE_COLOR/
UNSTABLE_COLOR are user-specified rather than matplotlib's own tab10
defaults: visually distinct and colorblind-safe, not an arbitrary
library default. There are more point types than palette colors, so
the mapping above cycles through the eight, in a deliberately chosen
order (not results.PointType's own declaration order) that keeps the
point types most likely to appear together in the same diagram - FOLD,
BRANCH_POINT, HOPF_BIFURCATION, PERIOD_DOUBLING, TORUS, END_POINT,
USER_SPECIFIED_VALUE, ABNORMAL_TERMINATION - each on its own distinct
color; only the rarer codimension-two point types (BOGDANOV_TAKENS
onward) ever repeat a color, and even then remain distinguishable by
their own distinct marker shape (see DEFAULT_POINT_TYPE_MARKERS).
"""

NEUTRAL_CURVE_COLOR = "#808080"
"""The curve color coloring="type" draws with (on both diagram
functions), leaving color_list entirely for the point-type markers
that coloring option exists to distinguish - a curve colored from
color_list too (color_list[0], as an earlier version of this module
did) is not actually neutral, just whatever the first color in the
active cycle happens to be, and could clash or be confused with one of
the marker colors above. A fixed, plain gray is unambiguously neither.
"""


def resolve_color_list(color_list):
    """Returns color_list unchanged if the caller supplied one,
    otherwise the color sequence matplotlib's own currently active
    style is already using.

    plt.rcParams['axes.prop_cycle'] reflects whatever
    plt.style.use(...)/rcParams customization is in effect (including
    the ordinary default, when neither has been touched), so a
    diagram's own default coloring always matches the rest of a
    caller's figure, rather than a color choice frozen into bifpy
    itself regardless of the caller's own style.

    Deliberately reads the *global* rcParams cycle rather than calling
    the target Axes's own private _get_lines.get_next_color() (which
    would also work, but mutates that Axes's own cycle position as a
    side effect - advancing it in a way that would change which color
    an unrelated, later ax.plot() call on the same Axes gets, merely
    because a diagram happened to read from it first).

    :param color_list: A caller-supplied sequence of matplotlib color
        specifications, or None to use the active style's own cycle.
    :type color_list: collections.abc.Sequence[str] | None
    :return: color_list itself if not None, otherwise the active color
        cycle.
    :rtype: collections.abc.Sequence[str]
    """
    if color_list is not None:
        return color_list
    return plt.rcParams["axes.prop_cycle"].by_key()["color"]


def assign_category_colors(categories, color_list):
    """Assigns each distinct value appearing in categories its own
    color, drawn in turn from an endlessly repeated color_list, in the
    order each value is first seen.

    This is the shared mechanism behind every coloring option (on both
    diagram functions) that colors by a discrete category - a branch
    number, a point label, and so on - rather than by point type (see
    bifpy.diagrams._curves.draw_curve's own marker_colors argument for
    that one instead, which colors individual special-point markers,
    not a whole curve).

    :param categories: The category value for each point/curve to be
        colored, in drawing order. May repeat a value any number of
        times; every repeat is assigned the same color as its first
        occurrence.
    :type categories: collections.abc.Iterable
    :param color_list: Colors to cycle through - see
        resolve_color_list.
    :type color_list: collections.abc.Sequence[str]
    :return: A mapping from each distinct category value to its
        assigned color.
    :rtype: dict
    """
    palette = itertools.cycle(color_list)
    assigned = {}
    for category in categories:
        if category not in assigned:
            assigned[category] = next(palette)
    return assigned


def resolve_axes(ax, three_dimensional):
    """Resolves the Axes a diagram function should draw onto, and
    validates that ax matches the request if the caller already
    supplied one.

    Deliberately never creates a new Figure when ax is already given -
    only in that case does a diagram compose cleanly with a caller's
    own figure layout (plt.subplots grids, matplotlib.gridspec.GridSpec,
    ax.twinx(), shared axes, ...), since drawing only onto the Axes it
    was handed, and nothing else, is what makes that possible.

    When ax is not given: matplotlib.pyplot.gca() for a 2D diagram,
    matching every ordinary matplotlib plotting function's own
    convention of drawing onto "the current axes" (creating one, on
    the current figure, if none exists yet) - but plt.gca()
    specifically only when three_dimensional is false, since it would
    otherwise return whatever 2D axes already happens to be current
    (or create a new 2D one) rather than the 3D axes a 3D diagram
    needs; a fresh 3D Axes is created instead, on the current figure,
    via Figure.add_subplot(projection="3d").

    plt.gca() is itself re-validated against three_dimensional exactly
    like a caller-supplied ax is (see the ValueError case below) - it
    can return a 3D Axes too, if that happens to already be the
    current axes on the current figure (for example, left over from an
    earlier 3D diagram drawn without explicitly starting a new
    figure), which a 2D diagram must not then silently draw onto.

    :param ax: The Axes the caller supplied, or None to resolve one.
    :type ax: matplotlib.axes.Axes | None
    :param three_dimensional: Whether the diagram being drawn needs a
        3D Axes (an mpl_toolkits.mplot3d.Axes3D) rather than an
        ordinary 2D one.
    :type three_dimensional: bool
    :return: The Axes to draw onto.
    :rtype: matplotlib.axes.Axes
    :raises ValueError: if ax was given but its own dimensionality
        (whether it is an Axes3D) does not match three_dimensional -
        matplotlib cannot convert an existing Axes between the two in
        place, so this must be resolved by the caller, not silently
        worked around.
    """
    if ax is None:
        if three_dimensional:
            return plt.gcf().add_subplot(projection="3d")
        ax = plt.gca()
    is_3d = isinstance(ax, Axes3D)
    if three_dimensional and not is_3d:
        raise ValueError(
            "a z axis was given, which needs a 3D Axes, but ax is a 2D Axes - "
            "matplotlib cannot convert one to the other in place; pass an Axes "
            "already created with projection=\"3d\" (or omit ax and let this "
            "function create one), or omit z for a 2D diagram."
        )
    if not three_dimensional and is_3d:
        raise ValueError(
            "no z axis was given, but ax is a 3D Axes - pass a 2D Axes (or omit "
            "ax and let this function create one), or give z for a 3D diagram."
        )
    return ax
