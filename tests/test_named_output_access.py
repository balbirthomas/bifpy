"""End-to-end test of name-based access to a completed run's own
results: bifpy.results.NamedValues (the tuple subclass wrapping
SolutionPoint.parameters/.state/.all_parameters, Tangent.parameters/
.state, and the equivalent fields on every mesh-based orbit type) and
SolutionBranch.__getitem__/__contains__ (whole-branch column access,
mirroring real Auto-07p's own Pointset.__getitem__ - see the manual's
own motivating example, pylab.plot(br['rho'], br['x'])).

This is the output-side half of Task #98 - the parnames=/unames=
arguments to run/restart (see
bifpy.auto._process._apply_names, and test_parnames_unames.py for the
input-side half: resolving a name in icu/uzr/uzstop/thl/thu). Every
field this wraps still behaves exactly like the plain tuple it used to
be for int indexing/iteration/equality - only str/list/slice/None
indexing is new - so several tests below deliberately check that
old-style access still works unchanged, not just that the new access
does.
"""

import math

import pytest

from bifpy import auto


def _sqrt_branch_func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _sqrt_branch_stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _sqrt_branch_settings():
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5, iid=0,
    )


def test_named_values_backward_compatible_with_plain_tuple_access():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"}, unames={1: "u"},
    )
    point = result.branches[0].points[-1]

    assert isinstance(point.parameters, tuple)
    assert point.parameters == (point.parameters[0],)
    assert point.parameters[0] == point.parameters["p"]
    assert list(point.parameters) == [point.parameters[0]]
    assert len(point.parameters) == 1
    for value in point.parameters:
        assert math.isclose(value, 6.25, rel_tol=1e-6)


def test_named_values_string_and_int_index_agree():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"}, unames={1: "u"},
    )
    point = result.branches[0].points[-1]

    assert point.parameters["p"] == point.parameters[0]
    assert point.state["u"] == point.state[0]
    assert point.parameters.names == ("p",)
    assert point.state.names == ("u",)
    assert math.isclose(point.parameters["p"], 6.25, rel_tol=1e-6)
    assert math.isclose(point.state["u"], 2.5, rel_tol=1e-6)


def test_named_values_missing_name_raises_key_error():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], parnames={1: "p"},
    )
    point = result.branches[0].points[-1]
    with pytest.raises(KeyError):
        point.parameters["not_registered"]


def test_named_values_out_of_range_int_raises_index_error():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], parnames={1: "p"},
    )
    point = result.branches[0].points[-1]
    with pytest.raises(IndexError):
        point.parameters[5]


def test_named_values_placeholder_names_without_any_parnames_unames():
    """Auto-07p's own real AUTOParameters.__init__ auto-fills a
    placeholder name ("PAR(%d)"%(i+1)) for any unnamed position -
    bifpy mirrors this exactly, so name-based access still works (via
    the placeholder) even when a caller never registers any real
    names at all.
    """
    result = auto.run(_sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(), icu=[1])
    point = result.branches[0].points[-1]

    assert point.parameters.names == ("PAR(1)",)
    assert point.state.names == ("U(1)",)
    assert point.parameters["PAR(1)"] == point.parameters[0]
    assert point.state["U(1)"] == point.state[0]


def test_named_values_list_index_returns_a_named_sub_object():
    """The case the user's own directive most explicitly settled:
    values[['alpha', 'beta']] must return a smaller NamedValues, not
    just a plain tuple of raw numbers - matching real Auto-07p's own
    Point.__getitem__ exactly, regardless of whether this pattern has
    an obvious use for a single-parameter model like this test's own.
    """
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], parnames={1: "p"},
    )
    point = result.branches[0].points[-1]

    sub = point.parameters[["p"]]
    assert isinstance(sub, auto.NamedValues)
    assert sub.names == ("p",)
    assert sub[0] == point.parameters[0]
    assert sub["p"] == point.parameters[0]

    # A slice and None both work the same way (see NamedValues's own
    # docstring: None is equivalent to [:]).
    assert point.parameters[:] == point.parameters
    assert isinstance(point.parameters[:], auto.NamedValues)
    assert point.parameters[None].names == point.parameters.names


def test_named_values_list_index_preserves_order_and_allows_repeats():
    def func(state, parameters):
        return [state[0] ** 2 - parameters[0] - parameters[1]]

    def stpnt(state, parameters, normalized_time):
        state[0] = math.sqrt(2.0)
        parameters[0] = 1.0
        parameters[1] = 1.0

    settings = dict(_sqrt_branch_settings(), npar=2)
    result = auto.run(
        func, stpnt, settings, icu=[1], parnames={1: "alpha", 2: "beta"},
    )
    point = result.branches[0].points[0]
    all_params = point.all_parameters

    reordered = all_params[["beta", "alpha", "alpha"]]
    assert reordered.names == ("beta", "alpha", "alpha")
    assert reordered[0] == all_params["beta"]
    assert reordered[1] == reordered[2] == all_params["alpha"]


def test_tangent_parameters_and_state_are_named():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], parnames={1: "p"}, unames={1: "u"},
    )
    # u**2 - p has no fold (monotonic) - any labeled point has a
    # Tangent, not just a FOLD one (see SolutionPoint.tangent's own
    # docstring).
    labeled = next(pt for pt in result.branches[0].points if pt.is_labeled)
    assert labeled.tangent is not None
    assert labeled.tangent.parameters.names == ("p",)
    assert labeled.tangent.state.names == ("u",)
    # active_parameters itself stays a plain tuple of ints (an index
    # list, not a value tuple - nothing to name).
    assert labeled.tangent.active_parameters == (1,)


def test_periodic_orbit_mesh_state_and_tangent_are_named():
    def func(state, parameters):
        x, y = state[0], state[1]
        omega = parameters[0]
        return [
            x - omega * y - x * (x ** 2 + y ** 2),
            omega * x + y - y * (x ** 2 + y ** 2),
        ]

    def stpnt(state, parameters, normalized_time):
        parameters[0] = 1.0
        parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi
        state[0] = math.cos(2 * math.pi * normalized_time)
        state[1] = math.sin(2 * math.pi * normalized_time)

    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, nicu=2, npar=1, nmx=30,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.1, rl1=5.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )

    result = auto.run(
        func, stpnt, settings, icu=[1, auto.PERIOD_INDEX],
        parnames={1: "omega"}, unames={1: "x", 2: "y"},
    )
    labeled = next(point for point in result.branches[0].points if point.is_labeled)
    orbit = labeled.periodic_orbit
    assert orbit is not None

    for mesh_point in orbit.state:
        assert isinstance(mesh_point, auto.NamedValues)
        assert mesh_point.names == ("x", "y")
        radius_squared = mesh_point["x"] ** 2 + mesh_point["y"] ** 2
        assert math.isclose(radius_squared, 1.0, rel_tol=1e-5)

    assert orbit.tangent is not None
    assert orbit.tangent.parameters.names == ("omega", "PAR(11)")
    for mesh_point in orbit.tangent.state:
        assert mesh_point.names == ("x", "y")

    # icu includes PERIOD_INDEX (11), but only PAR(1) was ever
    # registered a name - PAR(11) correctly falls back to its own
    # auto-generated placeholder, not to the input-only "PERIOD" alias
    # (which names no PAR(*) slot at all - see NAMEIDX's own docstring
    # in auto/capi/bifpy_capi.f90).
    assert labeled.parameters.names == ("omega", "PAR(11)")


def test_branch_column_access_matches_pointwise_access():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"}, unames={1: "u"},
    )
    branch = result.branches[0]

    column = branch["p"]
    assert isinstance(column, tuple)
    assert column == tuple(point.parameters["p"] for point in branch.points)

    state_column = branch["u"]
    assert state_column == tuple(point.state["u"] for point in branch.points)


def test_branch_getitem_int_and_slice():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"},
    )
    branch = result.branches[0]

    assert branch[0] is branch.points[0]
    assert branch[-1] is branch.points[-1]

    sliced = branch[:3]
    assert isinstance(sliced, auto.SolutionBranch)
    assert sliced.points == branch.points[:3]
    assert sliced.branch_number == branch.branch_number


def test_branch_getitem_list_of_point_indices():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"},
    )
    branch = result.branches[0]

    selected = branch[[0, 2, 0]]
    assert isinstance(selected, auto.SolutionBranch)
    assert selected.points == (branch.points[0], branch.points[2], branch.points[0])


def test_branch_getitem_list_of_names_returns_column_dict():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"}, unames={1: "u"},
    )
    branch = result.branches[0]

    columns = branch[["p", "u"]]
    assert set(columns) == {"p", "u"}
    assert columns["p"] == branch["p"]
    assert columns["u"] == branch["u"]


def test_branch_getitem_two_tuple_combines_point_and_name_selectors():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25}, parnames={1: "p"}, unames={1: "u"},
    )
    branch = result.branches[0]

    single = branch[-1, "p"]
    assert single == branch.points[-1].parameters["p"]

    multiple = branch[:3, "p"]
    assert multiple == tuple(point.parameters["p"] for point in branch.points[:3])


def test_branch_contains_checks_names_not_point_values():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], parnames={1: "p"}, unames={1: "u"},
    )
    branch = result.branches[0]

    assert "p" in branch
    assert "u" in branch
    assert "not_a_name" not in branch


def test_branch_getitem_unregistered_name_raises_key_error():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], parnames={1: "p"},
    )
    branch = result.branches[0]
    with pytest.raises(KeyError):
        branch["not_a_name"]


def test_restart_output_is_named_using_restarts_own_parnames():
    def func(state, parameters):
        x = state[0]
        mu, lam = parameters[0], parameters[1]
        return [mu + lam * x - x ** 3]

    def stpnt(state, parameters, normalized_time):
        state[0] = 0.0
        parameters[0] = 0.0
        parameters[1] = 1.0

    def default_settings():
        return dict(
            ips=auto.IPS_ALGEBRAIC_SYSTEM,
            ndim=1, nicu=1, npar=2, nmx=100,
            ntst=20, ncol=4, iad=3,
            ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
            ds=0.1, dsmin=0.001, dsmax=0.5,
            rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
            epsl=1e-7, epsu=1e-7, epss=1e-5,
        )

    parnames = {1: "mu", 2: "lam"}
    settings = default_settings()
    result = auto.run(func, stpnt, settings, icu=["mu"], parnames=parnames)
    fold = next(point for point in result.branches[0].points if point.point_type == auto.PointType.FOLD)

    restart_settings = dict(settings, nicu=2, rl0=-100.0, rl1=100.0)
    locus = auto.restart(
        func, restart_settings, icu=["mu", "lam"], restart_point=fold, parnames=parnames,
    )
    locus_point = locus.branches[0].points[-1]
    assert locus_point.parameters.names == ("mu", "lam")
    assert math.isclose(locus_point.parameters["mu"], locus_point.parameters[0])
    assert math.isclose(locus_point.parameters["lam"], locus_point.parameters[1])
