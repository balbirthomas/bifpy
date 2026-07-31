"""Viewer.animate_solution's own support logic: resampling one or more
solutions onto a shared real-time frame timeline, and the CR3BP-specific
rotating-to-inertial-frame conversion.

Frames are parametrized by real elapsed time, not by phase/normalized_time
directly, deliberately: cr3bp_to_inertial_frame below needs real time to
compute a rotation angle, and Viewer.animate_solution's own periods
argument needs real time to mean "this many real periods," not "this many
normalized-time sweeps" - the same distinction Viewer.bifurcation_view's
own surface style already draws between normalized_time and
normalized_arclength (see bifpy.views._curves), for an analogous reason:
a caller-visible argument should mean what it says it means, not the
nearest cheap substitute.

Confirmed directly against Auto-07p's own PLAUT04 source
(plaut04/src/solution.c++'s own animateOrbitWithTail and
animateOrbitInertialSysUsingLine) for the general-orbit-animation/
CR3BP-satellite-animation split this generalizes: unlike PLAUT04, which
hardcodes CR3BP-specific assumptions throughout its own C++,
Viewer.animate_solution takes a single, generic
to_inertial_frame(coordinate, time) callback instead, with
cr3bp_to_inertial_frame/cr3bp_primaries below as one ready-made
implementation of it, not the only one the machinery accepts - Auto-07p
supports other rotating-frame problems too, not just the CR3BP.

Nothing in this module is part of bifpy's public API, except
cr3bp_to_inertial_frame/cr3bp_primaries, which Viewer.animate_solution's
own docstring points callers at directly.
"""

import math

import numpy as np

from bifpy.views import _curves, _data


def frame_times(solutions, periods, n_frames):
    """The shared real-time value at each animation frame: n_frames + 1
    evenly spaced values from 0.0 to periods * solutions[0].duration (the
    same off-by-one convention numpy.linspace's own default endpoint=True
    already gives everywhere else in bifpy.views - see resample_curve's
    own callers) - solutions[0], the *first* selected solution, is the
    reference periods scales against; every other solution instead cycles
    at its own natural rate within this same shared window (see
    solution_positions below), rather than being forced to the first
    one's own rate.

    :param solutions: The solutions animate_solution is about to draw -
        see bifpy.views._data.collect_solutions.
    :type solutions: collections.abc.Sequence[bifpy.views._data.Solution]
    :param periods: How many of solutions[0]'s own duration to animate
        for.
    :type periods: float
    :param n_frames: How many evenly-spaced frames to sample.
    :type n_frames: int
    :raises ValueError: if solutions[0].duration is None - periods has
        nothing to scale against (see bifpy.views._data.Solution.duration
        for exactly which solutions have one).
    :return: The frame times, in order.
    :rtype: numpy.ndarray
    """
    if solutions[0].duration is None:
        raise ValueError(
            "animate_solution needs its own first solution to have a real duration "
            "(a periodic orbit's own period, or a homoclinic orbit's own "
            "truncation_length - see bifpy.views._data.Solution.duration) for periods "
            "to mean anything - this one has neither (a bare algebraic/equilibrium "
            "point, or a general boundary value solution, has no such notion at all)."
        )
    return np.linspace(0.0, periods * solutions[0].duration, n_frames + 1)


def solution_positions(solution, x, y, z, times):
    """One (x, y, z) row per value in times, resolved from solution's own
    x/y/z (see bifpy.views._data.resolve_solution_column), resampled by
    real time: times[i] mod solution's own duration, mapped to that
    solution's own normalized_time fraction, if solution.duration is not
    None - letting it cycle at its own natural rate within a real-time
    window shared with other solutions (see frame_times above), the same
    way two differently-shaped orbits along one branch can have Auto-07p
    mesh them differently (compare Viewer.solution_view's own surface
    style, which resamples by phase for the same underlying reason) -
    or, if solution.duration is None (no such notion at all - see
    bifpy.views._data.Solution.duration), times is instead linearly
    rescaled to exactly span this solution's own single normalized_time
    sweep once, not repeated, since it fundamentally cannot repeat.

    :param solution: The solution to resample.
    :type solution: bifpy.views._data.Solution
    :param x: As Viewer.animate_solution's own x.
    :param y: As Viewer.animate_solution's own y.
    :param z: As Viewer.animate_solution's own z.
    :param times: The frame times to resample onto - see frame_times.
    :type times: collections.abc.Sequence[float]
    :return: One row per value in times.
    :rtype: numpy.ndarray
    """
    xs = _data.resolve_solution_column(solution, x)
    ys = _data.resolve_solution_column(solution, y)
    zs = _data.resolve_solution_column(solution, z)
    coordinates = list(zip(xs, ys, zs))

    times = np.asarray(times, dtype=float)
    if solution.duration is not None:
        phase = np.mod(times, solution.duration) / solution.duration
    else:
        span = times[-1] - times[0]
        phase = (times - times[0]) / span if span else np.zeros_like(times)
    return _curves.resample_curve(solution.normalized_time, coordinates, phase)


def cr3bp_to_inertial_frame(coordinate, time):
    """The circular restricted three-body problem's own standard
    rotating-to-inertial-frame conversion: a plain rotation by angle =
    time (radians), about the z axis (left unchanged) - correct because
    the CR3BP's own rotating frame turns at angular velocity exactly 1 in
    its own dimensionless units (the two primaries' own orbital period
    around their barycenter is 2*pi in these units - see, for example,
    Koon, Lo, Marsden, Ross, "Dynamical Systems, the Three-Body Problem,
    and Space Mission Design", 2011, Section 2.3).

    A ready-made to_inertial_frame for Viewer.animate_solution's own
    CR3BP use case - not the only transform that argument accepts
    (Auto-07p supports other rotating-frame problems too).

    :param coordinate: One (x, y, z) point in the CR3BP's own rotating
        frame.
    :type coordinate: tuple[float, float, float]
    :param time: Real elapsed time since the rotating and inertial frames
        last coincided.
    :type time: float
    :return: coordinate's own position in the inertial frame at time.
    :rtype: tuple[float, float, float]
    """
    x, y, z = coordinate
    cosine, sine = math.cos(time), math.sin(time)
    return (x * cosine - y * sine, x * sine + y * cosine, z)


def cr3bp_primaries(mass_ratio):
    """The CR3BP's own two primaries' fixed rotating-frame positions,
    given its own mass ratio mu (mass_ratio - the smaller primary's own
    mass, divided by the total): the larger primary at (-mu, 0, 0), the
    smaller at (1 - mu, 0, 0) - both on the rotating frame's own x axis,
    at the distance from the barycenter their own mass implies. Confirmed
    against examples/auto/restricted_three_body_libration_points_and_orbit_families.py's
    own model equations (x'' = 2y' + x - (1-mu)(x+mu)/dE**3 - mu(x-1+mu)/dM**3):
    dE, the distance to the larger primary (mass 1 - mu), is measured
    from x = -mu; dM, the distance to the smaller (mass mu), from
    x = 1 - mu - exactly this convention.

    A ready-made primaries for Viewer.animate_solution's own CR3BP use
    case (paired with cr3bp_to_inertial_frame above).

    :param mass_ratio: The CR3BP's own mu.
    :type mass_ratio: float
    :return: (larger primary, smaller primary), each an (x, y, z) tuple
        in the rotating frame.
    :rtype: tuple[tuple[float, float, float], tuple[float, float, float]]
    """
    return (-mass_ratio, 0.0, 0.0), (1.0 - mass_ratio, 0.0, 0.0)
