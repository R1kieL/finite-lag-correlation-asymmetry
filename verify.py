"""Reproduce the finite-lag bounds, the five-state certificate, and Figure 1."""

import argparse
from fractions import Fraction
from math import factorial, log, pi, tan, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import expm, null_space, solve_triangular


def ring_generator(n, forward=2.0, backward=1.0):
    rates = np.zeros((n, n))
    states = np.arange(n)
    rates[states, (states + 1) % n] = forward
    rates[states, (states - 1) % n] = backward
    return rates - np.diag(rates.sum(axis=1))


def centered_generator(q):
    """Represent the row generator in an orthonormal basis of centered L2(pi)."""
    n = len(q)
    equations = q.T.copy()
    equations[-1] = 1.0
    rhs = np.zeros(n)
    rhs[-1] = 1.0
    stationary = np.linalg.solve(equations, rhs)
    assert stationary.min() > 0
    np.testing.assert_allclose(stationary @ q, 0, atol=1e-12)
    root = np.sqrt(stationary)
    basis = null_space(root[None, :])
    return basis.T @ ((root[:, None] * q) / root[None, :]) @ basis


def form_norm(skew, metric):
    """Supremum of |x' skew y| for x and y of unit metric norm."""
    lower = np.linalg.cholesky((metric + metric.T) / 2)
    left = solve_triangular(lower, skew, lower=True)
    balanced = solve_triangular(lower, left.T, lower=True).T
    return np.linalg.norm(balanced, ord=2)


def projected_witness(p, probes):
    variance = probes.T @ probes
    lag = probes.T @ p @ probes
    residual = variance - lag.T @ np.linalg.solve(variance, lag)
    return form_norm(lag - lag.T, residual)


def microscopic_bound(q):
    """Enumerate simple cycles once per orientation, with smallest state first."""
    best = 0.0
    for start in range(len(q)):
        stack = [([start], 0.0)]
        while stack:
            path, affinity = stack.pop()
            for end in np.flatnonzero(q[path[-1]] > 0):
                source = path[-1]
                value = affinity + log(q[source, end] / q[end, source])
                if end == start and len(path) >= 3:
                    length = len(path)
                    best = max(best, tanh(abs(value) / (2 * length)) / tan(pi / length))
                elif end > start and end not in path:
                    stack.append((path + [end], value))
    return best


def heterogeneous_network(n, rng):
    rates = np.zeros((n, n))
    edges = {(i, i + 1) for i in range(n - 1)} | {(0, n - 1)}
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < 0.21:
                edges.add((i, j))
    for i, j in sorted(edges):
        rates[i, j], rates[j, i] = np.exp(rng.uniform(-2.0, 2.0, size=2))
    rates /= rates.sum(axis=1).max()
    return rates - np.diag(rates.sum(axis=1))


def ring_checks():
    q = ring_generator(5)
    lag = 0.1
    p = expm(lag * q)
    step = 2 * pi / 5
    decay, frequency = 3 * (1 - np.cos(step)), np.sin(step)
    basis = np.sqrt(2 / 5) * np.column_stack(
        (np.cos(step * np.arange(5)), np.sin(step * np.arange(5)))
    )
    c = basis.T @ p @ basis
    rho = np.exp(-decay * lag) * np.cos(frequency * lag)
    chi = (c[0, 1] - c[1, 0]) / (2 * np.sqrt((1 - c[0, 0]) * (1 - c[1, 1])))
    expected = np.sin(frequency * lag) / (np.exp(decay * lag) - np.cos(frequency * lag))
    np.testing.assert_allclose([chi, c[0, 0], c[1, 1]], [expected, rho, rho], atol=1e-14)
    witness = projected_witness(p, basis)
    np.testing.assert_allclose(witness, abs(np.sin(frequency * lag)) / np.sinh(decay * lag))
    raw_optimum = form_norm(c - c.T, 2 * np.eye(2) - c - c.T)
    np.testing.assert_allclose(raw_optimum, abs(chi))
    np.testing.assert_allclose(microscopic_bound(q), frequency / decay)
    assert chi < 2 * chi / (1 + rho) < witness < frequency / decay

    # Rational lower bound for P(0,2)/P(0,3), after cancelling exp(-3t).
    t = Fraction(1, 10)
    x = 3 * t
    tail = x**3 / (6 * (1 - x / 4))
    lower = 2 * t**2 / (t**2 / 2 + tail)
    assert lower == Fraction(148, 73) and lower > 2

    # Enclose exp(3t) P(0,j) by positive path weights. A +1 step has weight 2.
    low = [Fraction(0) for _ in range(5)]
    walks = [1, 0, 0, 0, 0]
    for k in range(13):
        coefficient = t**k / factorial(k)
        low = [total + coefficient * weight for total, weight in zip(low, walks)]
        walks = [2 * walks[(j - 1) % 5] + walks[(j + 1) % 5] for j in range(5)]
    remainder = x**13 / factorial(13) / (1 - x / 14)
    high = [total + remainder for total in low]
    row = np.exp(-3 * lag) * np.array([float(value) for value in low])
    np.testing.assert_allclose(np.stack([np.roll(row, i) for i in range(5)]), p,
                               atol=2e-15, rtol=0)
    # Positive chord currents and enough +1 current for the triangle decomposition.
    assert low[2] > high[-2] and 2 * (low[1] - high[-1]) > high[2] - low[-2]
    # Each chord of size j has log odds below j*log(2), j=1,2.
    assert high[1] < 2 * low[-1] and high[2] < 4 * low[-2]
    ratio = log(p[0, 2] / p[0, 3]) / log(2)
    assert ratio > 1 and p[0, 1] > p[0, 4] and p[0, 2] > p[0, 3]
    j1, j2 = (p[0, 1] - p[0, 4]) / 5, (p[0, 2] - p[0, 3]) / 5
    assert j1 > j2 / 2
    oriented_flow = np.zeros_like(p)
    for start in range(5):
        middle, end = (start + 2) % 5, (start + 4) % 5
        for i, j in ((start, middle), (middle, end), (end, start)):
            oriented_flow[i, j] += j2 / 2
        oriented_flow[start, (start + 1) % 5] += j1 - j2 / 2
    np.testing.assert_allclose(oriented_flow - oriented_flow.T, (p - p.T) / 5, atol=1e-14)
    inferred = 10 * np.arctanh(np.array([chi, 2 * chi / (1 + rho), witness]) * tan(pi / 5))
    np.testing.assert_allclose(inferred, [3.02678250, 3.36957830, 3.43343730], atol=1e-8, rtol=0)
    print(f"Five-state ring at t=0.1: chi={chi:.10f}, autocorrelation-adjusted="
          f"{2 * chi / (1 + rho):.10f}, covariance witness={witness:.10f}, "
          f"microscopic sector={frequency / decay:.10f}")
    print(f"Chord probabilities {p[0, 2]:.13f}, {p[0, 3]:.13f}; "
          f"sampled / microscopic cycle affinity={ratio:.10f}; "
          f"exact probability-ratio lower bound={lower}")
    print("Microscopic affinity lower bounds " + ", ".join(f"{v:.5f}" for v in inferred)
          + f" (true affinity {5 * log(2):.5f}); triangle decomposition checked.")
    log_odds1 = log(p[0, 1] / p[0, 4])
    log_odds2 = log(p[0, 2] / p[0, 3])
    print(f"Cycle affinities at t=0.1: triangle={log_odds1 + 2 * log_odds2:.8f}, "
          f"nearest-neighbor={5 * log_odds1:.8f}, star={5 * log_odds2:.8f}.")


def network_checks():
    rng = np.random.default_rng(20261202)
    times = np.geomspace(0.003, 7, 11)
    worst_duhamel = 0.0
    largest_sector_fraction = 0.0
    count = 0
    for case in range(48):
        n = 4 + case % 5
        q = heterogeneous_network(n, rng)
        g = centered_generator(q)
        energy = -(g + g.T) / 2
        k0 = form_norm((g - g.T) / 2, energy)
        assert k0 <= microscopic_bound(q) + 1e-10
        eye = np.eye(n - 1)
        probes = np.linalg.qr(rng.normal(size=(n - 1, n - 1)))[0]
        for t in times:
            p = expm(t * g)
            kt = form_norm((p - p.T) / 2, eye - (p + p.T) / 2)
            defect = eye - p.T @ p
            full = form_norm(p - p.T, defect)
            lower2 = projected_witness(p, probes[:, :2])
            lower3 = projected_witness(p, probes[:, :3])
            tol = 1e-9
            assert kt <= full + tol and full <= k0 + tol
            assert lower2 <= lower3 + tol and lower3 <= full + tol
            # Check the directly observable autocorrelation bound for a fixed pair.
            c = probes[:, :2].T @ p @ probes[:, :2]
            rho = np.diag(c)
            chi = abs(c[0, 1] - c[1, 0]) / (2 * np.sqrt(np.prod(1 - rho)))
            assert chi <= k0 * np.sqrt(np.prod(1 + rho)) / 2 + tol
            if k0 > 1e-8:
                largest_sector_fraction = max(largest_sector_fraction, kt / k0)
            count += 1
        if case < 8:
            t = 1.25
            kernel = lambda s: expm(s * g.T) @ (g - g.T) @ expm((t - s) * g)
            integral, _ = quad_vec(kernel, 0, t, epsabs=1e-12)
            p = expm(t * g)
            error = np.linalg.norm(integral - (p - p.T), ord=2)
            worst_duhamel = max(worst_duhamel, error)
            assert error < 2e-12
            rescaled = probes[:, :2] @ np.array([[1.3, -0.4], [0.8, 2.0]])
            np.testing.assert_allclose(projected_witness(p, rescaled),
                                       projected_witness(p, probes[:, :2]), atol=1e-12)
            variance = rescaled.T @ rescaled
            lag = rescaled.T @ p @ rescaled
            increment = 2 * variance - lag - lag.T
            residual = variance - lag.T @ np.linalg.solve(variance, lag)
            delta = variance - lag
            np.testing.assert_allclose(increment - residual,
                                       delta.T @ np.linalg.solve(variance, delta), atol=1e-12)
            assert form_norm(lag - lag.T, increment) <= projected_witness(p, rescaled) + 1e-12
    # Detailed balance with nonuniform stationary weights.
    weights = np.array([0.1, 0.2, 0.3, 0.4])
    conductance = ring_generator(4, 0.1, 0.1)
    g = centered_generator(conductance / weights[:, None])
    np.testing.assert_allclose(g - g.T, 0, atol=1e-13)
    for t in times:
        p = expm(t * g)
        np.testing.assert_allclose(p - p.T, 0, atol=1e-13)
    # The class label varies across the stationary support, yet D_t is zero.
    two_classes = np.kron(np.eye(2), np.array([[-1., 1.], [1., -1.]]))
    p = expm(0.3 * two_classes)
    class_label = np.array([1., 1., -1., -1.])
    within_class = np.array([1., -1., 0., 0.])
    np.testing.assert_allclose(p @ class_label, class_label, atol=1e-14, rtol=0)
    assert within_class @ (within_class - p @ within_class) / 4 > 0
    print(f"{count} heterogeneous network-lag pairs (48 generators); "
          f"largest optimized finite / short-time sector={largest_sector_fraction:.8f}")
    print(f"Eight independent Duhamel quadratures: largest operator residual "
          f"{worst_duhamel:.2e}; reversible and basis-invariance controls passed.")


def defective_and_mixed_lag_checks():
    # On the centered space this strictly positive-rate example has a Jordan block.
    projection = np.ones((3, 3)) / 3
    identity = np.eye(3)
    shear = np.outer([1.0, -1.0, 0.0], [1.0, 1.0, -2.0]) / 12
    generator = projection - identity + shear
    np.testing.assert_allclose(shear @ shear, 0, atol=1e-16)
    g = centered_generator(generator)
    k0 = form_norm((g - g.T) / 2, -(g + g.T) / 2)
    mixture = np.zeros_like(g)
    for t, probability in ((0.02, 0.25), (0.8, 0.5), (3.0, 0.25)):
        exact = projection + np.exp(-t) * (identity - projection + t * shear)
        np.testing.assert_allclose(expm(t * generator), exact, atol=8e-15, rtol=0)
        mixture += probability * expm(t * g)
    defect = np.eye(len(g)) - mixture.T @ mixture
    assert 0 < form_norm(mixture - mixture.T, defect) < k0
    print("Defective three-state generator and independent mixed-lag control passed.")


def make_figure(destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.labelcolor": "#262c32",
                         "xtick.color": "#404851", "ytick.color": "#404851"})
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.65), layout="constrained")
    times = np.geomspace(0.002, 2.5, 180)
    blue, orange, green = "#245285", "#AB4F18", "#187565"
    theta = 2 * pi / 5
    decay, omega = 3 * (1 - np.cos(theta)), np.sin(theta)
    sector = omega / decay
    rho = np.exp(-decay * times) * np.cos(omega * times)
    chi = np.abs(np.sin(omega * times)) / (np.exp(decay * times) - np.cos(omega * times))
    axes[0].plot(times, chi / sector, color=blue, lw=2, label=r"Raw $|\chi_t|$")
    axes[0].plot(times, 2 * chi / ((1 + rho) * sector), color=orange, ls="--",
                 lw=1.9, label="Autocorrelation adjustment")
    axes[0].plot(times, np.abs(np.sin(omega * times)) / (np.sinh(decay * times) * sector),
                 color=green, ls="-.", lw=1.9, label="Covariance-matrix bound")
    axes[0].axhline(1, color="#60656b", ls=":", lw=1)
    axes[0].set(ylabel=r"Inferred lower bound / $K_0$", ylim=(-0.025, 1.1),
                title="(a)  Correlation inference")
    for n, color, style in ((5, blue, "-"), (7, orange, "--")):
        q = ring_generator(n)
        d = (n - 1) // 2
        curve = []
        for t in times:
            row = expm(t * q)[0]
            curve.append(log(row[d] / row[-d]) / log(2))
        axes[1].plot(times, curve, color=color, ls=style, lw=2,
                     label=f"{n} states, chord step {d}")
    axes[1].axhline(1, color="#60656b", ls=":", lw=1.1, label="One microscopic turn")
    axes[1].set(ylabel=r"Sampled cycle affinity / $\mathcal{F}$", ylim=(-0.12, 3.23),
                title="(b)  Winding of a sampled cycle")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(times[0], times[-1])
        ax.set_xticks([0.01, 0.1, 1])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_xlabel(r"Sampling lag $t$ (backward rate $=1$)")
        ax.tick_params(which="minor", bottom=False)
        ax.legend(frameon=False, fontsize=7.9, loc="lower left", handlelength=2.1)
    destination.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(destination, metadata={"CreationDate": None, "ModDate": None,
                                      "Title": "Finite-lag correlations and sampled cycle affinities"})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", metavar="PATH", type=Path,
                        help="also regenerate the vector figure at PATH")
    arguments = parser.parse_args()
    ring_checks()
    network_checks()
    defective_and_mixed_lag_checks()
    if arguments.figure is not None:
        make_figure(arguments.figure)
