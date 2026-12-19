"""sttools: basic toolkit for stochastic thermodynamics (TUR, Mpemba effect).

Conventions
-----------
* A continuous-time Markov chain is defined by a generator ``W`` with rows
  summing to zero: ``W[i, j] >= 0`` for ``i != j`` and ``W[i, i] = -sum_{j != i} W[i, j]``.
* Probabilities are row vectors and evolve as ``p(t) = p(0) @ expm(W * t)``.
* Energies are in units of ``k_B = 1``; ``beta = 1 / T``.
"""

from .markov import CTMC, stationary_distribution, validate_generator
from .thermodynamics import (
    entropy_production_rate,
    mean_activity,
    net_edge_currents,
    tur_ratio,
    tur_sigma_bound,
    check_tur,
)
from .counting import (
    current_increments,
    tilted_generator,
    finite_time_current_moments,
    long_time_cumulants,
    cumulants_numeric,
    scgf,
    rate_function,
)
from .metrics import (
    relative_entropy,
    l1_distance,
    l2_distance,
    chi2_distance,
    hellinger_distance,
    max_distance,
    energy_distance,
    get_metric,
)
from .mpemba import (
    spectral_modes,
    evolve_from_modes,
    deviation_from_modes,
    distances_from_modes,
    analyze_mpemba,
    crossing_time,
)
from .networks import (
    path_edges,
    cycle_edges,
    complete_edges,
    random_connected_edges,
    rates_from_energies,
    reversible_generator,
    gibbs_distribution,
    connected_graph_atlas,
    equilibrium_distribution,
)
from .search import (
    random_quench,
    find_strong_mpemba_example,
    find_weak_mpemba_example,
)
from .simulation import (
    gillespie_trajectory,
    gillespie_ensemble,
    first_passage_ensemble,
)
from .fokker import (
    fokker_planck_generator,
    equilibrium_on_grid,
    analyze_fokker_mpemba,
    double_well,
    asymmetric_double_well,
)
from .visualize import (
    plot_relaxation,
    plot_probabilities,
    plot_spectrum,
    plot_mode_coefficients,
    plot_network,
    plot_trajectories,
    plot_density_snapshots,
    plot_mpemba_phase,
    dashboard_mpemba,
    dashboard_fokker,
    plot_large_deviations,
    interactive_relaxation_html,
    interactive_trajectories_html,
)

__all__ = [
    "CTMC",
    "stationary_distribution",
    "validate_generator",
    "entropy_production_rate",
    "mean_activity",
    "net_edge_currents",
    "tur_ratio",
    "tur_sigma_bound",
    "check_tur",
    "current_increments",
    "tilted_generator",
    "finite_time_current_moments",
    "long_time_cumulants",
    "cumulants_numeric",
    "scgf",
    "rate_function",
    "relative_entropy",
    "l1_distance",
    "l2_distance",
    "chi2_distance",
    "hellinger_distance",
    "max_distance",
    "energy_distance",
    "get_metric",
    "spectral_modes",
    "evolve_from_modes",
    "deviation_from_modes",
    "distances_from_modes",
    "analyze_mpemba",
    "crossing_time",
    "equilibrium_distribution",
    "path_edges",
    "cycle_edges",
    "complete_edges",
    "random_connected_edges",
    "rates_from_energies",
    "reversible_generator",
    "gibbs_distribution",
    "connected_graph_atlas",
    "random_quench",
    "find_strong_mpemba_example",
    "find_weak_mpemba_example",
    "gillespie_trajectory",
    "gillespie_ensemble",
    "first_passage_ensemble",
    "fokker_planck_generator",
    "equilibrium_on_grid",
    "analyze_fokker_mpemba",
    "double_well",
    "asymmetric_double_well",
    "plot_relaxation",
    "plot_probabilities",
    "plot_spectrum",
    "plot_mode_coefficients",
    "plot_network",
    "plot_trajectories",
    "plot_density_snapshots",
    "plot_mpemba_phase",
    "dashboard_mpemba",
    "dashboard_fokker",
    "plot_large_deviations",
    "interactive_relaxation_html",
    "interactive_trajectories_html",
]

__version__ = "0.3.0"
