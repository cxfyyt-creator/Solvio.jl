# Architecture

## Compiled thermodynamics and state

`load_database` reads a bundled snapshot. `compile_system` selects the
reachable species and requested phases for a specific set of elements,
redox mode, and activity model. The compiled system holds the species and
phase stoichiometry, index maps, and contiguous coefficient arrays for
residual evaluation. A compiled phase can remain a saturation diagnostic
with zero phase moles and no mass transfer.

Temperature-dependent log K, pressure corrections, and aqueous activities
are evaluated at the cell's temperature and pressure. Standard and LLNL
B-dot activity models use their respective database data. The Pitzer path
uses explicit solute activity coordinates and an osmotic water-activity
closure. Pure gas boundaries can apply a Peng–Robinson fugacity correction to
a prescribed partial pressure.

## Extensive equilibrium and recovery

`ExtensiveProblem` records elemental moles, oxygen, H−2O, charge, and active
phase boundaries. Aqueous molality is multiplied by the solved water mass
before adding solid moles. The independent H−2O inventory cancels the water
contribution and supplies the redox closure when free pe is identifiable.
Oxygen provides the water-mass equation. Fixed pH, fixed water, and
prescribed pe use their respective boundary equations.

LMA–NCP solves the mass-action and complementarity system on the same
coordinates for both Fischer–Burmeister and minimum residuals. xLMA uses a
perturbed primal–dual form. `AdaptiveEquilibriumSolver` applies four recovery
levels in order:

1. Damped Fischer–Burmeister Newton with physical checks, a progress monitor,
   and the primary solver's thermal retry.
2. A sanitized cold start from the same extensive inventories when an
   external warm start stalls or contains nonfinite coordinates.
3. Temperature continuation from a reference state with step rejection and
   correction at the target temperature.
4. General inventory continuation, using xLMA for a recovery seed where
   needed.

Accepted solutions are checked against the unscaled physical balances.
Numerically exhausted undersaturated phases are polished to exactly zero
and rechecked. The caller can inspect `AdaptiveDiagnostics` for the chosen
path and total work.

## Physically certified implicit differentiation

At a smooth equilibrium, `implicit_sensitivity` forms local Jacobians of
the residual $F(x,u)$ and solves $F_x X_u=-F_u$. It propagates the result to
water mass, pH, ionic strength, water activity, species and phase moles, and
phase saturation indices. The external parameter map starts with
temperature and pressure, then element pools, oxygen and H−2O. Charge and
phase inputs are optional.

| Check | Effect on the certificate |
|---|---|
| Free pe Schur complement and error bound | Certifiable roots retain pe. An unresolved pe coordinate can be held at its gauge while the remaining observables receive `:reduced_smooth`. |
| Fast-phase exhaustion band | Near zero stock and zero affinity, `:degenerate_boundary` withholds a smooth derivative across the active-set change. |
| Water activity and physical validity | The dissolved state must satisfy $0 < a_w \le 1$ within the numerical allowance. Infeasible roots and ill-conditioned factorizations withhold certification. |

Each task owns its workspace. `batch_solve` and `batch_sensitivity` preserve
input order and let independent cells reuse per-task scratch.

## Closed mineral kinetics and cell coupling

For kinetic stock vector $n_k$ and stoichiometry $S_k$, the instantaneous
equilibrium inventory is $b_{eq}=b_{tot}-S_k n_k$. Its entries include
compiled element pools, oxygen, H−2O, and charge. Fast phases stay in the
equilibrium problem. Slow minerals have diagnostic saturation indices.

`kinetic_rates_and_jacobian` returns positive net dissolution rates $r$,
the current equilibrium, $d r/d n_k$, $\partial r/\partial b_{eq}$, and a
derivative status. ForwardDiff differentiates the local rate law in state and
stock coordinates. The certified equilibrium derivative supplies the chain
term:

$
\frac{d r}{d n_k} = \left.\frac{\partial r}{\partial n_k}\right|_{x}
- \frac{\partial r}{\partial x}\frac{\partial x}{\partial b_{eq}}S_k.
$

A rate that needs unresolved pe is rejected. Degenerate equilibrium
derivatives can fall back to local finite differences. The adaptive implicit
integrator solves $\dot n_k=-r$, enforces nonnegative stocks, and localizes
depletion events while checking absolute inventory closure.

A transport simulator such as JutulDarcy can give each cell its current
extensive inventories and kinetic stocks. Its local aqueous source is
$S_k r$. The corresponding Jacobian blocks follow by multiplying the
returned derivative blocks by $S_k$, then applying the simulator's
volume, water-mass, and primary-variable conversion. The interfaces return
cell-level physical units rather than a spatial discretization.
