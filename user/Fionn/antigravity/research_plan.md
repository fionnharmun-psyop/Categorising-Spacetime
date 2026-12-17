# Research Plan & Technical Roadmap: Multi-Messenger Observational Signatures of Kerr Naked Singularities

**Project:** `Categorising-Spacetime` (Joint Honours Physics & Philosophy MSci Thesis)  
**Ray-Tracing Engine:** `Gradus.jl` v0.4.32  
**Primary Literature Baseline:** Mummery & Ingram (2024, *MNRAS* 528, 2015; arXiv:2401.10565), Baker & Young (2025; arXiv:2510.15049), Baker (2025, PhD Thesis, Univ. of Bristol), EHT Collaboration Papers I, V & VI (2019, *ApJL* 875), Gralla, Holz & Wald (2019, *PRD* 100, 024018), Gold et al. (2020, *ApJ* 897, 148), Younsi, Wu & Fuerst (2012, *A&A* 545, A13), Yuan & Narayan (2014, *ARA&A* 52, 529; arXiv:1401.0586), Abramowicz & Fragile (2013, *LRR* 16, 1; arXiv:1104.5499), Narayan & Yi (1995, *ApJ* 444, 231), Carter (1968, *Phys. Rev.* 174, 1559), Calvani et al. (1978, *GRG* 9, 155), Stuchlík (1980, *BAICz* 31, 129), Joshi (2007).

---

## 1. Thesis Context, Main Goals, and Scope

### 1.1 Scientific & Philosophical Framing
The Weak Cosmic Censorship Conjecture (Penrose 1969) posits that gravitational singularities formed in realistic gravitational collapse remain concealed behind an event horizon, preserving global determinism outside the horizon. Standard astrophysical black-hole models enforce this conjecture by restricting the dimensionless Kerr spin parameter to $|a| \le M$. Mummery & Ingram (2024) extended relativistic X-ray $\text{Fe K}\alpha$ iron-line modelling into the super-extremal naked-singularity regime ($|a| > M$), demonstrating that while **thermal continuum fitting** suffers an exact Innermost Stable Circular Orbit (ISCO) degeneracy between black holes and naked singularities (e.g. $a = 0.998$ and $a = 1.968$ both share $r_{\text{ISCO}} \approx 1.237\,r_g$), **iron-line spectroscopy breaks this degeneracy** through anomalous "triple-peaked" and "inverted" emission lines.

Baker (2025, Ch. 5 "Beyond the Kerr spacetime") reaches a complementary conclusion for perturbed metrics (Johannsen–Psaltis): under fixed power-law emissivities, deformed-metric $\text{Fe K}\alpha$ lines are completely degenerate with ISCO-matched Kerr black holes, and even self-consistent lamppost profiles yield differences nearly imperceptible to current X-ray instruments. Baker explicitly excludes naked-singularity solutions for simplicity and singles out **photon rings** as the cleanest purely geometric electromagnetic test of spacetime—directly motivating this thesis's extension into Kerr naked singularities ($|a| > M$) and its multi-messenger comparison with EHT/VLBI imaging.

This thesis uses `Gradus.jl` (Baker & Young 2025) to conduct a **multi-messenger test of Cosmic Censorship**, comparing **two independent astrophysical channels** probing the exact same superspinning Kerr spacetime alongside the philosophical question of *observational underdetermination*:

1. **Primary Goal A — X-Ray Reflection Spectroscopy Beyond Power Laws (Pillar 1, largely routine / nearly complete):** Build a cached observer-plane tablebase to reconcile sub-ISCO ray conventions, decompose superspinning $\text{Fe K}\alpha$ profiles by geometric ray family, and test whether Mummery & Ingram's (2024) spectral signatures survive when physical coronal models (`LampPostModel`, `RingCorona`) replace empirical power laws ($\varepsilon(r) \propto r^{-\gamma}$).
2. **Primary Goal B — Optically Thin Covariant Radiative Transfer & Synthetic EHT Imaging (Pillar 2 — New Main Focus):** Model an optically thin $230\text{ GHz}$ synchrotron accretion flow using `Gradus.jl`'s covariant radiative transfer solver (`TraceRadiativeTransfer`), degrade raw GRRT images to Event Horizon Telescope (EHT) angular resolution ($\text{FWHM} \approx 20\,\mu\text{as}$) and interferometric visibility amplitudes $|V(u, v)|$, and determine what a superspinning Kerr object would actually look like through the EHT—testing whether current $20\,\mu\text{as}$ VLBI can distinguish $a > 1$ from a Kerr black hole, or whether next-generation space-VLBI ($5\text{--}10\,\mu\text{as}$) and X-ray spectroscopy are required.
3. **Supporting Modules — Singularity Interior Boundary Models (Pillar 3) & Causal/Time-Resolved Maps (Pillar 4):** Quantify how the interior boundary condition at $r = 0$ (absorbing membrane vs. transparent $r < 0$ ring throat) and sub-ISCO gap opacity affect *both* X-ray line profiles and EHT central brightness, and extract arrival-time / causal-structure diagnostics ($\Delta t(\alpha, \beta)$, CTC zones, and optional 2D reverberation).

### 1.2 Summary of Completed Work in the Repository
- **Superspinning Kerr Patch & M&I (2024) Reproduction:** [common.jl](common.jl), [LineProfiles.jl](Line-Profiles/LineProfiles.jl), and [IteratingLineProfiles.jl](Line-Profiles/IteratingLineProfiles.jl) extend `Gradus.jl` to $a > 1$ and reproduce Mummery & Ingram's power-law $\text{Fe K}\alpha$ profiles across spins ($a = 0.998, 1.002, 1.05, 1.968$) and emissivity indices ($\gamma = 3\text{--}7$).
- **Image-Plane Mapping & Strong-Field Ray Anatomy:** [WhereProfile.jl](Superspinning-Heatmaps/WhereProfile.jl), [RealFluxEnergyRadiusMap.jl](Superspinning-Heatmaps/RealFluxEnergyRadiusMap.jl), and [MapRayPathTracing.jl](Superspinning-Heatmaps/MapRayPathTracing.jl) identify the spatial origin of the anomalous peaks, separating the **direct disc**, the upper-hemisphere repulsive-turnaround **central island**, and the sub-ISCO **underside-hitting crescent**.
- **Negative-$r$ Analytical & Numerical Exploration:** [NegativeRDiagram.jl](Fionn/Claude/Ring-Singularity/NegativeRDiagram.jl) extends `PolarChart` into $r < 0$, verifying against Carter's potentials $R(r)$ and $\Theta(\theta)$ how $q < 0$ rays split into through-going ($r \to -\infty$) and rebounding ($r_{\text{turn}} < 0$) families.
- **Initial Coronal, Reverberation, & Non-Kerr Prototypes:** [BeyondPowerLaw.jl](Line-Profiles/BeyondPowerLaw.jl), [SkyProjection.jl](Skies/SkyProjection.jl), [Fergus' code.jl](Max's%20Bingus/Fergus'%20code.jl), [Luminet.jl](Fionn/Claude/Presentation-Titlecard/More%20Luminet%20Plots/Luminet.jl), and [ChargedBlackhole.jl](Charged-Blackholes/ChargedBlackhole.jl).
- **Optically Thin Covariant GRRT Prototype:** [CovariantRadiativeTransfer.jl](scripts/radiative-transfer/CovariantRadiativeTransfer.jl) implements `OpticallyThinDisc` (`is_finite_disc = false`) with a 3D covariantly normalized circular 4-velocity and ZAMO fallback, verified with zero NaNs/Infs across $a \in \{0.0, 0.998, 1.05, 1.2, 1.968\}$.

---

## 2. Technical Audit: `Gradus.jl` Mechanics & Physics Caveats for $|a| > M$

### 2.1 What the Current `inner_radius()` Patch Does Physically
In [common.jl](common.jl), `Gradus.inner_radius` is overridden to prevent a `DomainError` from $\sqrt{M^2 - a^2}$ when $a > M$:
```julia
function Gradus.inner_radius(m::Gradus.KerrMetric{T}) where {T}
    disc = m.M^2 - m.a^2
    disc < 0 ? 4eps(T) : m.M + √disc
end
```
Combining Boyer–Lindquist geometry with `Gradus.jl`'s chart termination reveals the exact physical effect of this patch:

1. **Geometry of $r = 0$ in Kerr Spacetime:** In Kerr–Schild cylindrical coordinates $(\rho, z)$,
   $$\rho = \sqrt{r^2 + a^2}\,\sin\theta, \qquad z = r \cos\theta.$$
   Setting $r = 0$ yields $z = 0$ and $\rho = a\sin\theta \in [0, a]$: **$r = 0$ is an open flat equatorial disc of radius $a$, not a point**. Curvature diverges only where $\Sigma = r^2 + a^2\cos^2\theta = 0$ ($r = 0$ *and* $\theta = \pi/2$, i.e. $\rho = a$)—exclusively the **outer rim** (the ring singularity). Everywhere inside the ring ($\rho < a$), curvature is finite, and in Carter's maximal analytic extension geodesics pass smoothly into a repulsive $r < 0$ sheet (where $2Mr/\Sigma$ flips sign, mimicking mass $-M$).
2. **Artificial Absorbing Membrane:** `Gradus.chart_for_metric(m)` terminates rays at $r_{\text{stop}} = 1.01 \times \text{inner\_radius}(m)$ with `StatusCodes.WithinInnerBoundary`. Setting `inner_radius = 4eps(Float64) ≈ 8.9 × 10⁻¹⁶` stretches an **artificial 100%-absorbing flat membrane** across the entire interior of the ring ($\rho \le a, z \approx 0$)—effectively gluing a fake event horizon over the ring throat.
3. **Consequences by Carter Constant $q = Q / E^2$:** From $R(0) = -a^2 q$:
   - **$q > 0$ rays:** Turn around at $r_{\text{turn}} > 0$ and never reach $r = 0$; unaffected by the patch.
   - **$q < 0$ rays (inside the ellipse $\alpha^2 + \beta^2/\cos^2\vartheta = a^2$):** Reach $r = 0$ and are all killed by the `4eps` membrane. While the **through-going** subset ($r \to -\infty$) would be lost anyway, the **rebounding** subset ($R(r_{\text{turn}}) = 0$ at $r_{\text{turn}} < 0$, which bounces off repulsive gravity back into $r > 0$) is **artificially deleted**.
   - **Impact on Both X-Ray Coronae and EHT Images:** For on-axis `LampPostModel(h = 5)` at $a = 1.968$, `photon_fractions` falsely reports **2.3% "black-hole" capture**; for **EHT optically thin imaging**, the `4eps` patch creates a **fake dark shadow** inside the $q < 0$ ellipse, whereas extending to $r < 0$ allows rebounding rays to pass back through the emitting torus a second time and brighten the centre!

### 2.2 Why `TransferFunctionMethod()` Fails for $a > 1$
`Gradus.jl`'s Cunningham transfer-function solver (`TransferFunctionMethod` and `integrate_lagtransfer`) assumes each disc ring $r_e$ projects to a **single star-shaped closed loop** around $(\alpha_0, \beta_0) = (0, 0)$ with two monotonic branches (`lower_f`, `upper_f`). For $a > 1$, repulsive gravity splits inner rings into **disconnected topological islands**, causing `find_offset_for_radius` to crash (`Transfer function integration failed`). All superspinning line profiles and reverberation maps must therefore use image-plane binning (`PolarPlane` / `BinningMethod`).

### 2.3 The Render vs. Line-Profile Sub-ISCO Mismatch
In [WhereProfile.jl](Superspinning-Heatmaps/WhereProfile.jl), `RenderDisc` uses `ThinDisc(Gradus.isco(m), r_out)` with **no hemisphere callback** (showing underside-hitting rays that loop through $r < r_{\text{ISCO}}$), whereas `CalculateLineProfile` passes `ThinDisc(0.0, Inf)` to `BinningMethod()`, which enforces `callback = domain_upper_hemisphere()` by default and terminates rays crossing $z = 0$ inside $r_{\text{ISCO}}$.
- **Sub-ISCO light rays hitting $r_e \ge r_{\text{ISCO}}$:** Reconciled by explicitly toggling `:opaque_gap` (`ThinDisc(0, Inf)` + `domain_upper_hemisphere()`) vs. `:transparent_gap` (`ThinDisc(isco, r_out)` + `callback = nothing`).
- **Emission from plunging gas ($r_e < r_{\text{ISCO}}$):** Avoided in standard thin-disc X-ray runs because `Gradus.RedshiftFunctions.keplerian_orbit` hardcodes Cunningham's (1975) inward-plunging black-hole 4-velocity formula assuming monotonic infall into a horizon.

### 2.4 Negative-Energy Orbits ($1 < a < \sqrt{32/27}$) & Known `Gradus.jl` v0.4.32 Bugs
- **Negative-Energy Ergosphere Window:** For $1 < a < \sqrt{32/27} \approx 1.08866$, `Gradus.isco` and `CircularOrbits.fourvelocity` smoothly capture Stuchlík's (1980) negative-Killing-energy circular orbit branch ($E_{\text{ISCO}} = -0.447$ at $a = 1.002$, $\eta = 1 - E_{\text{ISCO}} = 144.7\%$) while maintaining $u^t > 0$ and $u \cdot u = -1$.
- **Known Package Bugs to Work Around Locally:**
  - `Gradus.vector_average` for `CoronaGridValues` constructs a 5-element vector for a 6-field struct (patched in [SkyProjection.jl](Skies/SkyProjection.jl)).
  - `Gradus.MorrisThorneWormhole` (`src/metrics/morris-thorne-ad.jl` line 10) has `ϕϕ = (b^2 + l^2) * sin(θ)` instead of `sin(θ)^2`. Any wormhole control requires a corrected custom `AbstractStaticAxisSymmetric` struct.
  - `Gradus._radiative_transfer_integration_parameters` (`src/tracing/radiative-transfer-problem.jl:45`) calls `map(!is_finite_disc, geometry)`, throwing `MethodError: no method matching length(...)` for any single `AbstractAccretionGeometry` (and wrapping in `CompositeGeometry` hits a `BoundsError` at index `[-1]` inside `_composite_affect!` in `src/geometry/bootstrap.jl:104`).
  - `Gradus._radiative_transfer_condition` (`src/tracing/radiative-transfer-problem.jl:112–119`) flips the sign of `distance_to_disc` when toggling `within_geometry[i]`, causing infinite `ContinuousCallback` chattering (`MaxIters`) at finite thick-disc surfaces (and missed grazing exits leave `within_geometry = true` in vacuum).

---

## 3. Pillar 1 (Core — Largely Routine): Cached Observer-Plane Tablebase & X-Ray Emissivity Models

### 3.1 Architecture of the Ray-Plane Tablebase
In `BinningMethod`, 99.99% of runtime (~30 min at `:high`) is spent inside `tracegeodesics(m, x_obs, plane, d, (0.0, λ_max); save_on = false)`. Because photon trajectories depend *only* on `(metric, inclination, gap_mode, interior_model)` and not on $\varepsilon(r)$ or coronal height $h$, tracing once and serialising flat arrays (`α, β, area, status, r_disc, g_obs, t_obs, ϕ_disc, l, q, ray_class`) to a local gitignored `cache/` directory (~15–30 MB per plane via Julia's built-in `Serialization` stdlib) reduces re-binning any emissivity law or coronal profile to **$< 50\text{ ms}$**.

### 3.2 Benchmark Parameter Grid
A compact tablebase of **12–16 cached planes** spans the key physical regimes:
- **Spins:** $a = 0.998$ (near-extremal BH baseline, $r_{\text{ISCO}} = 1.237\,r_g$), $a = 1.002, 1.05$ (negative-$E_{\text{ISCO}}$ ergosphere window), $a = 1.2$ (matches [MapRayPathTracing.jl](Superspinning-Heatmaps/MapRayPathTracing.jl) & [NegativeRDiagram.jl](Fionn/Claude/Ring-Singularity/NegativeRDiagram.jl)), and $a = 1.968$ (exact ISCO-matched counterpart to $a = 0.998$).
- **Inclinations:** $\vartheta \in \{5^\circ, 60^\circ, 80^\circ\}$ (plus $17^\circ$ if matching M87\* directly).

### 3.3 Actionable Tasks — Pillar 1
- [ ] **Task 1.1 (Unify Shared Utilities & Flux Units):** Consolidate duplicated `common.jl` files into `src/kerr_utils.jl` and verify `UnitChange` flux normalisation ($E^2\,dN_\gamma/dE$ vs. $dN_\gamma/dE$) against Mummery & Ingram (2024) Fig. 9 (closing `# TODO` in [IteratingLineProfiles.jl](Line-Profiles/IteratingLineProfiles.jl#L97)).
- [ ] **Task 1.2 (Build & Validate Observer-Plane Tablebase):** Implement `src/ray_cache.jl` to trace and serialise `PolarPlane(GeometricGrid())` runs once and re-bin instantaneously. Verify $< 0.5\%$ agreement with `TransferFunctionMethod()` at $a = 0.998$ and match [IteratingLineProfiles.jl](Line-Profiles/IteratingLineProfiles.jl) at $a = 1.002, 1.05$.
- [ ] **Task 1.3 (Reconcile Sub-ISCO Gap Opacity):** Run `:opaque_gap` vs. `:transparent_gap` consistently across both renders and line profiles ([WhereProfile.jl](Superspinning-Heatmaps/WhereProfile.jl)) and quantify the fractional contribution of underside-looping rays across $a \in \{1.05, 1.2, 1.968\}$ and $\gamma \in \{2, 3, 4, 5\}$.
- [ ] **Task 1.4 (Coronal Emissivities vs. M&I Power Laws):** Tabulate `emissivity_profile` for `LampPostModel(h)` ($h = 2, 5, 10, 20\,r_g$), `BeamedPointSource(h, β)`, `RingCorona(r, h)` (extending [BeyondPowerLaw.jl](Line-Profiles/BeyondPowerLaw.jl)), and Page–Thorne flux ([Luminet.jl](Fionn/Claude/Presentation-Titlecard/More%20Luminet%20Plots/Luminet.jl)), then bin through the tablebase to test whether M&I's triple/inverted lines survive realistic illumination.
- [ ] **Task 1.5 (Ray-Family Spectral Decomposition):** Decompose total line profiles into $F_{\text{total}}(E) = F_{\text{direct}}(E) + F_{\text{island}}(E) + F_{\text{loop}}(E) + F_{\text{rebound}}(E)$.

---

## 4. Pillar 2 (Core — Main New Focus): Optically Thin Covariant Radiative Transfer & Synthetic EHT Imaging

### 4.1 Physical Motivation: From X-Ray Thin Discs to Sub-mm EHT Imaging
While X-ray reflection probes a cool, **optically thick, geometrically thin** Shakura–Sunyaev disc ($H/R \ll 1$) where radiative cooling keeps vertical pressure low and every geodesic terminates on its first equatorial hit, Event Horizon Telescope (EHT) targets—M87\* and Sgr A\* at $230\text{ GHz}$ ($1.3\text{ mm}$)—are low-luminosity ($\dot{M} \ll \dot{M}_{\text{Edd}}$) **Hot Accretion Flows / Radiatively Inefficient Accretion Flows (ADAFs / RIAFs)**. Because the low-density plasma is **optically thin ($\tau \ll 1$)** and cannot radiate heat efficiently, viscous energy is advected inward at near-virial ion temperatures ($T_i \sim 10^9\text{--}10^{11}\text{ K}$), inflating the flow via thermal pressure to $H/R \approx c_s / v_K \sim 0.3\text{--}1$ (Yuan & Narayan 2014; Abramowicz & Fragile 2013). Analytic ADAF solutions are quasi-spherical with a low-density polar funnel (Narayan & Yi 1995), while magnetized GRMHD models of M87\* and Sgr A\* form moderately thick to thick tori ($H/R \approx 0.2\text{--}0.5$) with evacuated magnetized polar funnels (EHT Paper V 2019).

Because rays pass straight through the plasma without stopping, intensity accumulates along the entire curved geodesic, naturally capturing **higher-order lensed sub-rings**:
- $n = 0$: direct emission from a single pass through the torus;
- $n = 1$: photons deflected by $\sim \pi$ that pass through the emitting plasma a second time (forming the razor-sharp bright **photon ring** around a black hole shadow);
- $n \ge 2$ & superspinning strong-field paths: around a Kerr naked singularity ($|a| > M$), **there is no closed event-horizon shadow**—the critical photon-sphere curve breaks open, exposing strong-field repulsive-turnaround rays and (if the $r = 0$ throat is transparent) $r < 0$ rebounding rays passing back through the torus!

Integrating the **covariant radiative transfer equation** (Fuerst & Wu 2004; Younsi, Wu & Fuerst 2012; Baker 2025 §2.3.3) tracks the Lorentz-invariant specific intensity $\mathcal{I} = I_\nu / \nu^3$ along affine parameter $\lambda$. Using the projection tensor $P^{\mu\nu} = g^{\mu\nu} + u^\mu u^\nu$ orthogonal to the plasma 4-velocity $u^\mu$, the proper path-length increment for null geodesics ($k_\mu k^\mu = 0$) is $ds/d\lambda = -\sqrt{k_\mu k^\mu + (k_\mu u^\mu)^2} = -k_\mu u^\mu$, yielding:
$$\frac{d\mathcal{I}}{d\lambda} = \left(-k_\mu u^\mu\right)\left(-\alpha_\nu \mathcal{I} + \frac{j_\nu}{\nu^3}\right),$$
where $k^\mu$ is the photon 4-momentum, $\nu = \nu_0 / g = \nu_0(-k_\mu u^\mu)$ is the local rest-frame frequency, $j_\nu$ is the rest-frame synchrotron emissivity, and $\alpha_\nu$ is the absorption coefficient.

### 4.2 Implementing Optically Thin Radiative Transfer in `Gradus.jl`: Four Essential Gotchas
`Gradus.jl` natively integrates the equation above via `trace = Gradus.TraceRadiativeTransfer(I₀ = 0.0)` and reads the accumulated intensity from `gp.aux[1]` (`src/tracing/radiative-transfer-problem.jl`). However, four implementation details in `Gradus.jl` v0.4.32 must be handled explicitly for superspinning EHT modelling:

| Gotcha | Exact Location in `Gradus.jl` v0.4.32 | Why It Breaks Naive Setups | Clean Solution |
| :--- | :--- | :--- | :--- |
| **1. `ThinDisc` / finite-disc callbacks break or stall `TraceRadiativeTransfer`** | `src/geometry/discs/thin-disc.jl` L16; `src/tracing/radiative-transfer-problem.jl` L45, L108–119 | `ThinDisc` terminates rays on intersection; finite thick discs hit a `MethodError` on single geometries and infinite `ContinuousCallback` chattering (`MaxIters`) at surfaces. | Define `struct OpticallyThinDisc{T,E} <: AbstractAccretionDisc{T}` with `Gradus.is_finite_disc(::Type{<:OpticallyThinDisc}) = false` (matching Baker 2025 `chpt-2.test-radiative-transfer.jl`) and add the single-geometry override for `Gradus._radiative_transfer_integration_parameters`. `within_geometry` stays `true` everywhere with zero surface-callback glitches, and `emissivity_coefficient` returns `0.0` outside the emitting region. |
| **2. Default `fluid_velocity` fails inside $r_{\text{ISCO}}$, off-equator, and at $r \le 0$** | `src/tracing/radiative-transfer-problem.jl` L13–20; `src/orbits/circular-orbits.jl` L126 | For $r \le r_{\text{ISCO}}$, `Gradus` calls `CircularOrbits.plunging_fourvelocity(m, r)`, returning `NaN` inside the photon sphere or at $r \le 0$; off the equator, equatorial $\Omega(\rho)$ is not normalized against the 3D metric and can become superluminal at small $r_{\text{ISCO}}$. | Evaluate circular $u^\mu = u^t(1,0,0,\Omega)$ against `Gradus.metric_components(m, SVector(r, θ))` so $u^t = [-(g_{tt} + 2g_{t\phi}\Omega + g_{\phi\phi}\Omega^2)]^{-1/2}$ is timelike iff `norm_sq > 0`. Whenever $\rho < r_{\text{in}}$ or `norm_sq <= 0`, fall back to the locally non-rotating **ZAMO** frame ($\Omega_{\text{ZAMO}} = -g_{t\phi}/g_{\phi\phi}$, guaranteed timelike since $-(g_{tt} - g_{t\phi}^2/g_{\phi\phi}) = \Sigma\Delta/A > 0$ for $r > r_+$ or $r > 0$ when $a > M$). |
| **3. Nonzero absorption ($\alpha_\nu > 0$) has inverted attenuation direction** | `src/tracing/radiative-transfer-problem.jl` L10 | `Gradus` integrates *backwards* from observer ($\lambda = 0$) to source, so integrating `-aν * I` forward in $\lambda$ attenuates foreground plasma by background plasma! | In the **optically thin limit ($\alpha_\nu = 0$)**, $\mathcal{I} = \int (j_\nu / \nu^3)\,ds$ is completely order-independent and **100% exact**. If finite optical depth ($\tau \sim 1$) is added later, track optical depth $\tau(\lambda)$ in a 10-state custom `AbstractTrace` ($d\tau/d\lambda = \alpha_\nu\,ds/d\lambda$, $d\mathcal{I}/d\lambda = e^{-\tau}(j_\nu/\nu^3)\,ds/d\lambda$). |
| **4. The $r = 0$ chart controls whether the EHT image has a central "fake shadow"** | [common.jl](common.jl) L5–8; `src/tracing/charts.jl` L51–58 | `inner_radius = 4eps` absorbs all $q < 0$ rays at $r = 0$, painting a dark central shadow even when no horizon exists. | Run every superspinning EHT render under **both** `PolarChart(4eps, r_max)` (absorbing core) and `PolarChart(-r_escape, r_max)` + $\Sigma < \delta_{\text{ring}}$ guard (transparent $r < 0$ throat, where rebounding rays pass back through the torus a second time). |

### 4.3 Semi-Analytic $230\text{ GHz}$ Optically Thin Emissivity Model
Following standard semi-analytic EHT test models (Gralla, Holz & Wald 2019; Narayan et al. 2019; Vincent et al. 2021), define a smooth 3D synchrotron emissivity in the fluid rest frame:
$$j_\nu(r, \theta, \nu) = j_0 \, f_{\text{rad}}(\rho) \, \exp\!\left(-\frac{z^2}{2 H(\rho)^2}\right) \left(\frac{\nu}{\nu_0}\right)^{-\alpha_{\text{spec}}}, \qquad z = r\cos\theta, \quad H(\rho) = \left(\frac{H}{R}\right) \rho,$$
with $\alpha_\nu = 0$ (optically thin):
- **Vertical scale height:** $H/R \in \{0.05\text{--}0.1,\; 0.2\text{--}0.4\}$ (geometrically slim test limit to isolate higher-order photon rings cleanly vs. realistic RIAF/GRMHD thick tori).
- **Radial profile $f_{\text{rad}}(\rho)$:** Test at least two physical prescriptions to check robustness against astrophysical modelling choices:
  1. **ISCO-truncated power law:** $f_{\text{rad}}(\rho) = (\rho / r_{\text{ISCO}})^{-p}$ for $\rho \ge r_{\text{ISCO}}$ (with $p \approx 2\text{--}3$, zero for $\rho < r_{\text{ISCO}}$);
  2. **Smoothly peaking / infalling RIAF profile** (e.g. $f_{\text{rad}}(\rho) = [1 + (\rho / r_0)^2]^{-1}$ or peaked near $r_{\text{ISCO}}$) extending slightly inward to test sensitivity to inner-edge plasma.
- **Spectral index $\alpha_{\text{spec}} \approx 0.5\text{--}1.0$** (typical optically thin $230\text{ GHz}$ synchrotron): because `Gradus` divides $j_\nu$ by $\nu^3$, the observed specific intensity automatically scales with relativistic Doppler beaming as $I_{\nu_0} \propto g^{3 + \alpha_{\text{spec}}}$.
- **Dynamic Range & Display vs. Physical Pipeline:** Steep radial power laws ($p \approx 2\text{--}3$) plus $g^{3 + \alpha_{\text{spec}}}$ Doppler beaming produce $>10^2\text{--}10^3$ intensity contrast at small $r_{\text{ISCO}}$; use $\sqrt{I/I_{\max}}$ or $\log_{10}(I/I_{\max})$ for visual inspection while keeping **linear** $I(\alpha, \beta)$ for PSF convolution and FFT visibility computation.
- **Coronal `AbstractEmissivityProfile` Hook:** `Gradus.jl`'s 1D coronal profiles (`LampPostModel`, `RingCorona`) can be plugged directly into the radial factor $f_{\text{rad}}(\rho)$ via `emissivity_at(prof, ρ)` if desired.

### 4.4 Gold et al. (2020) Analytic GRRT Benchmark Model (EHT Code Verification)
To benchmark `Gradus.jl`'s covariant radiative transfer against the EHT Collaboration's standard GRRT comparison suite (Gold et al. 2020, §3.2; Baker 2025, §2.3.3), [CovariantRadiativeTransfer.jl](scripts/radiative-transfer/CovariantRadiativeTransfer.jl) implements the 4-parameter `AnalyticDiscTest(A, α, h, l₀)` model:

1. **3D Number Density (Eq. 5):**
   $$n(r, \theta) = n_0 \exp\!\left[-\frac{1}{2}\left(\left(\frac{r}{10}\right)^2 + (h\cos\theta)^2\right)\right],$$
   where $h = 0$ is a spherical cloud and larger $h$ flattens the distribution into a torus or thin equatorial disc.
2. **Fluid Specific Angular Momentum & Covariant 4-Velocity (Eqs. 6–8):**
   $$l(R) = \frac{l_0}{1 + R}\,R^{1+q}, \qquad R = r\sin\theta, \quad q = 0.5,$$
   where $l_0$ sets rotation strength ($0$ = static, $1$ = rotating). The covariantly normalized 4-velocity $u^\mu = g^{\mu\nu} u_\nu$ ($u_\mu u^\mu = -1$) is constructed directly from the inverse metric $g^{\mu\nu}(r, \theta)$ via
   $$u_\mu = (-A_{\text{norm}},\, 0,\, 0,\, A_{\text{norm}}\,l), \qquad A_{\text{norm}} = \left[-\left(g^{tt} - 2g^{t\phi}l + g^{\phi\phi}l^2\right)\right]^{-1/2}.$$
3. **Rest-Frame Emissivity & Absorptivity (Eqs. 9, 11):**
   $$j_\nu = C\,n\left(\frac{\nu}{\nu_p}\right)^{-\alpha}, \qquad \alpha_\nu = A\,C\,n\left(\frac{\nu}{\nu_p}\right)^{-(\beta + \alpha)}, \qquad \beta = 2.5,$$
   with $C = 6.2104 \times 10^{-6}$, $n_0 = \nu_p = 1$, and $A_{\text{fudge}} = 0.289$ matching Baker's Jansky flux normalisation. Each rendered image is normalised by its total integrated flux $S_{\text{tot}} = \sum I(\alpha, \beta)$ and compared on the shared scale $S / S_{\text{tot}} \in [0, 2 \times 10^{-4}]$ at $r_{\text{obs}} = 1000\,r_g$, $\vartheta = 60^\circ$, $\alpha, \beta \in [-15, 15]\,r_g$ ($128 \times 128$):

| Test | Spin $a$ | $l_0$ | $h$ | $\alpha$ | $A$ | Verified $S_{\text{tot}}$ (Jy) | Physical Regime Isolated |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Test 1** | 0.9 | 0 | 0 | $-3$ | 0 | **1.6499** | Static spherical optically thin cloud; $\alpha = -3$ cancels $\nu^3$, isolating pure Kerr lensing, D-shaped shadow, and $n = 1$ photon ring. |
| **Test 2** | 0.0 | 1 | 0 | $-2$ | 0 | **1.4431** | Schwarzschild circular shadow ($r = \sqrt{27}\,r_g$) with mild rotation ($j_\nu/\nu^3 \propto g$). |
| **Test 3** | 0.9 | 1 | $10/3$ | 0 | 0 | **0.4453** | Optically thin thick torus with polar funnels and full $g^3$ Doppler beaming (closest baseline to EHT RIAF models). |
| **Test 4** | 0.9 | 1 | $10/3$ | 0 | $0.289 \times 10^5$ | **0.2730** | Same torus with moderate self-absorption ($\alpha_\nu > 0$), softening the approaching hotspot and photon ring. |
| **Test 5** | 0.9 | 1 | $100/3$ | 0 | $0.289 \times 10^6$ | **0.0258** | Geometrically thin, optically thick disc limit with lensed underside wrapping below the shadow. |

### 4.5 Simulating EHT Observational Properties (From Raw GRRT to Synthetic VLBI)
A raw `rendergeodesics` grid represents infinite angular resolution ($\sim 0.05\,\mu\text{as}$ pixels). Mimicking actual EHT observations requires three concrete steps:

1. **Physical Sky-Angle Scaling ($r_g \to \mu\text{as}$):**
   Multiply impact parameters $(\alpha, \beta)$ by the gravitational angular scale $\theta_g = \frac{GM}{c^2 D}$:
   - **M87\* benchmark** ($M \approx 6.5 \times 10^9\,M_\odot$, $D \approx 16.8\text{ Mpc}$, $\vartheta \approx 17^\circ$): $\theta_g \approx 3.83\,\mu\text{as}/r_g$. A Schwarzschild shadow radius of $\sqrt{27}\,r_g \approx 5.20\,r_g$ yields the observed $\sim 40\text{--}42\,\mu\text{as}$ ring diameter.
   - **Sgr A\* benchmark** ($M \approx 4.15 \times 10^6\,M_\odot$, $D \approx 8.18\text{ kpc}$, $\vartheta \in \{30^\circ, 60^\circ\}$): $\theta_g \approx 5.0\,\mu\text{as}/r_g$ (ring diameter $\approx 52\,\mu\text{as}$).
2. **Instrumental PSF / Beam Convolution (`ImageFiltering.jl` — already in [Project.toml](Project.toml)):**
   Convolve the raw intensity array $I(\theta_x, \theta_y)$ with a 2D Gaussian restoring beam of $\text{FWHM}$ corresponding to standard deviation $\sigma = \text{FWHM} / (2\sqrt{2\ln 2})$:
   - **Current EHT ($230\text{ GHz}$, Earth baselines):** $\text{FWHM} = 20\,\mu\text{as} \implies \sigma \approx 8.49\,\mu\text{as}$ ($\approx 2.22\,r_g$ for M87\*, $\approx 1.70\,r_g$ for Sgr A\*).
   - **Next-Generation EHT / ngEHT ($345\text{ GHz}$):** $\text{FWHM} \approx 10\text{--}15\,\mu\text{as}$.
   - **Future Space-VLBI (BHEX):** $\text{FWHM} \approx 5\,\mu\text{as}$.
   This directly tests **resolution-dependent underdetermination**: at what angular resolution do the naked singularity's missing shadow, open crescent, and central bright core become unmistakably distinguishable from a Kerr black hole?
3. **Interferometric Visibility Amplitudes $|V(u, v)|$ (True VLBI Observable via 2D FFT):**
   By the **van Cittert–Zernike theorem**, the EHT samples the 2D Fourier transform of the sky brightness distribution at baseline vectors $\mathbf{u} = \mathbf{B}/\lambda$ (measured in gigawavelengths, $\text{G}\lambda$):
   $$V(u, v) = \iint I(\theta_x, \theta_y)\,e^{-2\pi i (u\theta_x + v\theta_y)}\,d\theta_x\,d\theta_y.$$
   Using `FFTW.jl` (already installed via `Gradus`), computing normalised visibility amplitude $|V(u)| / |V(0)|$ across $u \in [0, 10]\,\text{G}\lambda$ (Earth baseline limit at $230\text{ GHz}$) provides a sharp **quantitative metric**:
   - The **first visibility null** ($u_1$) directly measures the effective ring diameter;
   - The **visibility floor and Bessel-like ringing at $5\text{--}10\,\text{G}\lambda$** sharply separate a closed black-hole $n = 1$ photon ring from a horizonless naked-singularity core even when $20\,\mu\text{as}$ blurred images look superficially similar!

### 4.6 Actionable Tasks — Pillar 2 (EHT Imaging)
- [ ] **Task 2.1 (Schwarzschild & Kerr Baseline Validation):** Implement `OpticallyThinTorus` (`is_finite_disc = false`, $\alpha_\nu = 0$, safe `fluid_velocity`) in `src/eht_radiative.jl` and render $a = 0.0$ and $a = 0.998$ at $\vartheta = 17^\circ$ (M87\*) and $\vartheta = 60^\circ$ (Sgr A\*). Verify the Schwarzschild shadow radius ($\approx 5.20\,r_g$) and crisp $n = 1$ photon ring.
- [ ] **Task 2.2 (EHT Beam-Blurring Pipeline):** Build the angular-scaling ($\theta_g$) and `ImageFiltering.imfilter` Gaussian PSF pipeline producing matched 3-panel strips (**Raw GRRT** | **$20\,\mu\text{as}$ EHT** | **$5\,\mu\text{as}$ Space-VLBI**) on a shared brightness scale.
- [ ] **Task 2.3 (Superspinning EHT Comparison — Absorbing vs. Transparent $r = 0$):** Render ISCO-matched $a = 0.998$ vs. $a = 1.968$, plus $a = 1.05$ and $a = 1.2$, under both the `4eps` absorbing membrane and the `PolarChart(-r_escape, r_max)` transparent $r < 0$ throat. Quantify central brightness depression (shadow depth: $I_{\text{centre}} / I_{\text{peak}}$) and effective ring diameter.
- [ ] **Task 2.4 (Emissivity & Scale-Height Robustness Check):** Repeat key $a = 0.998$ vs. $a = 1.968$ EHT renders across $H/R \in \{0.05, 0.2\}$ and both radial profiles (ISCO-truncated vs. smooth RIAF) to verify which differences are robust spacetime signatures vs. plasma-model artefacts.
- [ ] **Task 2.5 (Interferometric Visibility Curves $|V(u)|$):** Compute 2D FFT visibility amplitudes along horizontal ($\text{PA} = 0^\circ$) and vertical ($\text{PA} = 90^\circ$) baseline slices up to $10\,\text{G}\lambda$, comparing first-null locations and high-baseline amplitudes between $a = 0.998$ and $a = 1.05, 1.2, 1.968$.
- [ ] **Task 2.6 (Multi-Messenger Synthesis):** Directly compare the constraining power of **X-ray $\text{Fe K}\alpha$ lines (Pillar 1)** against **$230\text{ GHz}$ EHT images & visibilities (Pillar 2)** on the exact same spin pairs ($a = 0.998$ vs. $1.05, 1.2, 1.968$).

---

## 5. Supporting Modules: Interior Boundary Models & Causal/Time-Resolved Maps

These modules tie directly into Pillars 1 and 2 and can be scaled up or down depending on remaining thesis time:

### 5.1 Singularity Interior & Control Models (Supporting Pillar 3)
- **Ring-Singularity Guard & `PointFunction` Classifier:** Pair `PolarChart(-r_escape, r_max)` with a callback guarding $\Sigma(r, \theta) = r^2 + a^2\cos^2\theta < \delta_{\text{ring}}$ (e.g. $10^{-5}$), verifying Carter-constant conservation $(E, L_z, Q)$ to $< 10^{-10}$ across $r = 0$ and converting [NegativeRDiagram.jl](Fionn/Claude/Ring-Singularity/NegativeRDiagram.jl#L423)'s fate classifier into a composable `PointFunction`.
- **4-Channel Coronal `photon_fractions`:** Compare `4eps` membrane vs. $r < 0$ throat for `LampPostModel` and `RingCorona` ($f_{\text{disc}}, f_{\infty^+}, f_{\infty^-}, f_{\text{rebound}}$).
- **Optional Wormhole Control Case:** Implement a corrected `AbstractStaticAxisSymmetric` Morris–Thorne wormhole (`g_ϕϕ = (b^2 + l^2) * sin(θ)^2`) to separate horizonless-throat lensing from Kerr's repulsive ring singularity and frame-dragging in both X-ray and EHT renders.

### 5.2 Causal Structure & Time-Resolved Maps (Supporting Pillar 4)
Every traced `GeodesicPoint` already records coordinate time `t = gp.x[1]`, enabling three progressive levels of causal analysis:
- **Level 1 (Low-Cost — Directly From Pillar 1 Tablebase & `NegativeRDiagram.jl`):** Plot observer arrival-time maps $\Delta t(\alpha, \beta)$ contrasting infinite horizon Shapiro delay ($a = 0.998$) against finite central-island turnaround delay ($a > 1$), Shapiro time *advance* in $r < 0$, and the $g_{\phi\phi} < 0$ CTC torus ($\min(dt/d\lambda) < 0$).
- **Level 2 (Stretch — 2D X-Ray Reverberation $\Psi(E, \tau)$):** Combine cached `t_obs` with `LampPostModel` `coordtime_at` and `continuum_time` (bypassing the broken Cunningham `integrate_lagtransfer` path) to show the central island separating from the direct disc in $(E, \tau)$ space.
- **Level 3 (Stretch — Fourier Timing Lags):** Apply `Gradus.lag_frequency` to extract $\tau(E)$ and $\tau(\nu)$ curves.

---

## 6. Target Thesis Figure Suite (Multi-Messenger Focus)

| Figure | Pillar | Scientific & Philosophical Point Demonstrated |
| :--- | :--- | :--- |
| **Fig. 1: Ray-Family Spectral Decomposition & Gap Opacity** | Pillar 1 | Exact breakdown of superspinning $\text{Fe K}\alpha$ profiles into `direct`, `central_island`, and `underside_loop`, reconciling `:opaque_gap` vs. `:transparent_gap`. |
| **Fig. 2: Power-Law vs. Physical Coronal Line Profiles** | Pillar 1 | Tests whether M&I (2024)'s Cosmic Censorship signatures survive realistic `LampPostModel` / `RingCorona` / Page–Thorne illumination. |
| **Fig. 3: Synthetic EHT Multi-Resolution Comparison** | Pillar 2 | Side-by-side **Raw GRRT / $20\,\mu\text{as}$ EHT / $5\,\mu\text{as}$ Space-VLBI** strips for M87\* ($\vartheta = 17^\circ$) and Sgr A\* ($\vartheta = 60^\circ$) comparing $a = 0.998$ vs. $a = 1.05, 1.2, 1.968$. |
| **Fig. 4: EHT Interior-Model Sensitivity (`4eps` vs. $r < 0$)** | Pillars 2 & 3 | Demonstrates visually and quantitatively how the $r = 0$ absorbing membrane creates a fake shadow whereas the $r < 0$ throat allows rebounding rays to brighten the centre. |
| **Fig. 5: EHT Interferometric Visibility Amplitudes $|V(u)|$** | Pillar 2 | Quantitative VLBI comparison across $0\text{--}10\,\text{G}\lambda$ showing ring-diameter nulls and high-baseline photon-ring vs. naked-singularity core signatures. |
| **Fig. 6: Arrival-Time & CTC Causal Maps** *(Supporting)* | Pillar 4 | Image-plane $\Delta t(\alpha, \beta)$ and $\min(dt/d\lambda) < 0$ maps linking observational timing to light-cone geometry and chronology violation. |
