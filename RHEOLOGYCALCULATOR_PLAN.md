# RheologyCalculator Bridge Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Let any GeoParams rheology (single law, `CompositeRheology`, `Parallel`) be solved by RheologyCalculator.jl (RC), side by side with the existing GeoParams local-iteration engine, with conformance tests proving both agree.

**Architecture:** A weak-dependency extension `GeoParamsRheologyCalculatorExt` converts GeoParams objects into RC models via one function, `to_rcmodel`. Viscous laws are *wrapped* (`GPViscous{L} <: RC.AbstractViscosity`, delegating to GeoParams `compute_εII`/`compute_τII`), so every GeoParams creep law, data-catalog entry and `Apparatus` correction works unchanged. Elastic and plastic laws are *converted* to native RC elements (`Elasticity`, `IncompressibleElasticity`, `DruckerPrager`, `DruckerPragerCap`), because RC's elastic-history and plastic-multiplier machinery keys on its own types. `CompositeRheology` → `SeriesModel`, `Parallel` → `ParallelModel`. A thin scalar entry point `compute_τII_rc` mirrors `compute_τII(c, εII, args)`. The existing GeoParams engine is untouched.

**Tech Stack:** Julia, GeoParams.jl (floor 1.12 on this branch), RheologyCalculator.jl 0.2 (local checkout `/home/albert/Documents/DevPkg/RheologyCalculator.jl`, upstream `JuliaGeodynamics/RheologyCalculator.jl`), ForwardDiff, StaticArrays.

**Spec:** The user request: "use RheologyCalculator.jl to replace the current rheology system in GeoParams; for now current and RC approaches co-exist; fix RC upstream whenever needed." No separate spec document. This plan covers the co-existence phase only; see "Later plans".

## Global Constraints

- GeoParams `julia = "1.12"` on this branch (matches RC). RC enters only as `[weakdeps]` + `[extensions]`, never `[deps]`; it is also in `[extras]` and `[targets].test`.
- `[compat]`: `RheologyCalculator = "0.3"` (raise lower bound when an upstream RC fix is released).
- No behavior change to any existing GeoParams function. The existing test suite must pass unchanged.
- Fail fast: an unsupported GeoParams type passed to `to_rcmodel` throws `ArgumentError` naming the type. Never fall back to RC's `0.0` default state functions.
- Upstream RC changes go to a branch of the RC checkout and a PR on `JuliaGeodynamics/RheologyCalculator.jl`; GeoParams work proceeds against `Pkg.develop`ed RC until released. Do not post on GitHub without the user's approval of the exact text.
- Comments, docstrings and commits follow `~/.claude/rules/code-comments.md`. Commits end with `Assisted-by: Claude Opus 5.5 <noreply@anthropic.com>`. American spelling.
- Use the Julia MCP session with Revise for iteration; `Pkg.test()` only before the PR.

## Review Focus

1. Dual numbers: RC differentiates residuals with ForwardDiff through `GPViscous`. GeoParams laws using `precision_of`, `retry_wider`, or an internal iteration (Peierls, NonLinearPeierls) must return correct Duals. Test in Task 2.
2. Zero strain rate: `compute_τII_rc(c, 0.0, args)` must return `0.0`, not `NaN`, for power-law laws (`ε^(1/n)` derivative is infinite at 0). Test in Task 5.
3. `Apparatus` correction: data-catalog laws (`AxialCompression`) carry `FT`/`FE`; wrapping must preserve them. Test in Task 2 uses `Dislocation.dry_olivine_Hirth_2003`.
4. Nondimensionalized laws: a law built with `CharDim` must convert and solve with nondimensional args and match GeoParams. Test in Task 5.
5. Strain softening: `DruckerPrager` with `LinearSoftening` must use softened `C`, `ϕ` at the point's `EII`. Test in Task 3.

---

### Task 0: Julia compat

RC declares `julia = "1.12"`. GeoParams raises its own floor to match on this branch, so RC can sit in the normal test target.

- [ ] **Step 1:** Set `julia = "1.12"` in GeoParams `Project.toml` `[compat]`; `Pkg.resolve()`.
- [ ] **Step 2:** Commit `Require Julia 1.12` (folded into the Task 1 commit is fine).

### Task 1: Extension skeleton and public stubs

**Files:**
- Modify: `Project.toml` (`[weakdeps] RheologyCalculator = "62cdc9a2-0e94-40de-8fb5-c079398d65d0"`, `[extensions] GeoParamsRheologyCalculatorExt = "RheologyCalculator"`, `[compat]`, `[extras]` + `[targets].test` entry)
- Modify: `src/GeoParams.jl` (stubs + docstrings + export, next to the Makie plotting stubs)
- Create: `ext/GeoParamsRheologyCalculatorExt/GeoParamsRheologyCalculatorExt.jl` (module; `include`s the files of Tasks 2–5)
- Create: `test/test_RheologyCalculator.jl`

**Interfaces — Produces:**
- `GeoParams.to_rcmodel(x, args::NamedTuple = (;))` — stub `function to_rcmodel end`; methods live in the extension. `args` is read only for state-dependent parameters (softening `EII`).
- `GeoParams.compute_τII_rc(c, εII, args; kwargs...)` — stub; `kwargs` forwarded to `RC.solve`.
- Ext fallback: `to_rcmodel(x, args = (;))` throws `ArgumentError("$(typeof(x)) has no RheologyCalculator equivalent")`.

- [ ] **Step 1:** Test: `using GeoParams, RheologyCalculator`; `@test Base.get_extension(GeoParams, :GeoParamsRheologyCalculatorExt) !== nothing`; `@test_throws "has no RheologyCalculator equivalent" to_rcmodel(ConstantDensity())`.
- [ ] **Step 2:** Run; expect failure (`to_rcmodel` undefined).
- [ ] **Step 3:** Add stubs, extension module, fallback method, `Pkg.resolve()`.
- [ ] **Step 4:** Run the test; expect pass. Run `test_Aqua.jl`; expect pass (stale-deps / compat checks).
- [ ] **Step 5:** Commit `Add RheologyCalculator extension skeleton`.

### Task 2: Viscous wrapper

**Files:**
- Create: `ext/GeoParamsRheologyCalculatorExt/viscous.jl`
- Test: extend the Task 1 test file, testset `"viscous wrapper"`

**Interfaces — Produces:**
- `struct GPViscous{L} <: RC.AbstractViscosity; law::L; end` (ext-internal, not exported).
- `to_rcmodel(law::AbstractCreepLaw, args = (;)) = GPViscous(law)`; same for any other GeoParams viscous `AbstractConstitutiveLaw` that defines `compute_εII` and `compute_τII` (check `LinearViscous`, `PowerlawViscous`, `ArrheniusType`, `HerschelBulkley`, `CustomRheology`, `MeltViscosity` family; each either maps or is listed in the fallback test).
- RC methods on `GPViscous`: `series_state_functions → (RC.compute_strain_rate,)`, `parallel_state_functions → (RC.compute_stress,)`, `compute_strain_rate(w; τ, kw...) = compute_εII(w.law, τ, values-of-kw-as-NamedTuple)`, `compute_stress(w; ε, kw...) = compute_τII(w.law, ε, ...)`, `compute_viscosity(w; ε, kw...) = τ/(2ε)`, `compute_viscosity_parallel(w; τ, kw...) = τ/(2 ε̇(τ))`, `viscosity_depends_on_state(w) = islinear(w.law) isa NonLinearRheologyTrait`.
- Strip RC's own keys (`τ`, `ε`, `λ`, `τ_pl`, …) before forwarding: GeoParams laws accept `args...` but must receive GeoParams names (`T`, `P`, `d`, `f`, …).

- [ ] **Step 1:** Tests, for `law in (SetDislocationCreep(Dislocation.dry_olivine_Hirth_2003), SetDiffusionCreep(Diffusion.dry_anorthite_Rybacki_2006), LinearViscous(η = 1e21), SetPeierlsCreep(Peierls.dry_olivine_Mei_2010), SetGrainBoundarySliding(GBS.dry_olivine_Hirth_2003))`, with `args = (; T = 1400.0, P = 1e9, d = 1e-3)`, `τ = 1e7`, `ε = 1e-15`:
  `@test RC.compute_strain_rate(to_rcmodel(law); τ, args...) ≈ compute_εII(law, τ, args)`;
  `@test RC.compute_stress(to_rcmodel(law); ε, args...) ≈ compute_τII(law, ε, args)`;
  `@test ForwardDiff.derivative(t -> RC.compute_strain_rate(to_rcmodel(law); τ = t, args...), τ) ≈ dεII_dτII(law, τ, args)` (Review Focus 1, 3);
  `@test !RC.viscosity_depends_on_state(to_rcmodel(LinearViscous()))`; `@test RC.viscosity_depends_on_state(to_rcmodel(law_dislocation))`.
  Use the exact catalog names from `dislocation_law_list()` etc. if any above differ.
- [ ] **Step 2:** Run; expect failure (fallback `ArgumentError`).
- [ ] **Step 3:** Implement `viscous.jl`.
- [ ] **Step 4:** Run; expect pass. A Dual failure inside a GeoParams law is a GeoParams bug: fix it in GeoParams in this task with its own test in that law's test file.
- [ ] **Step 5:** Commit `Wrap GeoParams creep laws as RheologyCalculator elements`.

### Task 3: Elastic and plastic conversion

**Files:**
- Create: `ext/GeoParamsRheologyCalculatorExt/elastic_plastic.jl`
- Test: testset `"elastic and plastic conversion"`

**Interfaces — Produces** (`RM = RheologyCalculator.RheologyModels`; values read with `@unpack_val` / `.val`):
- `to_rcmodel(e::ConstantElasticity, args = (;))` → `RM.IncompressibleElasticity(G)` if `isinf(Kb)`, else `RM.Elasticity(G, Kb)`.
- `to_rcmodel(p::DruckerPrager, args = (;))` → `RM.DruckerPrager(C, ϕ, Ψ, 0)` (η_vp = 0: GeoParams `DruckerPrager` is unregularized; RC's 3-arg default `one(C)` must not be used).
- `to_rcmodel(p::DruckerPrager_regularised, args = (;))` → `RM.DruckerPrager(C, ϕ, Ψ, η_vp)`.
- `to_rcmodel(p::DruckerPragerCap, args = (;))` → `RM.DruckerPragerCap(; C, ϕ, ψ = Ψ, η_vp, Pt = pT)`.
- Softening: `C` and `ϕ` (and `Ψ` for the cap) come from GeoParams' softening functions evaluated at `get(args, :EII, 0)`, the same call the GeoParams yield function makes.

- [ ] **Step 1:** Tests:
  `@test to_rcmodel(ConstantElasticity()) isa RM.IncompressibleElasticity`;
  `e = to_rcmodel(ConstantElasticity(; G = 5e10, ν = 0.3)); @test e isa RM.Elasticity && e.G == 5e10 && e.K ≈ 2*5e10*1.3/(3*0.4)`;
  `p = to_rcmodel(DruckerPrager(; C = 1e6, ϕ = 30)); @test p.η_vp == 0 && p.C == 1e6 && p.ϕ == 30`;
  `@test to_rcmodel(DruckerPrager_regularised(; η_vp = 1e20)).η_vp == 1e20`;
  `@test to_rcmodel(DruckerPragerCap(; pT = -2e5)).Pt == -2e5`;
  softening (Review Focus 5): `s = DruckerPrager(LinearSoftening((15.0, 30.0), (0.0, 1.0)), NoSoftening(); ϕ = 30)` (match the constructor in `test_Softening.jl`); `@test to_rcmodel(s, (; EII = 1.0)).ϕ ≈ 15`.
- [ ] **Step 2:** Run; expect failure.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Run; expect pass.
- [ ] **Step 5:** Commit `Convert GeoParams elasticity and plasticity to RheologyCalculator`.

### Task 4: Composite conversion

**Files:**
- Create: `ext/GeoParamsRheologyCalculatorExt/composite.jl`
- Test: testset `"composite conversion"`

**Interfaces — Produces:**
- `to_rcmodel(c::CompositeRheology, args = (;)) = RC.SeriesModel(map(e -> to_rcmodel(e, args), c.elements)...)`
- `to_rcmodel(p::Parallel, args = (;)) = RC.ParallelModel(map(e -> to_rcmodel(e, args), p.elements)...)`
- `to_rcmodel(m::MaterialParams, args = (;)) = to_rcmodel(m.CompositeRheology[1], args)`; throws the Task 1 `ArgumentError` when `m.CompositeRheology` is empty.

- [ ] **Step 1:** Tests:
  `m = to_rcmodel(CompositeRheology(LinearViscous(), ConstantElasticity())); @test m isa RC.SeriesModel && size(m) == (2, 0)`;
  `m = to_rcmodel(CompositeRheology(LinearViscous(), Parallel(LinearViscous(), ConstantElasticity()))); @test size(m) == (1, 1) && m.branches[1] isa RC.ParallelModel`;
  `@test_throws "has no RheologyCalculator equivalent" to_rcmodel(CompositeRheology(LinearViscous(), ConstantDensity()))` (or another non-rheology element the `CompositeRheology` constructor accepts).
- [ ] **Step 2–4:** Fail, implement, pass.
- [ ] **Step 5:** Commit `Convert GeoParams composites to RheologyCalculator models`.

### Task 5: `compute_τII_rc` and conformance

**Files:**
- Create: `ext/GeoParamsRheologyCalculatorExt/solve.jl`
- Test: testset `"conformance with GeoParams engine"`

**Interfaces — Produces:**
- `compute_τII_rc(c, εII, args; kwargs...)::typeof(εII)` where `c` is any input `to_rcmodel` accepts. Algorithm:
  1. `model = to_rcmodel(c, args)`.
  2. `vars = (; ε = εII, θ = get(args, :θ, zero(εII)))`.
  3. `others = merge(args, (; dt = get(args, :dt, Inf), τ0 = get(args, :τII_old, zero(εII)), P0 = get(args, :P_old, args.P)))` — GeoParams names `τII_old`, `P_old` map to RC's `τ0`, `P0`.
  4. `x0 = RC.initial_guess_x(model, vars, (; τ = zero(εII), P = args.P), others)`; `sol = RC.solve(model, x0, vars, others; kwargs...)` (RC throws `NonConvergenceError` on failure: keep that).
  5. Return the global `τ` entry of `sol.x` (locate with `RC.x_keys(model)`).

- [ ] **Step 1:** Conformance tests, each `@test compute_τII_rc(c, εII, args) ≈ compute_τII(c, εII, args) rtol = 1e-6` (GeoParams' local-iteration tolerance), `εII = 1e-15`, `args = (; T = 1400.0, P = 1e9, d = 1e-3, dt = 1e11, τII_old = 1e6, P_old = 1e9)`:
  (a) `SetDislocationCreep(Dislocation.dry_olivine_Hirth_2003)` alone;
  (b) `CompositeRheology(diffusion, dislocation)`;
  (c) Maxwell: `CompositeRheology(dislocation, ConstantElasticity())`;
  (d) Kelvin–Voigt branch: `CompositeRheology(LinearViscous(), Parallel(LinearViscous(η = 1e21), ConstantElasticity()))`;
  (e) VEP: `CompositeRheology(LinearViscous(η = 1e22), ConstantElasticity(), DruckerPrager_regularised(; C = 1e6, η_vp = 1e19))` at a strain rate that yields;
  (f) Peierls + dislocation composite;
  (g) nondimensional (Review Focus 4): (c) built through `SetMaterialParams(...; CharDim = GEO_units())` with `nondimensionalize`d `εII` and args;
  (h) zero strain rate (Review Focus 2): `@test compute_τII_rc(c_b, 0.0, args) == 0` and `!isnan`.
  Where GeoParams and RC disagree, decide which is right by an analytic limit (single law, linear Maxwell closed form) before fixing either side.
- [ ] **Step 2:** Run; expect failure (stub has no method).
- [ ] **Step 3:** Implement `solve.jl`.
- [ ] **Step 4:** Run; expect pass. Failures traced into RC (initial guess for nonlinear laws, ε = 0 handling, scalar `τ0` with one spring) get an RC branch + RC test + PR draft; GeoParams then `Pkg.develop`s that branch until released, and the compat lower bound rises to the release.
- [ ] **Step 5:** Commit `Add compute_τII_rc and conformance tests`.

### Task 6: Documentation

**Files:**
- Create: `docs/src/man/rheologycalculator.md` — what `to_rcmodel` maps (table: GeoParams type → RC element), args-name mapping (`τII_old`→`τ0`, `P_old`→`P0`), one Maxwell example using `compute_τII_rc`, and the unsupported-type error.
- Modify: `docs/src/.vitepress/config.mts` (sidebar entry), `docs/Project.toml` (add RheologyCalculator), `docs/make.jl` (load RC so extension docstrings resolve).

- [ ] **Step 1:** Build: `julia --project=docs docs/make.jl`; expect no missing-docstring or cross-ref warnings for `to_rcmodel`, `compute_τII_rc`.
- [ ] **Step 2:** Commit `Document RheologyCalculator bridge`.
- [ ] **Step 3:** Full `Pkg.test()` on current release; open GeoParams PR after user approval of text.

---

## Later plans (not in scope here)

1. Phase-dispatched array routines (`compute_viscosity_εII(MatParam, phase, …)`, `compute_τij`, `compute_p_τij`) gaining an RC backend selectable by keyword; tensor path through RC `vars_2D`/`vars_3D` and `tangent`.
2. GPU: confirm `GPViscous` of nondimensional laws is `isbits` and RC `solve` runs in a KernelAbstractions kernel (`test_GPU.jl`).
3. Port missing behavior into RC where wrapping is not enough (GeoParams softening inside RC plastic elements; melt weakening).
4. Deprecate `src/CompositeRheologies/NonlinearIterations.jl` once conformance covers every composite GeoParams supports; then remove, and promote RC to `[deps]`.
