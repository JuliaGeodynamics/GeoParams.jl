import GeoParamsSpec

/-!
`lake env lean --run Golden.lean <dir>` writes the golden vectors that
`test/test_LeanConformance.jl` compares GeoParams against. Every value is
computed in `Float` from the same definitions the theorems are stated about.
Each CSV row is self-contained: parameters, inputs, outputs.
-/

open GeoParamsSpec

/-- `CorrectionFactor(apparatus)` in `src/CreepLaw/CreepLaw.jl`; codes match
`AxialCompression = 1`, `SimpleShear = 2`, `Invariant = 3`. -/
def correction : Float → Float × Float
  | 1.0 => (Float.sqrt 3.0, 2.0 / Float.sqrt 3.0)
  | 2.0 => (2.0, 2.0)
  | _ => (1.0, 1.0)

def R : Float := 8.3145

/-- Stress / strain-rate pairs, temperatures, pressures, fugacities. -/
def creepInputs : List (Float × Float × Float × Float × Float) := Id.run do
  let mut out := []
  for (τ, ε) in [(1e5, 1e-18), (1e6, 1e-16), (1e7, 1e-14), (1e8, 1e-12)] do
    for T in [800.0, 1200.0, 1600.0] do
      for P in [0.0, 1e9] do
        for f in [1.0, 1e8] do
          out := out ++ [(τ, ε, T, P, f)]
  return out

def dislocationCSV : String :=
  csv ["apparatus", "n", "r", "A", "E", "V", "R", "FT", "FE", "tau", "eps", "T", "P", "f",
      "eps_of_tau", "tau_of_eps", "deps_dtau", "dtau_deps"] <| Id.run do
    let mut rows := []
    -- (n, r, A, E, V, apparatus) in SI units
    for (n, r, A, E, V, app) in [(3.5, 0.0, 1.1e-16, 530e3, 14e-6, 1.0),
        (4.0, 1.2, 1.0e-28, 223e3, 0.0, 2.0), (1.0, 0.0, 1.0e-20, 300e3, 5e-6, 3.0)] do
      let (FT, FE) := correction app
      let p : Dislocation.Params Float := { n, r, A, E, V, R, FT, FE }
      for (τ, ε, T, P, f) in creepInputs do
        rows := rows ++ [[app, n, r, A, E, V, R, FT, FE, τ, ε, T, P, f,
          Dislocation.εII p τ T P f, Dislocation.τII p ε T P f,
          Dislocation.dεII_dτII p τ T P f, Dislocation.dτII_dεII p ε T P f]]
    return rows

def diffusionCSV : String :=
  csv ["apparatus", "n", "r", "p", "A", "E", "V", "R", "FT", "FE", "d", "tau", "eps", "T", "P",
      "f", "eps_of_tau", "tau_of_eps", "deps_dtau", "dtau_deps"] <| Id.run do
    let mut rows := []
    -- (n, r, p, A, E, V, apparatus) in SI units
    for (n, r, p, A, E, V, app) in [(1.0, 0.0, -3.0, 1.5e-15, 375e3, 6e-6, 1.0),
        (1.0, 1.0, -2.0, 2.5e-19, 335e3, 4e-6, 2.0), (1.3, 0.7, -2.5, 1.0e-17, 300e3, 0.0, 3.0)] do
      let (FT, FE) := correction app
      let q : Diffusion.Params Float := { n, r, p, A, E, V, R, FT, FE }
      for d in [1e-5, 1e-3] do
        for (τ, ε, T, P, f) in creepInputs do
          rows := rows ++ [[app, n, r, p, A, E, V, R, FT, FE, d, τ, ε, T, P, f,
            Diffusion.εII q τ T P f d, Diffusion.τII q ε T P f d,
            Diffusion.dεII_dτII q τ T P f d, Diffusion.dτII_dεII q ε T P f d]]
    return rows

/-- Tensor components spanning signs, zero and magnitudes. -/
def comps : List Float := [-3.2e6, -1.0, 0.0, 0.5, 7.3e5, 1e8]

/-- Four distinct neighbor values derived from one component. -/
def neighbors (x : Float) : Float × Float × Float × Float :=
  (x, 0.9 * x + 1.0, 1.1 * x - 2.0, -0.5 * x)

def flat4 (t : Float × Float × Float × Float) : List Float := [t.1, t.2.1, t.2.2.1, t.2.2.2]

def tensor2DCSV : String :=
  csv ["xx", "yy", "xy", "xy1", "xy2", "xy3", "xy4", "xx1", "xx2", "xx3", "xx4",
      "yy1", "yy2", "yy3", "yy4", "omega", "dt",
      "inv", "inv_voigt", "inv_stag", "inv_stag_diag", "rot_xx", "rot_yy", "rot_xy"] <| Id.run do
    let mut rows := []
    for xx in comps do
      for yy in comps do
        for xy in comps do
          let (ω, dt) := if xx < yy then (0.37, 2.5) else (-1.3e-3, 7.0e2)
          let (xy₁, xy₂, xy₃, xy₄) := neighbors xy
          let rot := TensorAlgebra.rotateElasticStress2D ω xx yy xy dt
          rows := rows ++ [[xx, yy, xy] ++ flat4 (neighbors xy) ++ flat4 (neighbors xx) ++
            flat4 (neighbors yy) ++ [ω, dt,
            TensorAlgebra.secondInvariant2 xx yy xy,
            TensorAlgebra.secondInvariantVoigt2 xx yy xy,
            TensorAlgebra.secondInvariantStaggered2 xx yy xy₁ xy₂ xy₃ xy₄,
            TensorAlgebra.secondInvariantStaggeredDiag2 (neighbors xx) (neighbors yy) xy,
            rot.1, rot.2.1, rot.2.2]]
    return rows

def tensor3DCSV : String :=
  csv ["xx", "yy", "zz", "yz", "xz", "xy", "omega1", "omega2", "omega3", "dt",
      "inv", "inv_voigt", "inv_stag", "inv_stag_diag",
      "rot_xx", "rot_yy", "rot_zz", "rot_yz", "rot_xz", "rot_xy"] <| Id.run do
    let mut rows := []
    let cs := [-3.2e6, 0.0, 0.5, 1e8]
    let mut k := 0
    for xx in cs do
      for yy in cs do
        for zz in cs do
          for yz in cs do
            for xy in cs do
              k := k + 1
              let xz := 0.3 * yz - xy
              let (ω₁, ω₂, ω₃) : Float × Float × Float :=
                match k % 3 with
                | 0 => (0.0, 0.0, 0.0)
                | 1 => (0.2, -1.1, 0.7)
                | _ => (-3e-3, 0.0, 5e-4)
              let dt := 1.7
              let r := TensorAlgebra.rotateElasticStress3D ω₁ ω₂ ω₃ xx yy zz yz xz xy dt
              rows := rows ++ [[xx, yy, zz, yz, xz, xy, ω₁, ω₂, ω₃, dt,
                TensorAlgebra.secondInvariant3 xx yy zz yz xz xy,
                TensorAlgebra.secondInvariantVoigt3 xx yy zz yz xz xy,
                TensorAlgebra.secondInvariantStaggered3 xx yy zz (neighbors yz) (neighbors xz)
                  (neighbors xy),
                TensorAlgebra.secondInvariantStaggeredDiag3 (neighbors xx) (neighbors yy)
                  (neighbors zz) yz xz xy,
                r.1, r.2.1, r.2.2.1, r.2.2.2.1, r.2.2.2.2.1, r.2.2.2.2.2]]
    return rows

def deg (x : Float) : Float := x * 3.141592653589793 / 180.0

def druckerPrager2DCSV : String :=
  csv ["phi", "psi", "sinphi", "cosphi", "sinpsi", "C", "P", "Pf", "tauII", "pert", "F",
      "xx", "yy", "xy", "dq_xx", "dq_yy", "dq_xy", "ps",
      "eta_ve", "eta_vp", "K", "dt", "h", "lambda"] <| Id.run do
    let mut rows := []
    let mut k := 0
    for (ϕ, ψ) in [(30.0, 0.0), (20.0, 10.0)] do
      let (sϕ, cϕ, sψ) := (Float.sin (deg ϕ), Float.cos (deg ϕ), Float.sin (deg ψ))
      for C in [1e6, 2e7] do
        for (P, Pf) in [(0.0, 0.0), (1e8, 3e7), (-5e6, 0.0)] do
          for (xx, yy, xy) in [(1e6, -1e6, 0.0), (0.0, 0.0, 3e6), (2e6, 5e5, -7e5),
              (-4e7, 1e7, 2e7), (0.0, 0.0, 0.0)] do
            k := k + 1
            let τII := TensorAlgebra.secondInvariantVoigt2 xx yy xy
            let pert := if k % 2 == 0 then 1.0 else 0.9
            let F := DruckerPrager.yieldFunction sϕ cϕ C τII P Pf pert
            let dq := DruckerPrager.dQdτ2 xx yy xy
            let ps := DruckerPrager.plasticStrain2 xx yy xy 1.0
            let (ηve, ηvp, K, dt, h) := (1e21, 1e19, 3e10, 1e10, 1e7)
            rows := rows ++ [[ϕ, ψ, sϕ, cϕ, sψ, C, P, Pf, τII, pert, F, xx, yy, xy,
              dq.1, dq.2.1, dq.2.2, ps, ηve, ηvp, K, dt, h,
              DruckerPrager.lambda sϕ cϕ sψ F ηve ηvp K dt h ps]]
    return rows

def druckerPrager3DCSV : String :=
  csv ["xx", "yy", "zz", "yz", "xz", "xy", "dq_xx", "dq_yy", "dq_zz", "dq_yz", "dq_xz", "dq_xy",
      "ps"] <| Id.run do
    let mut rows := []
    for (xx, yy, zz, yz, xz, xy) in [(1e6, -1e6, 0.0, 0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0, 0.0, 0.0, 3e6), (0.0, 0.0, 0.0, 2e6, 0.0, 0.0),
        (2e6, 5e5, -2.5e6, 1e5, -3e5, 7e5),
        (-4e7, 1e7, 3e7, 2e7, 5e6, -1e7), (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)] do
      let dq := DruckerPrager.dQdτ3 xx yy zz yz xz xy
      rows := rows ++ [[xx, yy, zz, yz, xz, xy, dq.1, dq.2.1, dq.2.2.1, dq.2.2.2.1, dq.2.2.2.2.1,
        dq.2.2.2.2.2, DruckerPrager.plasticStrain3 xx yy zz yz xz xy 1.0]]
    return rows

/-- Melt fraction and derivative for the models 1 Caricchi, 2 Smooth3rdOrder, 3 Quadratic,
4 4thOrder, 5 5thOrder, 6 Assimilation. Parameter set 1 holds the GeoParams defaults; the
others are listed in `test/test_LeanConformance.jl`. -/
def meltLaws : List (Float × Float × (Bool → Float → Float × Float)) :=
  open MeltFraction in
  let caricchi a b c := fun ab T => (caricchiLaw ab a b c T, caricchiLaw_dϕdT ab a b c T)
  let smooth3 a b c d T0 Tchar := fun ab T =>
    (smooth3Law ab a b c d T0 Tchar T, smooth3Law_dϕdT ab a b c d T0 Tchar T)
  let quad Ts Tl := fun ab T => (quadratic ab Ts Tl T, quadratic_dϕdT ab Ts Tl T)
  let fourth b c d e f Ts Tl := fun ab T =>
    (poly4 ab b c d e f Ts Tl T, poly4_dϕdT ab b c d e Ts Tl T)
  let fifth a b c d e f Ts Tl := fun ab T =>
    (poly5 ab a b c d e f Ts Tl T, poly5_dϕdT ab a b c d e Ts Tl T)
  let assim Ts Tl a := fun ab T => (assimilation ab Ts Tl a T, assimilation_dϕdT ab Ts Tl a T)
  [(1.0, 1.0, caricchi 800.0 23.0 273.15),
    (1.0, 2.0, caricchi 900.0 40.0 273.0),
    (1.0, 3.0, caricchi 800.0 (-23.0) 273.15),
    (2.0, 1.0, smooth3 517.9 (-1619.0) 1699.0 (-597.4) 273.15 1000.0),
    (2.0, 2.0, smooth3 3043.0 (-10552.0) 12204.9 (-4709.0) 273.15 1000.0),
    (2.0, 3.0, smooth3 517.9 (-1619.0) 1699.0 (-597.4) 300.0 1100.0),
    (3.0, 1.0, quad 963.15 1273.15),
    (3.0, 2.0, quad 1000.0 1500.0),
    (4.0, 1.0, fourth (-7.594512597174117e-10) 3.469192091489447e-6 (-0.00592352980926)
      4.482855645604745 (-1.268730161921053e+3) 963.15 1270.15),
    (4.0, 2.0, fourth 1e-12 (-2e-9) 1e-6 2e-3 (-2.0) 900.0 1400.0),
    (5.0, 1.0, fifth 2.083291971482524e-12 (-1.239502833666574e-8) 2.938887604687626e-5
      (-0.034711533077108) 20.425403874539178 (-4.790664658179178e+3) 963.15 1388.2),
    (5.0, 2.0, fifth 1e-16 1e-12 (-2e-9) 1e-6 2e-3 (-2.0) 900.0 1400.0),
    (6.0, 1.0, assim 973.15 1173.15 0.005),
    (6.0, 2.0, assim 900.0 1300.0 0.1),
    (6.0, 3.0, assim 973.15 1173.15 1e15),
    (6.0, 4.0, assim 973.15 1173.15 1e-12)]

def meltCSV : String :=
  csv ["model", "set", "bounds", "T", "phi", "dphidT"] <| Id.run do
    let mut rows := []
    let special := [963.15, 973.15, 1073.15, 1173.15, 1270.15, 1273.15, 1300.0, 1330.0, 1388.2]
    let fine := (List.range 61).map fun i => 500.0 + 25.0 * i.toFloat
    let coarse := (List.range 31).map fun i => 500.0 + 50.0 * i.toFloat
    for (model, set, law) in meltLaws do
      for (bounds, ab) in [(1.0, true), (0.0, false)] do
        for T in (if set == 1.0 then fine else coarse) ++ special do
          let (ϕ, dϕ) := law ab T
          rows := rows ++ [[model, set, bounds, T, ϕ, dϕ]]
    return rows

def elasticityCSV : String :=
  csv ["branch", "in1", "in2", "G", "nu", "Kb", "E", "tau", "tau_old", "eps", "dt", "P", "P_old",
      "eps_of_tau", "tau_of_eps", "deps_dtau", "dtau_deps", "epsvol", "p_of_epsvol", "depsvol_dp",
      "dp_depsvol"] <| Id.run do
    let mut rows := []
    -- branch: 1 (G, ν), 2 (Kb, ν), 3 (E, ν), 4 (Kb, G), 5 (G, E), 6 (Kb, E)
    for (branch, x, y) in [(1.0, 3e10, 0.25), (2.0, 5e10, 0.3), (3.0, 7e10, 0.2),
        (4.0, 4e10, 2.5e10), (1.0, 1e10, -0.5), (2.0, 2e11, 0.0), (3.0, 1e9, 0.49), (4.0, 1e10, 4e10),
        (4.0, 1e14, 1e10), (5.0, 3e10, 7e10), (5.0, 1e10, 5e9), (6.0, 5e10, 7e10),
        (6.0, 2e10, 1.5e11)] do
      let m := match branch with
        | 1.0 => Elasticity.fromGν x y
        | 2.0 => Elasticity.fromKbν x y
        | 3.0 => Elasticity.fromEν x y
        | 4.0 => Elasticity.fromKbG x y
        | 5.0 => Elasticity.fromGE x y
        | _ => Elasticity.fromKbE x y
      let (G, ν, Kb, E) := m
      for (τ, τ_old, ε, dt, P, P_old) in [(1e7, 0.0, 1e-15, 1e11, 1e8, 9e7),
          (3e6, 5e6, -2e-14, 3e9, 0.0, 1e6)] do
        rows := rows ++ [[branch, x, y, G, ν, Kb, E, τ, τ_old, ε, dt, P, P_old,
          Elasticity.εII G τ τ_old dt, Elasticity.τII G ε τ_old dt,
          Elasticity.dεII_dτII G dt, Elasticity.dτII_dεII G dt, Elasticity.εvol Kb P P_old dt,
          Elasticity.pressure Kb ε P_old dt, Elasticity.dεvol_dp Kb dt, Elasticity.dp_dεvol Kb dt]]
    return rows

def compositeCSV : String :=
  csv ["n", "A", "E", "V", "FT", "FE", "nd", "pd", "Ad", "Ed", "Vd", "eta", "R", "d", "tau",
      "T", "P", "eps_of_tau"] <| Id.run do
    let mut rows := []
    let (FT, FE) := correction 1.0
    let pdis : Dislocation.Params Float :=
      { n := 3.5, r := 0.0, A := 1.1e-16, E := 530e3, V := 14e-6, R, FT, FE }
    let pdif : Diffusion.Params Float :=
      { n := 1.0, r := 0.0, p := -3.0, A := 1.5e-15, E := 375e3, V := 6e-6, R, FT, FE }
    for η in [1e19, 1e23] do
      for d in [1e-5, 1e-3] do
        for (τ, _, T, P, f) in creepInputs do
          if f == 1.0 then
            rows := rows ++ [[pdis.n, pdis.A, pdis.E, pdis.V, FT, FE, pdif.n, pdif.p, pdif.A,
              pdif.E, pdif.V, η, R, d, τ, T, P,
              Composite.seriesεII pdis pdif η τ T P f d]]
    return rows

/-- `GEO_units()`: 10 MPa, 1000 km, η/σ = 1e20 Pa s / 10 MPa, 1000 °C, and the
amount that makes the gas constant (`Unitful.R`) one. -/
def geoUnits : Scaling.Units Float :=
  let σ := 1e7; let L := 1e6; let Θ := 1273.15
  { σ, L, t := 1e20 / σ, Θ, N := σ * L * L * L / (8.31446261815324 * Θ) }

/-- Rows for one law: `default_A = 1` rows use the constructor's default `A`. -/
def scalingInputs : List (Float × Float × Float × Float) := Id.run do
  let mut out := []
  for τ in [1e5, 1e8] do
    for T in [800.0, 1600.0] do
      for P in [0.0, 1e9] do
        for f in [1.0, 1e8] do
          out := out ++ [(τ, T, P, f)]
  return out

def dislocationScalingCSV : String :=
  csv ["default_A", "n", "r", "A", "E", "V", "R", "tau", "T", "P", "f", "A_nd", "E_nd", "V_nd",
      "R_nd", "tau_nd", "T_nd", "P_nd", "f_nd", "eps", "eps_nd"] <| Id.run do
    let u := geoUnits
    let mut rows := []
    for (dflt, n, r, A, E, V) in [(0.0, 3.5, 1.2, 1.1e-16, 530e3, 14e-6),
        (1.0, 3.5, 1.2, 1.5e6, 476e3, 6e-6), (1.0, 1.0, 0.0, 1.5e6, 476e3, 6e-6)] do
      let (FT, FE) := correction 1.0
      let p : Dislocation.Params Float := { n, r, A, E, V, R, FT, FE }
      let p_nd := Scaling.dislocation u p
      for (τ, T, P, f) in scalingInputs do
        let (τ_nd, T_nd, P_nd, f_nd) := (τ / u.σ, T / u.Θ, P / u.σ, f / u.σ)
        rows := rows ++ [[dflt, n, r, A, E, V, R, τ, T, P, f, p_nd.A, p_nd.E, p_nd.V, p_nd.R,
          τ_nd, T_nd, P_nd, f_nd, Dislocation.εII p τ T P f, Dislocation.εII p_nd τ_nd T_nd P_nd f_nd]]
    return rows

def diffusionScalingCSV : String :=
  csv ["default_A", "n", "r", "p", "A", "E", "V", "R", "d", "tau", "T", "P", "f", "A_nd", "E_nd",
      "V_nd", "R_nd", "d_nd", "tau_nd", "T_nd", "P_nd", "f_nd", "eps", "eps_nd"] <| Id.run do
    let u := geoUnits
    let mut rows := []
    for (dflt, n, r, p, A, E, V) in [(0.0, 1.0, 0.7, -3.0, 1.5e-15, 375e3, 6e-6),
        (1.0, 1.0, 1.0, -2.0, 1.5e6, 500e3, 24e-6)] do
      let (FT, FE) := correction 1.0
      let q : Diffusion.Params Float := { n, r, p, A, E, V, R, FT, FE }
      let q_nd := Scaling.diffusion u q
      for d in [1e-5, 1e-3] do
        for (τ, T, P, f) in scalingInputs do
          let (τ_nd, T_nd, P_nd, f_nd, d_nd) := (τ / u.σ, T / u.Θ, P / u.σ, f / u.σ, d / u.L)
          rows := rows ++ [[dflt, n, r, p, A, E, V, R, d, τ, T, P, f, q_nd.A, q_nd.E, q_nd.V, q_nd.R,
            d_nd, τ_nd, T_nd, P_nd, f_nd, Diffusion.εII q τ T P f d, Diffusion.εII q_nd τ_nd T_nd P_nd f_nd d_nd]]
    return rows

def gbsCSV : String :=
  csv ["apparatus", "n", "p", "A", "E", "V", "R", "FT", "FE", "d", "tau", "eps", "T", "P",
      "eps_of_tau", "tau_of_eps", "deps_dtau", "dtau_deps"] <| Id.run do
    let mut rows := []
    for (n, p, A, E, V, app) in [(3.5, -2.0, 6.5e-30, 400e3, 18e-6, 1.0),
        (2.0, -1.0, 1.0e-20, 300e3, 0.0, 3.0), (1.0, 0.5, 1.0e-18, 350e3, -5e-6, 2.0)] do
      let (FT, FE) := correction app
      let q : GBS.Params Float := { n, p, A, E, V, R, FT, FE }
      for d in [1e-5, 1e-3] do
        for (τ, ε, T, P, f) in creepInputs do
          if f == 1.0 then
            rows := rows ++ [[app, n, p, A, E, V, R, FT, FE, d, τ, ε, T, P,
              GBS.εII q τ T P d, GBS.τII q ε T P d, GBS.dεII_dτII q τ T P d,
              GBS.dτII_dεII q ε T P d]]
    return rows

/-- Peierls rows cover stresses up to `τ_P / F_T` and beyond it, and strain rates `eps` below the one at
zero stress, zero included, and above the one at `τ_P / F_T`. -/
def peierlsCSV : String :=
  csv ["law", "apparatus", "n", "q", "o", "TauP", "A", "E", "R", "FT", "FE", "tau", "eps", "T",
      "eps_of_tau", "tau_of_eps"] <| Id.run do
    let mut rows := []
    -- `PeierlsCreep`: (n, q, o, TauP, A, E, apparatus)
    for (n, q, o, TauP, A, E, app) in [(1.0, 2.0, 1.0, 8.5e9, 5.7e11, 476e3, 1.0),
        (1.0, 2.0, 1.0, 8.5e9, 5.7e11, 476e3, 3.0), (1.0, 2.0, 0.5, 15e9, 1e6, 450e3, 1.0),
        (3.0, 1.4, 0.7, 3.8e9, 2e8, 566e3, 2.0)] do
      let (FT, FE) := correction app
      let p : Peierls.Params Float := { n, q, o, TauP, A, E, R, FT, FE }
      for T in [800.0, 1200.0, 1600.0] do
        let row := fun τ ε => [1.0, app, n, q, o, TauP, A, E, R, FT, FE, τ, ε, T,
          Peierls.εII p τ T, Peierls.τII p ε T]
        for s in [0.0, 0.1, 0.5, 0.9, 1.0, 1.1, 1.5, 3.0] do
          let τ := s * TauP / FT
          rows := rows ++ [row τ (Peierls.εII p τ T)]
        for s in [0.5, 1e-3, 1e-9, 0.0] do
          rows := rows ++ [row (0.3 * TauP / FT) (s * Peierls.εII p 0.0 T)]
        for s in [1.5, 1e3] do
          rows := rows ++ [row (0.3 * TauP / FT) (s * A / FE)]
    -- `NonLinearPeierlsCreep`: (n, q, o, TauP, A, E, apparatus)
    for (n, q, o, TauP, A, E, app) in [(2.0, 1.0, 0.5, 8.5e9, 0.57, 476e3, 1.0),
        (2.0, 1.0, 0.5, 8.5e9, 0.57, 476e3, 3.0), (2.0, 1.18, 1.0, 2.42e9, 4.4e-22, 86.3e3, 1.0),
        (3.1, 2.0, 0.8, 22e9, 1e-24, 0.0, 2.0), (0.0, 1.3, 1.0, 5.9e9, 1e6, 320e3, 2.0),
        (2.0, 1.0, 0.5, 8.5e9, 0.0, 476e3, 1.0)] do
      let (FT, FE) := correction app
      let p : Peierls.Params Float := { n, q, o, TauP, A, E, R, FT, FE }
      for T in [800.0, 1200.0, 1600.0] do
        for s in [0.0, 0.01, 0.1, 0.5, 0.9, 1.0, 1.5] do
          let τ := s * TauP / FT
          rows := rows ++ [[2.0, app, n, q, o, TauP, A, E, R, FT, FE,
            τ, 0.0, T, Peierls.nonlinearεII p τ T, 0.0]]
    return rows

def vbdCSV : String :=
  csv ["apparatus", "D0v", "Qv", "D0b", "Qb", "delta", "Vm", "R", "FT", "FE", "d", "tau", "eps",
      "T", "eps_of_tau", "tau_of_eps", "deps_dtau", "dtau_deps"] <| Id.run do
    let mut rows := []
    let π := 3.141592653589793
    -- (D0v, Qv, D0b, Qb, δ, Vm, apparatus); the last two sets have a single diffusion term
    for (D0v, Qv, D0b, Qb, δ, Vm, app) in [
        (9.1e-4, 59.4e3, 6.0e-4, 49.0e3, 9.04e-10, 1.97e-5, 1.0),
        (9.1e-4, 59.4e3, 6.0e-4, 49.0e3, 9.04e-10, 1.97e-5, 2.0),
        (9.1e-4, 59.4e3, 6.0e-4, 49.0e3, 9.04e-10, 1.97e-5, 3.0),
        (0.0, 59.4e3, 2.0e-3, 80.0e3, 5.0e-10, 4.0e-5, 1.0),
        (3.0e-3, 200.0e3, 0.0, 49.0e3, 0.0, 4.0e-5, 3.0)] do
      let (FT, FE) := correction app
      let a : VolumeBoundaryDiffusion.Params Float :=
        { D0v, Qv, D0b, Qb, δ, Vm, R, FT, FE }
      for d in [1e-5, 1e-3] do
        for (τ, ε, T, _, f) in creepInputs do
          if f == 1.0 then
            rows := rows ++ [[app, a.D0v, a.Qv, a.D0b, a.Qb, a.δ, a.Vm, R, FT, FE, d, τ, ε, T,
              VolumeBoundaryDiffusion.εII π a τ T d, VolumeBoundaryDiffusion.τII π a ε T d,
              VolumeBoundaryDiffusion.dεII_dτII π a T d,
              VolumeBoundaryDiffusion.dτII_dεII π a T d]]
    return rows

/-- `law = 1`: `LinearSoftening(minv, maxv, lo, hi)`; `law = 2`: `DecaySoftening(εref, n)`. `maxv` is the
call argument, which the last linear set takes different from the stored value `p2`. -/
def softeningCSV : String :=
  csv ["law", "p1", "p2", "p3", "p4", "x", "maxv", "value"] <| Id.run do
    let mut rows := []
    -- a ramp, a scaled ramp, a hardening ramp, a step at `lo = hi`, and a softened call argument
    for (minv, stored, lo, hi, maxv) in [(10.0, 30.0, 0.0, 1.0, 30.0),
        (0.5e6, 2.0e7, 0.2, 1.7, 2.0e7), (30.0, 10.0, 0.0, 1.0, 10.0), (10.0, 30.0, 0.5, 0.5, 30.0),
        (10.0, 30.0, 0.0, 1.0, 45.0)] do
      for x in [-1.0, 0.0, 0.1, 0.5, 0.9, 1.0, 1.5, 3.0] do
        rows := rows ++ [[1.0, minv, stored, lo, hi, x, maxv, Softening.linear minv lo hi x maxv]]
    for (εref, n) in [(1e-13, 0.1), (1e-15, 0.5), (1e-14, 1.0), (1e-14, 2.0), (1e-14, 0.0),
        (1e-14, -0.3)] do
      for x in [0.0, 1e-16, 1e-14, 1e-12, 1e-10] do
        rows := rows ++ [[2.0, εref, n, 0.0, 0.0, x, 3.0e7, Softening.decay εref n x 3.0e7]]
    return rows

def main (args : List String) : IO Unit := do
  let dir : System.FilePath := args.headD "."
  IO.FS.createDirAll dir
  for (name, body) in [("DislocationCreep.csv", dislocationCSV),
      ("DiffusionCreep.csv", diffusionCSV), ("TensorAlgebra2D.csv", tensor2DCSV),
      ("TensorAlgebra3D.csv", tensor3DCSV), ("DruckerPrager2D.csv", druckerPrager2DCSV),
      ("DruckerPrager3D.csv", druckerPrager3DCSV), ("MeltFraction.csv", meltCSV),
      ("Elasticity.csv", elasticityCSV),
      ("CompositeRheology.csv", compositeCSV),
      ("DislocationScaling.csv", dislocationScalingCSV),
      ("DiffusionScaling.csv", diffusionScalingCSV),
      ("GrainBoundarySliding.csv", gbsCSV), ("Peierls.csv", peierlsCSV),
      ("VolumeBoundaryDiffusion.csv", vbdCSV), ("Softening.csv", softeningCSV)] do
    IO.FS.writeFile (dir / name) body
