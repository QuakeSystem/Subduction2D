# On eejit (GPU) or locally (CPU, e.g. MacBook): detected from the eejit scratch path
const remote = isdir("/scratch/tectonics/bert/Subduction2D")
const isCUDA = remote
const ASYNC_FIGURES = true # draw figures in a background thread while the next step runs
# Velocity faces outside the rock (ϕ = 0) are held at V = 0 by the variational solver. When the
# chain moves up, such a face becomes active and starts the next solve at V = 0, next to rock moving
# at cm/yr: in η ≈ 1e24–1e25 surface cells that is ~1e12 Pa of stress. 85–100% of the start-of-step
# residual sat on/next to these newly active faces (v0.406–v0.408 dumps). true: start them at the
# velocity of the face below instead.
const FILL_NEW_FACES = true

if remote
    working_dir = "/scratch/tectonics/bert/Subduction2D"
else
    working_dir = "/Users/5723272/SD/Subduction2D"
end

@static if isCUDA
    using CUDA
end

using JustRelax, JustRelax.JustRelax2D, JustRelax.DataIO

const backend = @static if isCUDA
    JustRelax.CUDABackend # Options: CPUBackend, CUDABackend, AMDGPUBackend
else
    JustRelax.CPUBackend # Options: CPUBackend, CUDABackend, AMDGPUBackend
end

using ParallelStencil, ParallelStencil.FiniteDifferences2D

@static if isCUDA
    @init_parallel_stencil(CUDA, Float64, 2)
else
    @init_parallel_stencil(Threads, Float64, 2)
end

using JustPIC
const backend_JP = @static if isCUDA
    CUDA.CUDABackend # Options: JustPIC.CPU, CUDA.CUDABackend, AMDGPU.ROCBackend
else
    JustPIC.CPU # Options: JustPIC.CPU, CUDA.CUDABackend, AMDGPU.ROCBackend
end
# GPU-safe copy for CellArrays (works around JustPIC 0.7.14 resample! scalar indexing)
Base.copy(x::JustPIC.CellArrays.CellArray) = typeof(x)(copy(x.data), size(x))

# Load script dependencies
using GeoParams, CairoMakie, LinearAlgebra, HDF5, PoissonGrids
using JLD2: jldsave # v0.451: snapshot_GMG.jld2
include(joinpath(working_dir, "LocalModules/visualisation.jl"))
include(joinpath(working_dir, "LocalModules/VelocityBoxes.jl"))
include(joinpath(working_dir, "LocalModules/HelperFunctions.jl"))
include(joinpath(working_dir, "LocalModules/NonuniformGrid.jl"))

# Load file with all the rheology configurations
setup_file = "Subduction2D_setup.jl"
rheology_file = "Subduction2D_rheology.jl"
include(setup_file)
include(rheology_file)

# Velocity box application kernels -- needs @init_parallel_stencil (above)
# to have already run, and needs VelBox2D (from VelocityBoxes.jl, above).
include(joinpath(working_dir,"LocalModules/VelocityBoxKernels.jl"))

## SET OF HELPER FUNCTIONS PARTICULAR FOR THIS SCRIPT --------------------------------

# Give velocity faces that just became active (ϕ was 0, now > 0) the velocity of the face below.
# Index maps (2D staggered): Vy[i + 1, j] <-> ϕ.Vy[i, j]   and   Vx[i, j + 1] <-> ϕ.Vx[i, j].
# Repeated `npass` times so a stack of new faces fills upward from the rock.
function fill_new_faces!(V, ϕ, ϕVx_prev, ϕVy_prev; npass = 3)
    FILL_NEW_FACES || return 0
    Vx, Vy = V.Vx, V.Vy
    newVy = @views (ϕVy_prev[:, 2:end] .== 0) .& (ϕ.Vy[:, 2:end] .> 0)
    newVx = @views (ϕVx_prev[:, 2:end] .== 0) .& (ϕ.Vx[:, 2:end] .> 0)
    for _ in 1:npass
        @views Vy[2:(end - 1), 2:end] .= ifelse.(newVy, copy(Vy[2:(end - 1), 1:(end - 1)]), Vy[2:(end - 1), 2:end])
        @views Vx[:, 3:(end - 1)] .= ifelse.(newVx, copy(Vx[:, 2:(end - 2)]), Vx[:, 3:(end - 1)])
    end
    return sum(newVy) + sum(newVx)
end

import ParallelStencil.INDICES
const idx_k = INDICES[2]
macro all_k(A)
    return esc(:($A[$idx_k]))
end

function copyinn_x!(A, B)
    @parallel function f_x(A, B)
        @all(A) = @inn_x(B)
        return nothing
    end

    return @parallel f_x(A, B)
end

# Initial pressure profile - not accurate
@parallel function init_P!(P, ρg, z)
    @all(P) = abs(@all(ρg) * @all_k(z)) * <(@all_k(z), 0.0)
    return nothing
end

## INSTANTANEOUS ("NEWBORN") VARIANT (v0.451) ----------------------------------------
# Same as Subduction2D_cycle.jl (v0.450) except the starting state. From the geodynamic checkpoint
# it keeps only: the composition, reduced to one dominant phase per grid vertex (written as a
# GeophysicalModelGenerator CartData: vtk/snapshot_GMG.vtk + snapshot_GMG.jld2) and put back on
# the markers with init_phases!, as a fresh GMG setup would; the temperature (grid and markers);
# the topography (marker chain); and the clock (t, it). Everything else starts as a newly built
# model: stress zero on grid and markers, lithostatic pressure, zero velocity, viscosity computed
# from scratch, no accumulated plastic strain.

## EARTHQUAKE-CYCLE SETTINGS AND HELPERS (v0.438) -----------------------------------
# Prescribed lock/unlock cycles on the megathrust, restarted from a geodynamic checkpoint
# (launch: bash new_run.sh -d Subduction2D_cycle.jl -r <run>/checkpoint/snapshot_4.0Myr -v v0.438_...).
# v0.448: markers within ±3 cells of the basalt/gabbro contact become phase 11 (v0.449: from the trench
# down to 40 km below it); phase 11 is visco-elastic-plastic (phase 4's Drucker-Prager) and its viscosity
# alternates between locked and unlocked. Everywhere else plasticity is suppressed with C = 200 MPa (SZU2019's cycle-phase cohesion).
const YR = 3600 * 24 * 365.25
const CYCLE = (;
    dt           = 5.0 * YR,         # fixed step = SZU2019 seismic-cycle phase (mode.t3c maxtmstep 5 yr)
    n_locked     = 62,               # v0.441: 62 × 5 yr locked + 1 unlocked = 315 yr ≈ half the median SZU simplified recurrence (625 yr)
    n_unlocked   = 1,                # then one 5-yr step unlocked
    n_cycles     = 4,
    η_locked     = 1.0e23,           # Pa s. Maxwell time η/G = 1e23/2.5e10 s ≈ 127 kyr ≫ 200 yr → stays locked (1e20 would relax in ~127 yr)
    η_unlocked   = 1.0e17,           # Pa s. Z = GΔt/(GΔt + η) = 3.9e18/(3.9e18 + 1e17) = 0.976 → ~all stress released in one step
    # v0.440: locked zone by depth below the trench + limited thickness (v0.438 used T 150–350 °C,
    # which gave z −30…−68 km and a 10–14 km thick bulge of interface material at z −30…−38 km)
    z_trench     = -14.6e3,          # m: solid surface at the trench in v0.437 snapshot_4.0Myr (vtk_004010, x ≈ 845 km)
    depth_lock   = (0.0, 40.0e3),    # m below the trench: v0.449 locked zone from the trench (contact depth ≥ z_trench) to z_trench − 40 km (v0.440–448: from z_trench − 10 km)
    n_cells_lock = 3,                # v0.448: lock 3 grid cells above + 3 below the phase-4/phase-5 (basalt/gabbro) contact, per grid column
                                     # (v0.443–447: −1…+5 km normal to a quadratic fit of the gabbro top)
    keep_phases  = (2,),             # v0.448: every phase in the band except air becomes phase 11 (gabbro below the contact included; v0.443–447 kept (2, 5))
    x_lock_min   = 850.0e3,          # m: relabel only landward of this x (keeps the incoming plate's crust out)
    gabbro_phase = 5,                # Oceanic_Crust_(Gabbro) (SZU rock 8): its top = slab-side base of the interface layer
    from_phase   = 4,                # Hydrated_fractured_top_oceanic_crust_Thrust_Interface (SZU rock 7)
    lock_phase   = 11,
    C_unlocked   = 6.0e6,            # Pa: v0.450 phase-11 cohesion on the unlocked step = phase 4's (SZU rock 7); μ stays phase 4's 0.025
    C_offfault   = 200.0e6,          # Pa: SZU2019 coh_strongofffault (loadevps_omp.c:1548), set at the start of SZU's cycle phase (i2evps_omp.c:121/136)
    offfault_phases = (1, 3, 4, 5, 6, 7, 8, 9, 10), # v0.449: every phase except air (2) and the locked zone (11) gets C_offfault, in both rheologies, so nothing but phase 11 yields;
                                     # incl. the interface (4) outside the locked zone, weak zone (3) and mantle (1). v0.438–448: (5,…,10) = SZU's list 3,4,5,6,8,9,13,17,18
    viscosity_cutoff = (1.0e17, 1.0e25), # lower bound 1e18 → 1e17 so η_unlocked is not clipped (SZU's floor is 1e17)
    checkpoint_every_cycles = 1,
    n_boost      = 5,                # v0.446: unlocked step + 4 after it get total_iterMax 1e6 (ϵ unchanged)
)

# same Drucker-Prager, other cohesion
with_cohesion(dp::DruckerPrager_regularised, C) =
    DruckerPrager_regularised(; C = C, ϕ = dp.ϕ.val, Ψ = dp.Ψ.val, η_vp = dp.η_vp.val)
with_cohesion(el, C) = el

# rebuild a phase with the cohesion of its plastic element replaced (all other properties kept)
function strengthen(m, C)
    els = map(e -> with_cohesion(e, C), m.CompositeRheology[1].elements)
    return SetMaterialParams(; Name = unsafe_string(m.Name), Phase = m.Phase,
        Density = m.Density[1], HeatCapacity = m.HeatCapacity[1], Conductivity = m.Conductivity[1],
        RadioactiveHeat = m.RadioactiveHeat[1], CompositeRheology = CompositeRheology(els))
end

# phase 11: interface material (phase 4) thermal/density properties, its elasticity, a linear
# viscosity η, no creep law, and phase 4's Drucker-Prager with cohesion C (v0.450: C_offfault while
# locked, phase 4's own 6 MPa (μ 0.025) on the unlocked step; v0.449: 6 MPa always; v0.438–448: no plasticity)
function megathrust_phase(m4, η, C)
    els = m4.CompositeRheology[1].elements
    el = els[findfirst(e -> e isa ConstantElasticity, els)]
    dp = with_cohesion(els[findfirst(e -> e isa DruckerPrager_regularised, els)], C)
    return SetMaterialParams(; Name = "Megathrust_locked_zone", Phase = CYCLE.lock_phase,
        Density = m4.Density[1], HeatCapacity = m4.HeatCapacity[1], Conductivity = m4.Conductivity[1],
        RadioactiveHeat = m4.RadioactiveHeat[1], CompositeRheology = CompositeRheology((el, LinearViscous(; η = η), dp)))
end

# geodynamic rheology (Subduction2D_rheology.jl) + strong off-fault phases + phase 11 with viscosity η
function init_rheologies_cycle(η, C_lock)
    base = init_rheologies()
    phases = ntuple(i -> i in CYCLE.offfault_phases ? strengthen(base[i], CYCLE.C_offfault) : base[i], length(base))
    rheo = (phases..., megathrust_phase(base[CYCLE.from_phase], η, C_lock))
    length(rheo) == CYCLE.lock_phase || error("cycle rheology has $(length(rheo)) phases, expected $(CYCLE.lock_phase)")
    return rheo
end

# relabel markers around the megathrust (once, at the restart), on the CPU. v0.448, per grid column
# landward of x_lock_min:
#   1. count markers per cell; scanning down from z_trench − depth_lock[1] + 3 km, the contact is the
#      top of the first cell with a gabbro (phase 5) majority that has phase-4 markers (≥ 25 % of a
#      cell) in one of the 3 cells above it; columns whose contact lies outside
#      z_trench − depth_lock[2] … z_trench − depth_lock[1] are left alone
#   2. every marker (except CYCLE.keep_phases) in the n_cells_lock cells above and n_cells_lock cells
#      below the contact becomes CYCLE.lock_phase
function relabel_megathrust!(pPhases, pT, particles, xvi)
    px, pz = particles.coords
    X, Z, P = Array(px.data), Array(pz.data), Array(pPhases.data)
    A = Array(particles.index.data)
    xv, zv = Array(xvi[1]), Array(xvi[2])
    nxc, nzc = length(xv) - 1, length(zv) - 1
    ztop = CYCLE.z_trench - CYCLE.depth_lock[1]
    zbot = CYCLE.z_trench - CYCLE.depth_lock[2]
    cellof(x, z) = (clamp(searchsortedlast(xv, x), 1, nxc), clamp(searchsortedlast(zv, z), 1, nzc))
    # marker counts per cell (all, phase 4, phase 5)
    ctot = zeros(Int, nxc, nzc); c4 = zeros(Int, nxc, nzc); c5 = zeros(Int, nxc, nzc)
    for i in eachindex(X)
        A[i] || continue
        j, k = cellof(X[i], Z[i])
        ctot[j, k] += 1
        P[i] == CYCLE.from_phase && (c4[j, k] += 1)
        P[i] == CYCLE.gabbro_phase && (c5[j, k] += 1)
    end
    nc = CYCLE.n_cells_lock
    kscan_top = clamp(searchsortedlast(zv, ztop + 3.0e3), 1, nzc)
    kscan_bot = clamp(searchsortedlast(zv, zbot - 3.0e3), 1, nzc)
    kc = zeros(Int, nxc)                                # contact = top edge of cell kc[j] (0: column not locked)
    for j in 1:nxc
        0.5 * (xv[j] + xv[j + 1]) >= CYCLE.x_lock_min || continue
        for k in kscan_top:-1:kscan_bot
            ctot[j, k] > 0 && 2c5[j, k] >= ctot[j, k] || continue
            above = min(k + 3, nzc)
            any(4c4[j, kk] >= ctot[j, kk] > 0 for kk in k+1:above) || continue
            zbot <= zv[k + 1] <= ztop && (kc[j] = k)
            break
        end
    end
    cols = findall(>(0), kc)
    isempty(cols) && error("megathrust relabel: no phase-4/phase-5 contact found in z $(zbot/1e3)…$(ztop/1e3) km landward of x $(CYCLE.x_lock_min/1e3) km")
    zc = [zv[kc[j] + 1] for j in cols]
    jumps = [abs(zc[m + 1] - zc[m]) for m in 1:length(cols)-1 if cols[m + 1] == cols[m] + 1]
    gaps = count(m -> cols[m + 1] != cols[m] + 1, 1:length(cols)-1)
    println("megathrust relabel: contact found in $(length(cols)) columns, x $(round(xv[cols[1]]/1e3; digits = 1))…$(round(xv[cols[end] + 1]/1e3; digits = 1)) km, ",
        "z $(round(minimum(zc)/1e3; digits = 1))…$(round(maximum(zc)/1e3; digits = 1)) km; max jump between neighbour columns $(isempty(jumps) ? 0 : round(maximum(jumps)/1e3; digits = 2)) km; $gaps gap(s)")
    println("megathrust relabel: contact (x km, z km) every 10th column: ",
        join(["($(round(0.5*(xv[j]+xv[j+1])/1e3; digits = 1)), $(round(zv[kc[j]+1]/1e3; digits = 2)))" for j in cols[1:10:end]], " "))
    n = 0; from = Dict{Int,Int}()
    for i in eachindex(X)
        (A[i] && !(P[i] in CYCLE.keep_phases)) || continue
        j, k = cellof(X[i], Z[i])
        kc[j] > 0 && kc[j] - nc + 1 <= k <= kc[j] + nc || continue
        from[Int(P[i])] = get(from, Int(P[i]), 0) + 1
        P[i] = CYCLE.lock_phase; n += 1
    end
    copyto!(pPhases.data, P)
    println("megathrust relabel: $n markers → phase $(CYCLE.lock_phase) (from phase => count: $(sort(collect(from)))), ",
        "$nc cells above + $nc below the contact ($(round(nc * (zv[kc[cols[1]] + 1] - zv[kc[cols[1]]]) / 1e3; digits = 2)) km each side at the local spacing)")
    n == 0 && error("megathrust relabel selected no markers")
    return n
end

## END OF HELPER FUNCTION ------------------------------------------------------------

## BEGIN OF MAIN SCRIPT --------------------------------------------------------------
function main(
    li,
    origin,
    phases_GMG,
    T_GMG,
    igg;
    vertices = nothing,
    nx = 16,
    ny = 16,
    ref_grid = 0,
    version = nothing,
    checkpoint_every = CYCLE.checkpoint_every_cycles * (CYCLE.n_locked + CYCLE.n_unlocked), # rolling checkpoint (overwritten; to continue a stopped run)
    restart_from = nothing,   # v0.438: required, the geodynamic checkpoint the cycles start from
)
    # v0.438: cycles always start from a geodynamic checkpoint (its stokes, thermal and particles
    # replace the initial state below)
    isnothing(restart_from) && error("Subduction2D_cycle.jl needs a checkpoint: launch with new_run.sh -r <checkpoint folder>")
    restart = true
    checkp = load_restart(restart_from; nx, ny, ref_grid)
    checkp.it >= 4 || error("cycle restart needs a checkpoint past step 4 (full rheology)")

    # Physical domain ------------------------------------
    ni = nx, ny            # number of cells
    di = @. li / ni        # grid step in x- and -y
    grid0 = Geometry(ni, li; origin = origin)
    di_min = @. li / ni       # grid steps
    # non-uniform grid with refinement
    grid = Geometry(
        PTArray(backend),
        vertices...
        )
    di_min = min(
        min(minimum.(grid.di.center)...),
        min(minimum.(grid.di.vertex)...),
    )
    (; xci, xvi) = grid # nodes at the center and vertices of the cells
    # ----------------------------------------------------
    # visualisation subroutine
    # v0.438: vtk/pictures are written by the cycle schedule in the time loop (write_output), not by vtk_every
    vis = prepare_visualisation(ni, do_vtk=true, pictures = true,  pvd_name = "Subduction2D", data_folder = "Subduction2D_SZU2019/data", JRversion = "Subduction2D_JRv0.8.2_QS", version=version, save_particle_points = false, vtk_every = 1,  particle_vtk_every = 1, picture_every = 1, keep_pvd = false)

    let
        dx, dz = Array(grid.di.vertex[1]), Array(grid.di.vertex[2])
        ar = [dx[i] / dz[j] for i in eachindex(dx), j in eachindex(dz)]
        println("max cell aspect ratio dx/dz = ", maximum(ar), " at ", Tuple(argmax(ar)))
    end
    # Physical properties using GeoParams ----------------
    # v0.438: two rheology tuples that differ only in phase 11's viscosity (same types, so swapping
    # them per step costs nothing; the solver rebuilds its coefficients every call)
    rheology_locked   = init_rheologies_cycle(CYCLE.η_locked, CYCLE.C_offfault)   # v0.450: locked zone at 200 MPa between earthquakes
    rheology_unlocked = init_rheologies_cycle(CYCLE.η_unlocked, CYCLE.C_unlocked) # normal interface plasticity on the unlocked step
    typeof(rheology_locked) == typeof(rheology_unlocked) || @warn "locked/unlocked rheology types differ (recompilation each swap)"
    rheology = rheology_locked
    dt = CYCLE.dt       # v0.438: fixed 5 yr (the checkpoint's 1 kyr is not used)
    dt_max = CYCLE.dt
    # ----------------------------------------------------

    # Initialize particles -------------------------------
    nxcell = 40
    max_xcell = 60
    min_xcell = 20
    # JustPIC's `init_particles` expects host coordinate vectors (its parameter is
    # named `xi_vel_cpu`) and uploads to the backend itself. With the refined grid,
    # `grid.xi_vel` already lives on the GPU, so hand it CPU copies to avoid scalar
    # indexing in `add_periodic_ghost_nodes`.
    particles = init_particles(
        backend_JP, nxcell, max_xcell, min_xcell,
        map(t -> Array.(t), grid.xi_vel)...;
        periodic = (false, false)
    )
    subgrid_arrays = SubgridDiffusionCellArrays(particles; loc = :center)
    # grid_vxi = velocity_grids(xci, xvi, di)
    # material phase & temperature
    pPhases, pT = init_cell_arrays(particles, Val(2))

    # particle fields for the stress rotation
    pτ = StressParticles(particles)
    particle_args = (pT, pPhases, unwrap(pτ)...)
    particle_args_reduced = (pT, unwrap(pτ)...)

    # Assign particles phases anomaly
    phases_device = PTArray(backend)(phases_GMG)
    phase_ratios = phase_ratios = PhaseRatios(backend_JP, length(rheology), ni)
    init_phases!(pPhases, phases_device, particles, xvi)
    # ### == Markerchain
    initial_elevation = -8.0e3
    n_chain = round(Int, nx+1)  # or whatever resolution you want for the interface
    chain = init_markerchain(backend_JP, nxcell, min_xcell, max_xcell, PTArray(backend)(xvi[1]), initial_elevation)

    # # chain = init_markerchain(backend_JP, nxcell, min_xcell, max_xcell, xvi[1], initial_elevation)
    air_phase = 2
    topo_y_vec = topo_y.(xvi[1] ./ 1.0e3) .* 1.0e3
    fill_chain_from_vertices!(chain, PTArray(backend)(topo_y_vec))
    @show extrema(Array(chain.h_vertices))
    @show size(Array(chain.h_vertices))
    @show extrema(topo_y_vec)
    # update_phases_given_markerchain!(pPhases, chain, particles, origin, grid.di, air_phase)
    # # end

    # Restart: replace the initial particles, particle fields (T, phase, stress) and marker chain
    if restart
        restore_particles!(particles, particle_args, chain, checkp.pdata)
        @show extrema(Array(chain.h_vertices))
    end
    # v0.451: composition of the checkpoint → dominant phase per vertex → GMG CartData → markers
    let
        update_phase_ratios!(phase_ratios, particles, pPhases)
        pv_raw = Array(phase_ratios.vertex.data)
        pv = reshape(permutedims(pv_raw, (1, 3, 2)), :, size(pv_raw, 2))
        phases_snap = reshape([argmax(@view pv[c, :]) for c in axes(pv, 1)], size(phase_ratios.vertex))
        size(phases_snap) == size(phases_GMG) || error("snapshot phases $(size(phases_snap)) vs GMG grid $(size(phases_GMG))")
        Tv = Array(checkp.thermal.T)
        size(Tv, 1) == size(phases_snap, 1) + 2 && (Tv = Tv[2:end-1, :])   # drop x ghost columns
        xkm, zkm = Array(xvi[1]) ./ 1.0e3, Array(xvi[2]) ./ 1.0e3
        G = CartData(xyz_grid(xkm, 0, zkm))
        G = addfield(G, (; Phases = reshape(phases_snap, length(xkm), 1, length(zkm))))
        if size(Tv) == size(phases_snap)
            G = addfield(G, (; Temp = reshape(Tv .- 273.0, length(xkm), 1, length(zkm))))
        else
            @warn "thermal.T is $(size(Tv)), not vertex-sized $(size(phases_snap)): Temp left out of snapshot_GMG (T itself is still copied)"
        end
        write_paraview(G, joinpath(vis.vtk_dir, "snapshot_GMG"))
        jldsave(joinpath(vis.vtk_dir, "snapshot_GMG.jld2"); x_km = xkm, z_km = zkm, Phases = phases_snap,
            T_K = Tv, topo_m = Array(chain.h_vertices), t = checkp.t, it = checkp.it, source = string(restart_from))
        println("instantaneous start: vertex phases from the checkpoint (counts $(sort([p => count(==(p), phases_snap) for p in unique(phases_snap)]))) → markers; snapshot_GMG written")
        init_phases!(pPhases, PTArray(backend)(phases_snap), particles, xvi)
        foreach(a -> fill!(a.data, 0.0), unwrap(pτ))  # no stored stress on the markers
    end
    relabel_megathrust!(pPhases, pT, particles, xvi) # v0.448: ±3 cells around the basalt/gabbro contact → phase 11
    update_phase_ratios!(phase_ratios, particles, pPhases)
    # ----------------------------------------------------
    ϕ = RockRatio(backend, ni)
    # update_rock_ratio!(ϕ, phase_ratios, air_phase)
    compute_rock_fraction!(ϕ, chain, xvi, grid.di.vertex)

    # STOKES ---------------------------------------------
    # Allocate arrays needed for every Stokes problem
    stokes = StokesArrays(backend, ni) # v0.451: fresh (zero stress, velocity, plastic strain)
    # previous-step rock fractions on the velocity faces, for fill_new_faces!
    ϕVx_prev, ϕVy_prev = similar(ϕ.Vx), similar(ϕ.Vy)
    size(stokes.V.Vy) == size(ϕ.Vy) .+ (2, 0) && size(stokes.V.Vx) == size(ϕ.Vx) .+ (0, 2) ||
        error("fill_new_faces!: unexpected sizes V $(size(stokes.V.Vx)), $(size(stokes.V.Vy)) vs ϕ $(size(ϕ.Vx)), $(size(ϕ.Vy))")
    # ----------------------------------------------------

    # TEMPERATURE PROFILE --------------------------------
    Ttop = 0 + 273
    # Bottom T: SZU2019 background geotherm (init.t3c INITIAL_GEOTHERM: 1600 K at the model top,
    # 2000 K at 800 km, i.e. 0.5 K/km) at the model bottom: 1800 K for 400 km. Was maximum(T_GMG),
    # which gave the same 1800 K only because the initial field happens to peak at the bottom.
    # (SZU's own 200 km box uses "remote fixed" T_bot = 2 + 0.999·T_above: nearly insulating,
    # relaxing towards 2000 K; not reproduced here.)
    Tbot = 1600.0 + 0.5 * li[2] / 1.0e3
    isapprox(Tbot, maximum(T_GMG[:, 1]); rtol = 1.0e-3) ||
        @warn "Tbot = $Tbot K differs from the initial bottom row (max $(maximum(T_GMG[:, 1])) K)"
    if restart
        thermal = PTArray(backend, checkp.thermal)
    else
        thermal = ThermalArrays(backend, ni)
        vertex2center!(thermal.T, PTArray(backend)(T_GMG); ghost_x = true, ghost_y = true)
    end

    thermal_bc = TemperatureBoundaryConditions(;
        # no_flux = (left = true, right = true, top = true, bot = true),
        no_flux = (left = true, right = true, top = false, bot = false),
        constant_value = (left = false, right = false, top = Ttop, bot = Tbot),
        # constant_value = (left = false, right = false, top = false, bot = false),
    )
    thermal_bcs!(thermal, thermal_bc)
    # ----------------------------------------------------

    # Buoyancy forces
    ρg = ntuple(_ -> @zeros(ni...), Val(2))
    compute_ρg!(ρg[2], phase_ratios, rheology, (T = thermal.T, P = stokes.P))
    # Lithostatic pressure: integrate ρg down each column into the cell-centered P.
    # `compute_lithostatic_pressure!` adds the -w/2 half-cell correction and tolerates
    # a scalar or a per-cell dz vector, so it works for both grid modes. A single
    # non-finite ρg cell no longer smears a NaN over the whole column the way the old
    # hand-rolled `reverse(cumsum(reverse(...)))` did.
    # (a restart keeps the checkpointed pressure and viscosity)
    if ref_grid == 0 # v0.451: always lithostatic
        compute_lithostatic_pressure!(stokes.P, ρg[2], di_min[2], igg)
    else
        # Non-uniform vertical spacing: pass the per-cell heights (length ny).
        compute_lithostatic_pressure!(stokes.P, ρg[2], grid.di.vertex[2], igg)
    end

    # Rheology
    args0 = (T = thermal.T, P = stokes.P, dt = Inf)
    viscosity_cutoff = CYCLE.viscosity_cutoff # v0.438: (1e17, 1e25), was (1e18, 1e25)
    begin # v0.451: always computed from scratch
        compute_viscosity!(stokes, phase_ratios, args0, rheology, viscosity_cutoff)
        center2vertex!(stokes.viscosity.ηv, stokes.viscosity.η)
    end
    # ----------------------------------------------------

    # PT coefficients for thermal diffusion
    pt_thermal = PTThermalCoeffs(
        backend, rheology, phase_ratios, args0, dt, ni, minimum.(grid.di.vertex), li; ϵ = 1.0e-12, CFL = 0.7 / √2
    )

    # Boundary conditions (includes the internal velocity-box dirichlet region -- see VelocityBoxKernels.jl)
    flow_bcs = velocity_box_flow_bcs(
        stokes, grid, vel_boxes_2D;
        free_slip = (left = true, right = true, top = true, bot = true),
        free_surface = false,
    )
    flow_bcs!(stokes, flow_bcs) # apply boundary conditions
    update_halo!(@velocity(stokes)...)

    # visualization prep moved to LocalModules/visualisation.jl
    restart || centroid2particle!(pT, thermal.T, particles) # a restart keeps the particle temperatures

    # variational DYREL: ϕ (rock ratio from the marker chain) eliminates air rows
    # ϵ = 1e-2: solve_VariationalDYREL! measures an ABSOLUTE scale-normalised residual
    # (|R|/Pspan·lx), whereas solve_DYREL! measured the residual RELATIVE to the start of each
    # step. 1e-2 is roughly where the old solve_DYREL! runs ended (≈100–170 Pa/m), not stricter.
    dyrel = DYREL(backend, stokes, rheology, phase_ratios, ϕ, grid.di, dt; ϵ = 1.0e-2)

    dt₀ = similar(thermal.T)

    # Time loop
    t, it = restart ? (checkp.t, checkp.it) : (0.0, 0)
    checkp = nothing # free the host copy of the checkpoint (particles alone are ~1 GB)

    # per-step surface output in the SZU2019 marker-track layout
    surface_io = open_surface_track(joinpath(vis.vtk_dir, "surface_track.txt"); append = restart)
    # For asynchronous figure making
    fig_task = nothing
    # v0.438: cycle clock in steps (dt is fixed): steps 0 … n_locked-1 of each cycle locked, then n_unlocked unlocked
    it0, t0 = it, t
    n_per_cycle = CYCLE.n_locked + CYCLE.n_unlocked
    n_steps = CYCLE.n_cycles * n_per_cycle
    cycle_log = open(joinpath(vis.vtk_dir, "cycle_log.txt"), "w")
    println(cycle_log, "# it  t[yr since start]  cycle  step_in_cycle  locked(1/0)  dt[yr]  t_model[Myr]")
    println("cycles: start at step $it0, t = $(t0 / SECONDS_PER_MYR) Myr; $(CYCLE.n_cycles) cycles × ($(CYCLE.n_locked) locked + $(CYCLE.n_unlocked) unlocked) × $(CYCLE.dt / YR) yr")
    while it < it0 + n_steps
        k = mod(it - it0, n_per_cycle)          # step within the cycle, before this step
        locked = k < CYCLE.n_locked
        rheology = locked ? rheology_locked : rheology_unlocked
        # v0.446: 10× iteration budget on the unlocked step and the n_boost - 1 steps after it
        # (v0.444: these steps hit total_iterMax 1e5 at err 0.01–0.2 without reaching ϵ = 1e-2)
        boost = !locked || (k < CYCLE.n_boost - 1 && it - it0 >= n_per_cycle)
        println("cycle $(div(it - it0, n_per_cycle) + 1), step $(k + 1)/$n_per_cycle: ", locked ? "LOCKED" : "UNLOCKED", boost ? " (total_iterMax ×10)" : "")


        # Rebuild flow_bcs' internal velocity-box dirichlet region so it picks up any
        # change to vel_boxes_2D; solve_VariationalDYREL! itself re-asserts the prescribed
        # value every DR iteration.
        flow_bcs = velocity_box_flow_bcs(
            stokes, grid, vel_boxes_2D;
            free_slip = (left = true, right = true, top = true, bot = true),
            free_surface = false,
        )
        update_halo!(@velocity(stokes)...)

        # Stokes solver ----------------
        args = (; T = thermal.T, P = stokes.P, dt = Inf)
        # nout, rel_drop, viscosity_relaxation and the iteration limits from the v0.415 sweep:
        # nout 5 was the only robust setting, and rel_drop 1e-1 halves the cost there.
        solver_kwargs = (;
            air_phase = air_phase,
            verbose_PH = true,
            verbose_DR = false,
            iterMax = 1.0e4,               # inner (DR) iterations per outer pass
            rel_drop = 1.0e-1,             # inner-solve residual drop per outer pass
            nout = 100,                      # residual check / pseudo-time-step refresh interval
            anderson_PH = 3,               # Anderson on P (v0.418–v0.421 sweeps: 0–4 unconverged steps per run vs 16–18 without)
            λ_relaxation_PH = 0.5,
            λ_relaxation_DR = 0.5,
            total_iterMax = boost ? 1.0e6 : 1.0e5, # all iterations per time step (v0.446: ×10 around the unlock)
            viscosity_relaxation = 1.0e-2,
            viscosity_cutoff = viscosity_cutoff,
            free_surface = true,
        )

        t_stokes = @elapsed begin
            out = solve_VariationalDYREL!(
                stokes,
                ρg,
                dyrel,
                flow_bcs,
                phase_ratios,
                ϕ,
                rheology,
                args,
                grid,
                dt,
                igg;
                kwargs = solver_kwargs,
            )
        end

        println("Stokes solver time             ")
        println("   Total time:      $t_stokes s")
        # println("   Time/iteration:  $(t_stokes / out.iter) s")
        # show the solver log now, so a blown-up Stokes solve is visible before the thermal solve
        flush(stdout); flush(stderr)

        # rotate stresses
        rotate_stress!(pτ, stokes, particles, dt)
        # time step: v0.438 keeps dt fixed at CYCLE.dt (the lock schedule counts steps); the CFL
        # step is only checked
        dt_plot = dt
        dt_cfl = compute_dt(stokes, di_min, Inf)
        println("dt yr = ", dt / YR, "  (CFL limit ", dt_cfl / YR, " yr)")
        # A CFL step below 1 yr means the Stokes solve produced runaway velocities (blown-up solve);
        # stop here instead of spending minutes in the thermal solver on garbage fields.
        dt_min = 1.0 * YR
        if !(isfinite(dt_cfl) && dt_cfl ≥ dt_min)
            flush(stdout)
            error("Stokes solve blew up at step $(it + 1): CFL dt = $(dt_cfl / YR) yr < 1 yr")
        end
        dt_cfl < dt && @warn "CFL limit $(dt_cfl / YR) yr is below the fixed cycle dt $(dt / YR) yr (step $(it + 1)); advection may be inaccurate"

        # surface h(t) with the strain rate, velocity and dt that move it this step (chain is advected below)
        write_surface_track!(surface_io, t, dt, chain, stokes, phase_ratios, grid, air_phase)
        rem(it, 25) == 0 && flush(surface_io)

        # compute strain rate 2nd invartian - for plotting
        tensor_invariant!(stokes.τ)
        tensor_invariant!(stokes.ε)
        tensor_invariant!(stokes.ε_pl)
        # ------------------------------

        # Thermal solver ---------------
        heatdiffusion_PT!(
            thermal,
            pt_thermal,
            thermal_bc,
            rheology,
            args,
            dt,
            grid;
            kwargs = (
                igg = igg,
                phase = phase_ratios,
                stokes = stokes, # v0.431: adiabatic heating on, α T DP/Dt with DP/Dt = (P - P0)/dt + u·∇P (SZU2019 mode.t3c adiabyn = 1)
                iterMax = 1.0e5,
                nout = 1.0e2,
                verbose = false,
            )
        )
        thermal.T .= clamp.(thermal.T, Ttop - 50.0, Tbot + 50.0)


        subgrid_characteristic_time!(
            subgrid_arrays, particles, dt₀, phase_ratios, rheology, thermal, stokes
        )
        # Populate the ghost cells before interpolating to particles.
        @views dt₀[1, :] .= dt₀[2, :]
        @views dt₀[end, :] .= dt₀[end - 1, :]
        @views dt₀[:, 1] .= dt₀[:, 2]
        @views dt₀[:, end] .= dt₀[:, end - 1]
        centroid2particle!(subgrid_arrays.dt₀, dt₀, particles)
        subgrid_diffusion_centroid!(
            pT, thermal.T, thermal.ΔT, subgrid_arrays, particles, dt
        )
        pT.data   .= clamp.(pT.data, Ttop - 50.0, Tbot + 50.0)

        # ------------------------------
        # Advection --------------------
        # advect particles in space
        advection_MQS!(particles, RungeKutta2(), @velocity(stokes), dt)
        # advect particles in memory
        move_particles!(particles, particle_args)
        # Inject phase labels first, then initialize every newly injected particle field
        # through the regular centroid/vertex interpolation paths.
        inject_particles_phase!(
            particles,
            pPhases,
            (pT, pτ.τ_normal[1], pτ.τ_normal[2], pτ.τ_shear[1], pτ.ω[1]),
            (thermal.T, stokes.τ.xx, stokes.τ.yy, stokes.τ.xy, stokes.ω.xy),
        )

        # # advect marker chain
        # semi-Lagrangian update with slope limiter: stops the chain forming a near-vertical
        # cliff at the plate boundary (x ≈ 854 km). JustPIC defaults: max_slope_angle = 45°, conserve_mean = true
        semilagrangian_advection_markerchain!(
            chain, RungeKutta2(), @velocity(stokes), grid.xi_vel, xvi, dt
        )
        # advect_markerchain!(chain, RungeKutta2(), @velocity(stokes), grid.xi_vel, dt)
        update_phases_given_markerchain!(pPhases, chain, particles, origin, di, air_phase)
        update_phase_ratios!(phase_ratios, particles, pPhases) # always needed after advection/injection
        # ϕ must come from the marker chain (not phase ratios) for the variational solver
        copyto!(ϕVx_prev, ϕ.Vx); copyto!(ϕVy_prev, ϕ.Vy)   # previous-step fractions: keep BEFORE compute_rock_fraction!
        compute_rock_fraction!(ϕ, chain, xvi, grid.di.vertex)
        n_new = fill_new_faces!(stokes.V, ϕ, ϕVx_prev, ϕVy_prev)
        println("newly active velocity faces filled from below: ", n_new)
        # normally tens to a few hundred per step; ~all active faces means ϕ*_prev was not updated
        n_new > 0.05 * (length(ϕ.Vx) + length(ϕ.Vy)) && @warn "fill_new_faces!: $n_new faces flagged as new — is ϕVx_prev/ϕVy_prev being updated?"
        #     @show extrema(Array(chain.h_vertices))
        #     @show extrema(Array(xvi[1]))
        #     @show Array(chain.h_vertices)
        # end

        # Get flat views of the raw data
        phases_flat = pPhases.data[:]   # all particle phase values
        temps_flat  = pT.data[:]        # all particle temperatures
        index_flat  = particles.index.data[:]  # true = active particle
        air_mask = (phases_flat .== 2.0) .& index_flat
        pT.data[air_mask] .= 273.0

        particle2centroid!(thermal.T, pT, particles)
        thermal_bcs!(thermal, thermal_bc)
        thermal.T .= clamp.(thermal.T, Ttop - 50.0, Tbot + 50.0)

        # interpolate stress back to the grid
        stress2grid!(stokes, pτ, particles)
        # update phase ratios
        # particle_report(pT, particles, thermal, xvi; label = "end_of_time_step")
        let h = Array(chain.h_vertices), x = Array(chain.cell_vertices)
            s = atand.(abs.(diff(h) ./ diff(x)))
            println("chain max slope = ", maximum(s), "° at x = ", x[argmax(s)] / 1e3, " km")
        end


        @show it += 1
        t += dt
        # stdout is block-buffered when redirected to the Slurm log; flush so it updates every step
        flush(stdout); flush(stderr)

        println(cycle_log, it, "  ", (t - t0) / YR, "  ", div(it - 1 - it0, n_per_cycle) + 1, "  ", k + 1, "  ", Int(locked), "  ", dt / YR, "  ", t / SECONDS_PER_MYR)
        flush(cycle_log)

        # v0.441: output every step (~31 MB vtk per step)
        k_done = mod(it - it0 - 1, n_per_cycle)   # step within the cycle that was just computed
        write_output = true   # v0.441: vtk every step (was: last locked, unlocked, first after, every 10)

        # Rolling checkpoint in vis.checkpoint (to continue a stopped run: RESTART_FROM=<run>/checkpoint).
        # NB: a cycle restart relabels again and restarts the clock at that step.
        if rem(it - it0, checkpoint_every) == 0
            write_checkpoint(vis.checkpoint, stokes, thermal, particles, particle_args, pPhases, phase_ratios, chain, t, dt, it; nx, ny, ref_grid, version)
        end
        ### PARAVIEW PLOTTING
        if write_output
            checkpointing_hdf5(vis.checkpoint, stokes, thermal.T, t, dt)
            # checkpointing_particles(vis.checkpoint, particles; phases = pPhases, phase_ratios = phase_ratios, particle_args = particle_args, particle_args_reduced = particle_args_reduced, t = t, dt = dt, it = it)

            # ppx, ppy = particles.coords
            # fname = joinpath(vis.figdir, "marker_$(lpad(it,6,'0')).h5")
            # HDF5.h5open(fname, "w") do file
            #     mg = HDF5.create_group(file, "MarkerGroup")
            #     mg["markx"] = Array(ppx.data[:])
            #     mg["marky"] = Array(ppy.data[:])
            #     mg["markt"] = Array(pPhases.data[:])

            #     modelg = HDF5.create_group(file, "ModelGroup")
            #     modelg["Model"] = [t]
            # end
        end
        (; η_vep, η) = stokes.viscosity
        save_marker_chain(
            joinpath(vis.vtk_dir, "chain_" * lpad("$it", 6, "0")),
            Array(chain.cell_vertices),
            Array(chain.h_vertices);
            pvd = joinpath(vis.vtk_dir, "MarkerChain.pvd"),
            t = t,
        )
        # save_marker_chain_hdf5(joinpath(vis.vtk_dir, "chain_$(lpad(it,3,'0'))"), chain; t = t)
        if vis.do_vtk && write_output # v0.438: cycle output schedule
            velocity2vertex!(vis.Vx_v, vis.Vy_v, @velocity(stokes)...)
            # Reconstruct compact phase "shapes" on the grid from particle phase ratios.
            # CellArray data is (blocklen, nphases, nblocks): (ncells, nphases, 1) on GPU,
            # (1, nphases, ncells) on CPU. Fold to (ncells, nphases) for either layout.
            pv_raw = Array(phase_ratios.vertex.data)
            pv = reshape(permutedims(pv_raw, (1, 3, 2)), :, size(pv_raw, 2))
            phase_vertex = reshape([argmax(@view pv[c, :]) for c in axes(pv, 1)], size(phase_ratios.vertex))
            Rx_c = zeros(size(stokes.P))
            Rx_c = zeros(size(stokes.P))
            Ry_c = zeros(size(stokes.P))
            @views Rx_c[axes(stokes.R.Rx, 1), axes(stokes.R.Rx, 2)] .= Array(stokes.R.Rx)
            @views Ry_c[axes(stokes.R.Ry, 1), axes(stokes.R.Ry, 2)] .= Array(stokes.R.Ry)

            data_v = (;
                τII            = Array(stokes.τ.II),
                εII            = Array(stokes.ε.II),
                Vx             = Array(vis.Vx_v),
                Vy             = Array(vis.Vy_v),
                phase_vertex   = phase_vertex,
                ResT           = Array(thermal.ResT),
                log10_absResT  = log10.(abs.(Array(thermal.ResT)) .+ 1e-30),
                dτ_ρ           = Array(pt_thermal.dτ_ρ),
                log10_dτ_ρ     = log10.(abs.(Array(pt_thermal.dτ_ρ)) .+ 1e-30),
                θr_dτ          = Array(pt_thermal.θr_dτ),
            )
            data_c = (;
                # T_buffer   = Array(T_buffer),
                thermal_T = Array(thermal.T[2:end-1,2:end-1]),
                P   = Array(stokes.P),
                P0   = Array(stokes.P0),
                density = Array(ustrip.(ρg[2]) ./ 9.81),
                divV   = Array(stokes.∇V),
                η_vep   = Array(η_vep),
                Rx  = Array(Rx_c),
                Ry  = Array(Ry_c),
                Rmag = sqrt.(Rx_c .^ 2 .+ Ry_c .^ 2),
                log10_η     = log10.(Array(stokes.viscosity.η)),
                log10_η_vep = log10.(Array(stokes.viscosity.η_vep)),
                λ         = Array(stokes.λ),
                EII_pl    = Array(stokes.EII_pl),
                EVol_pl   = Array(stokes.EVol_pl),
                ε_vol_pl  = Array(stokes.ε_vol_pl),
                ΔPψ = Array(stokes.ΔPψ),
                τxx = Array(stokes.τ.xx),
                τyy = Array(stokes.τ.yy),
                τxy = Array(stokes.τ.xy_c),
                εxx = Array(stokes.ε.xx),
                εyy = Array(stokes.ε.yy),
                εxy = Array(stokes.ε.xy_c),
                εII = Array(stokes.ε.II),
                ΔT            = Array(thermal.ΔT[2:end-1,2:end-1]),
                adiabatic     = Array(thermal.adiabatic),
                dT_dt         = Array(thermal.dT_dt),
                H             = Array(thermal.H),
                shear_heating = Array(thermal.shear_heating),
            )
            velocity_v = (
                Array(vis.Vx_v),
                Array(vis.Vy_v),
            )
            path_vtk = joinpath(vis.vtk_dir, "vtk_" * lpad("$it", 6, "0"))
            save_vtk(
                path_vtk,
                (Array(xvi[1]), Array(xvi[2])),
                (Array(xci[1]), Array(xci[2])),
                data_v,
                data_c,
                velocity_v;
                t = t,
                pvd=joinpath(vis.vtk_dir, vis.pvd_name)
            )
            # Optional particle point-cloud output (large files).
            if vis.save_particle_points && (it == 1 || rem(it, vis.particle_vtk_every) == 0)
                save_particles(
                    particles,
                    pPhases;
                    fname = joinpath(vis.vtk_dir, "particles_" * lpad("$it", 6, "0")),
                    t = t,
                )
            end
            

        end

        if vis.pictures == true # v0.441: figures every step (vtk keeps the write_output schedule)
            # Make particles plottable
            p = particles.coords
            ppx, ppy = p
            pxv = Array(ppx.data[:] ./ 1.0e3)
            pyv = Array(ppy.data[:] ./ 1.0e3)
            clr = Array(pPhases.data[:])
            # clr      = pT.data[:]
            idxv = Array(particles.index.data[:])

            # --- New figure: velocity with limited range ---
            vmin = -10.0 / (365.25 * 24 * 3600)    # -10 m/yr (v0.441: was ±10 cm/yr; coseismic steps reach ~3 m/yr)
            vmax = +10.0 / (365.25 * 24 * 3600)    # +10 m/yr
            velocity2vertex!(vis.Vx_v, vis.Vy_v, @velocity(stokes)...)
            Vx_limited = clamp.(Array(vis.Vx_v), vmin, vmax)
            Vy_limited = clamp.(Array(vis.Vy_v), vmin, vmax)


            # --- ZOOM REGION ---
            xmin_zoom, xmax_zoom = 800, 1100
            ymin_zoom, ymax_zoom = -80, 0

            # --- FULL DOMAIN ---
            xmin_full = minimum(xvi[1]) * 1.0e-3
            xmax_full = maximum(xvi[1]) * 1.0e-3
            ymin_full = minimum(xvi[2]) * 1.0e-3
            ymax_full = maximum(xvi[2]) * 1.0e-3
            # host-side snapshot: everything make_figure reads, detached from the solver state
            T_h      = Array(thermal.T[2:end-1, 2:end-1])
            ρg_h     = (nothing, Array(ρg[2]))                       # make_figure only uses ρg[2]
            xvi_h    = (Array(xvi[1]), Array(xvi[2]))
            xci_h    = (Array(xci[1]), Array(xci[2]))
            stokes_h = (;
                τ         = (; II = Array(stokes.τ.II)),
                ε         = (; II = Array(stokes.ε.II)),
                viscosity = (; η = Array(stokes.viscosity.η), η_vep = Array(stokes.viscosity.η_vep)),
                λ         = Array(stokes.λ),                           # η viscous+plastic panel
            )
            it_h, t_h, dt_h = it, t, dt_plot

            fig_task === nothing || wait(fig_task)        # at most one plot job in flight

            draw_figures = () -> begin
                make_figure(it_h, t_h, dt_h, xvi_h, xci_h, T_h, ρg_h, stokes_h,
                    Vx_limited, Vy_limited, pxv, pyv, clr, idxv,
                    xmin_full, xmax_full, ymin_full, ymax_full,
                    joinpath(vis.figdir, "full", "full_$(lpad(it_h, 2, "0")).png"), version = version, vel_symlog = true)
                make_figure(it_h, t_h, dt_h, xvi_h, xci_h, T_h, ρg_h, stokes_h,
                    Vx_limited, Vy_limited, pxv, pyv, clr, idxv,
                    xmin_zoom, xmax_zoom, ymin_zoom, ymax_zoom,
                    joinpath(vis.figdir, "zoom", "zoom_$(lpad(it_h, 2, "0")).png"), version = version, vel_symlog = true)
            end
            if ASYNC_FIGURES
                fig_task = errormonitor(Threads.@spawn draw_figures())
            else
                draw_figures()
            end

        end
    end
        # ------------------------------
    close(surface_io)
    close(cycle_log)
    fig_task === nothing || wait(fig_task)        # don't exit with a figure half-written
    return nothing
end

## END OF MAIN SCRIPT ----------------------------------------------------------------
version = get(ENV, "SLURM_JOB_NAME", "unknown_version")
# version = "v0.397_diffcreep600km"
println("version is $version")

# MODEL SETUP
nx, ny = 1049, 305
if !remote  # local CPU runs: half resolution (~2.9 x 2.6 km cells on the uniform grid), else too slow
    nx, ny = 524, 152
end
# nx, ny = 1049, 356  # 600 km depth

# Choose grid type: original uniform grid (ref_grid=0) or non-uniform logistic grid (ref_grid=1)
ref_grid = 1 # 0: original uniform grid, 1: non-uniform logistic grid

# GENERATE GRID
li, origin, phases_GMG, T_GMG, (xv, yv) = GMG_subduction_2D_with_coords(
    nx + 1,
    ny + 1;
    ref_grid = ref_grid,
)

# Initialize MPI grid (or not)
# Restart: RESTART_FROM=<checkpoint folder> (e.g. a stopped run's checkpoint/), else the
# `restart_from` folder that `new_run.sh -r` copies into the run folder, else a fresh start
restart_from = let d = get(ENV, "RESTART_FROM", "")
    if !isempty(d)
        d
    elseif isdir(joinpath(@__DIR__, "restart_from"))
        joinpath(@__DIR__, "restart_from")
    else
        nothing
    end
end
println("restart_from = $restart_from")

igg = if !(JustRelax.MPI.Initialized()) # initialize (or not) MPI grid
    IGG(init_global_grid(nx, ny, 1; init_MPI = true)...)
else
    igg
end

main(
    li,
    origin,
    phases_GMG,
    T_GMG,
    igg;
    vertices = (xv, yv),
    nx = nx,
    ny = ny,
    version = version,
    ref_grid = ref_grid,
    restart_from = restart_from,
);

