# PREPARE VISUALIZATION SETTINGS
function prepare_visualisation(ni; do_vtk=true, pictures = true,  pvd_name = "Subduction2D", data_folder = "Subduction2D_SZU2019/data", JRversion = "Subduction2D_JRv0.8.2_QS", version=nothing, save_particle_points = false, vtk_every = 25,  particle_vtk_every = 25, picture_every = 25, keep_pvd = false)
    figdir   = joinpath(data_folder, JRversion, version)
    checkpoint = joinpath(figdir, "checkpoint")
    take(checkpoint)
    vtk_dir = joinpath(figdir, "vtk")
    if do_vtk == true
        # a restart in the same run folder keeps the ParaView collection and appends to it
        if !keep_pvd && isfile(joinpath(vtk_dir, "$pvd_name.pvd"))
            rm(joinpath(vtk_dir, "$pvd_name.pvd"))
        end
        take(vtk_dir)

    end
    vis=(;do_vtk,vtk_dir,pvd_name ,figdir,save_particle_points,vtk_every,particle_vtk_every,pictures,picture_every,checkpoint,Vx_v = @zeros(ni .+ 1...), Vy_v = @zeros(ni .+ 1...),)

    return vis
end

function particle_report(pT, particles, thermal, xvi; nshow = 15, label = "")
    xv, yv = Array(xvi[1]), Array(xvi[2])
    nx, ny = length(xv) - 1, length(yv) - 1
    xc = 0.5 .* (xv[1:(end - 1)] .+ xv[2:end])
    yc = 0.5 .* (yv[1:(end - 1)] .+ yv[2:end])
    # Ghost centroid *positions* only (mirrored across the boundary vertex, one
    # extra half-cell out), matching the layout of the padded (nx+2, ny+2)
    # `thermal.T` array. This placement is just geometry and holds for every
    # boundary alike -- it says nothing about what *value* ends up at the ghost.
    # That value comes from `T` below (the real, already-BC'd field): top/bot
    # are `constant_value` (Tghost = 2*face_value - Tint), left/right are
    # `no_flux` (Tghost = Tint, a plain copy) -- see thermal_bcs!/free_slip!.
    xcg = [2xv[1] - xc[1]; xc; 2xv[end] - xc[end]]
    ycg = [2yv[1] - yc[1]; yc; 2yv[end] - yc[end]]

    T = Array(thermal.T)                      # (nx+2, ny+2), matches xcg × ycg
    Tmin, Tmax = extrema(@view T[2:(end - 1), 2:(end - 1)])

    println("\n=== particle report: $label ===")
    println("particle fields: ", propertynames(particles))
    hasproperty(particles, :di)  && println("particles.di type: ", typeof(particles.di))
    hasproperty(particles, :xci) && println("particles.xci[1][1:3] = ", Array(particles.xci[1])[1:3],
                                            "   my ghosted xc[1:3] = ", xcg[1:3])
    same = size(particles.index) == (nx, ny)
    println("particle cell grid ", size(particles.index), "  vs grid cells ", (nx, ny))

        # copy particle data to host once (works for CPU and GPU)
    idxd = Array(particles.index.data)
    pxd  = Array(particles.coords[1].data)
    pyd  = Array(particles.coords[2].data)
    Td   = Array(pT.data)
    ncell = prod(size(particles.index))
    @assert size(idxd, 1) == ncell "unexpected CellArray layout: $(size(idxd))"
    CI = CartesianIndices(size(particles.index))

    # JustPIC pads its cell grid by one cell per side: particle cell (i, j) = grid cell (i-1, j-1)
    same = size(particles.index) == (nx + 2, ny + 2)

    rows = NamedTuple[]
    nact = nabove = nbelow = nwrong = nout = 0
    maxerr = 0.0
    for c in 1:ncell, ip in axes(idxd, 2)
        idxd[c, ip, 1] || continue
        nact += 1
        i, j = Tuple(CI[c])
        x, y, Tp = pxd[c, ip, 1], pyd[c, ip, 1], Td[c, ip, 1]
        interior = same && 2 <= i <= nx + 1 && 2 <= j <= ny + 1

        (xv[1] <= x <= xv[end] && yv[1] <= y <= yv[end]) || (nout += 1)
        interior && !(xv[i - 1] <= x <= xv[i] && yv[j - 1] <= y <= yv[j]) && (nwrong += 1)

        # reference bilinear interpolation on the ghosted centroid grid
        ic = clamp(searchsortedlast(xcg, x), 1, length(xcg) - 1)
        jc = clamp(searchsortedlast(ycg, y), 1, length(ycg) - 1)
        tx = (x - xcg[ic]) / (xcg[ic + 1] - xcg[ic])
        ty = (y - ycg[jc]) / (ycg[jc + 1] - ycg[jc])
        Tref = (1 - tx) * (1 - ty) * T[ic, jc]     + tx * (1 - ty) * T[ic + 1, jc] +
               (1 - tx) * ty       * T[ic, jc + 1] + tx * ty       * T[ic + 1, jc + 1]
        err = Tp - Tref
        maxerr = max(maxerr, abs(err))
        Tp > Tmax + 1e-6 && (nabove += 1)
        Tp < Tmin - 1e-6 && (nbelow += 1)

        if abs(err) > 1.0 || Tp > Tmax + 1e-6 || Tp < Tmin - 1e-6
            # Which face's ghost (if any) this interpolation bracket touches.
            # A corner interpolation can touch two faces at once, hence a Vector.
            touches = Symbol[]
            ic == 1               && push!(touches, :left)
            ic == length(xcg) - 1 && push!(touches, :right)
            jc == 1               && push!(touches, :bot)
            jc == length(ycg) - 1 && push!(touches, :top)
            push!(rows, (; x_km = x / 1e3, y_km = y / 1e3, cell = (i, j),
                dx_km = interior ? (xv[i] - xv[i - 1]) / 1e3 : NaN,
                dy_km = interior ? (yv[j] - yv[j - 1]) / 1e3 : NaN,
                Tp, Tref, err, touches))
        end
    end

    println("active particles: $nact | outside domain: $nout | in wrong cell: $nwrong")
    println("grid interior T range: ", (Tmin, Tmax))
    println("particles above grid max: $nabove | below grid min: $nbelow")
    nghost = count(r -> !isempty(r.touches), rows)
    println("max |pT - Tref| = $maxerr | flagged: ", length(rows),
            " (", round(100 * length(rows) / max(nact, 1), digits = 1), "% of active) | touching a ghost: ", nghost)
    if !isempty(rows)
        for face in (:left, :right, :top, :bot)
            n = count(r -> face in r.touches, rows)
            n > 0 && println("  touching $face ghost: $n")
        end
        println("flagged x range [km]: ", extrema(r.x_km for r in rows),
                "  y range [km]: ", extrema(r.y_km for r in rows))
        sort!(rows; by = r -> -abs(r.err))
        println("worst $nshow:")
        for r in rows[1:min(nshow, end)]
            tag = isempty(r.touches) ? "" : "  [$(join(r.touches, ","))]"
            println("  x=", round(r.x_km, digits = 2), " y=", round(r.y_km, digits = 2),
                    " cell=", r.cell, " dx=", round(r.dx_km, digits = 2), " dy=", round(r.dy_km, digits = 2),
                    " | pT=", round(r.Tp, digits = 1), " Tref=", round(r.Tref, digits = 1),
                    " err=", round(r.err, digits = 1), tag)
        end
    end
    return rows
end

"""
    open_surface_track(path)

Open the per-step surface-track file and write its header. The rows follow the SZU2019
marker-track column order (`eachdt_markertrack_lphr0.txt`), so the same loaders read both;
`#` header lines are skipped by `np.loadtxt`.
"""
function open_surface_track(path; append = false)
    # a restart continues an existing track (same run folder) without a second header
    append && isfile(path) && return open(path, "a")
    io = open(path, "w")
    println(io, "# time_s x_m depth_m exx_1_s exy_1_s phase dt_s vertex_id vx_m_s vy_m_s")
    println(io, "# columns 1-8 as SZU2019 (exx, exy = strain-rate components); columns 9-10 added: velocity")
    println(io, "# marker-chain surface at fixed grid-vertex x (vertex_id = vertex index); depth = -h, positive down")
    println(io, "# exx, exy, vx, vy sampled half a cell below the surface (rock side); vx, vy in m/s, vy > 0 is up")
    println(io, "# phase = dominant non-air phase of the cell at that sample point; dt_s = step that moves this state")
    return io
end

# Bilinear interpolation of A on the rectilinear (possibly refined) grid xs × ys.
function bilinear_rect(A, xs, ys, x, y)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    j = clamp(searchsortedlast(ys, y), 1, length(ys) - 1)
    tx = (x - xs[i]) / (xs[i + 1] - xs[i])
    ty = (y - ys[j]) / (ys[j + 1] - ys[j])
    return (1 - tx) * (1 - ty) * A[i, j] + tx * (1 - ty) * A[i + 1, j] +
           (1 - tx) * ty * A[i, j + 1] + tx * ty * A[i + 1, j + 1]
end

"""
    write_surface_track!(io, t, dt, chain, stokes, phase_ratios, grid, air_phase; xlim)

Append one row per marker-chain vertex with `xlim[1] ≤ x ≤ xlim[2]`: the surface height
`h(t)` with the strain rate, velocity and `dt` that move it during this step. Fields are
interpolated half a cell below the surface (strain rates from cell centres, velocities from
the staggered Vx/Vy grids), so they are rock values rather than a mix with the air across the
interface. Columns 1-8 follow the SZU2019 marker track; vx, vy are appended.
"""
function write_surface_track!(io, t, dt, chain, stokes, phase_ratios, grid, air_phase; xlim = (600.0e3, 1500.0e3))
    xv, yv = Array(grid.xvi[1]), Array(grid.xvi[2])
    nx, ny = length(xv) - 1, length(yv) - 1
    h = Array(chain.h_vertices)
    Vx, Vy = Array(stokes.V.Vx), Array(stokes.V.Vy)
    (xVx, yVx), (xVy, yVy) = map(g -> Array.(g), grid.xi_vel)
    @assert size(Vx) == (length(xVx), length(yVx)) && size(Vy) == (length(xVy), length(yVy))
    xc, yc = Array(grid.xci[1]), Array(grid.xci[2])
    exx, exy = Array(stokes.ε.xx), Array(stokes.ε.xy_c) # both at cell centres
    @assert size(exx) == size(exy) == (length(xc), length(yc))
    pc = Array(phase_ratios.center.data) # (cells, nphases, 1), cells in column-major (i, j) order

    for i in eachindex(xv)
        x = xv[i]
        xlim[1] ≤ x ≤ xlim[2] || continue
        # rock-side sample point: half the local cell height below the surface
        jh = clamp(searchsortedlast(yv, h[i]), 1, ny)
        y = h[i] - 0.5 * (yv[jh + 1] - yv[jh])
        vx = bilinear_rect(Vx, xVx, yVx, x, y)
        vy = bilinear_rect(Vy, xVy, yVy, x, y)
        εxx = bilinear_rect(exx, xc, yc, x, y)
        εxy = bilinear_rect(exy, xc, yc, x, y)
        # dominant non-air phase of the cell containing the sample point
        c = clamp(searchsortedlast(xv, x), 1, nx) + (clamp(searchsortedlast(yv, y), 1, ny) - 1) * nx
        phase, best = air_phase, 0.0
        for p in axes(pc, 2)
            p == air_phase && continue
            pc[c, p, 1] > best && ((phase, best) = (p, pc[c, p, 1]))
        end
        println(io, t, ' ', x, ' ', -h[i], ' ', εxx, ' ', εxy, ' ', phase, ' ', dt, ' ', i, ' ', vx, ' ', vy)
    end
    return nothing
end

"""
    topo_y(x_km)

Initial air/rock interface matching the "Air temperature" polygon in
`GMG_subduction_2D_with_coords`: flat at -12.5 km for x ≤ 854 km,
flat at -8 km for x ≥ 954 km, linearly ramped between them.
Input and output are both in km.
"""
function topo_y(x_km::Real)
    x_left, x_right = 854.0, 954.0
    z_left, z_right = -12.5, -8.0
    if x_km <= x_left
        return z_left
    elseif x_km >= x_right
        return z_right
    else
        t = (x_km - x_left) / (x_right - x_left)
        return z_left + t * (z_right - z_left)
    end
end
# ------------------------------------------------------------------------------------
# CHECKPOINT / RESTART
# A checkpoint is a folder with two files: `checkpoint.jld2` (JustRelax: stokes, thermal)
# and `particles_checkpoint.jld2` (JustPIC: particles, particle fields, marker chain, plus
# `it` and the grid size, used to check a restart). Both hold the same t, dt and it.
# ------------------------------------------------------------------------------------
const SECONDS_PER_MYR = 1.0e6 * 3600 * 24 * 365.25

function write_checkpoint(dst, stokes, thermal, particles, particle_args, pPhases, phase_ratios, chain, t, dt, it; nx, ny, ref_grid, version)
    t_write = @elapsed begin
        checkpointing_jld2(dst, stokes, thermal, t, dt; it = it)
        JustPIC.checkpointing_particles(
            dst, particles;
            phases = pPhases, phase_ratios = phase_ratios, chain = chain, particle_args = particle_args,
            t = t, dt = dt, it = it, nx = nx, ny = ny, ref_grid = ref_grid, version = string(version),
        )
    end
    println("checkpoint written: $dst (step $it, t = $(round(t / SECONDS_PER_MYR; digits = 4)) Myr, $(round(t_write; digits = 1)) s)")
    return nothing
end

# Read a checkpoint folder (CPU copies) and check it matches the current grid. Returns a
# NamedTuple; `pdata` is the raw JustPIC payload, for `restore_particles!`.
function load_restart(src; nx, ny, ref_grid)
    isdir(src) || error("restart: checkpoint folder `$src` does not exist")
    pfile = joinpath(src, "particles_checkpoint.jld2")
    isfile(pfile) || error("restart: no particles_checkpoint.jld2 in `$src`")
    pdata = JustPIC.load_checkpoint(pfile)
    for key in ("it", "nx", "ny", "ref_grid", "chain", "particle_args")
        haskey(pdata, key) && pdata[key] !== nothing ||
            error("restart: `$pfile` has no `$key`; was it written by write_checkpoint?")
    end
    (pdata["nx"], pdata["ny"], pdata["ref_grid"]) == (nx, ny, ref_grid) || error(
        "restart: checkpoint grid (nx, ny, ref_grid) = $((pdata["nx"], pdata["ny"], pdata["ref_grid"])) " *
            "does not match this run's $((nx, ny, ref_grid))"
    )
    stokes, thermal, t, dt = load_checkpoint_jld2(src)
    # the two files are written one after the other; a crash in between leaves them out of step
    (t, dt) == (pdata["time"], pdata["timestep"]) || error(
        "restart: checkpoint.jld2 (t = $t) and particles_checkpoint.jld2 (t = $(pdata["time"])) in `$src` are from different steps"
    )
    thermal === nothing && error("restart: `$src/checkpoint.jld2` has no thermal arrays")
    println("restarting from $src: step $(pdata["it"]), t = $(round(t / SECONDS_PER_MYR; digits = 4)) Myr, written by run $(get(pdata, "version", "?"))")
    return (; pdata, stokes, thermal, t, dt, it = pdata["it"])
end

# Overwrite freshly initialised particles, particle fields and marker chain with the
# checkpointed ones. Copying into the new (device) containers keeps the grid and backend of
# this run, so no host/device conversion of the JustPIC structs is needed.
# A CellArray is copied through its flat `data`, plain (Cu)Arrays as they are (dispatch, not
# `hasproperty(x, :data)`: a CuArray has a `data` field too). CPU CellArrays (block length 1)
# store data as (1, cell size, ncells), CUDA ones (block length 0) as (ncells, cell size, 1):
# convert like JustPIC's own CuArray(::CellArray) does, with permutedims(data, (3, 2, 1)).
_blocklength(::JustPIC.CellArrays.CellArray{T, N, B}) where {T, N, B} = B
_source_data(dst, src) = src
function _source_data(dst::JustPIC.CellArrays.CellArray, src::JustPIC.CellArrays.CellArray)
    _blocklength(dst) == _blocklength(src) && return src.data
    return permutedims(src.data, (3, 2, 1))
end
_raw(x) = x
_raw(x::JustPIC.CellArrays.CellArray) = x.data
function _restore!(dst, src, name)
    d, s = _raw(dst), _source_data(dst, src)
    size(d) == size(s) || error("restart: $name has size $(size(s)) in the checkpoint, $(size(d)) here")
    copyto!(d, s)
    return nothing
end

function restore_particles!(particles, particle_args, chain, pdata)
    p = pdata["particles"]
    foreach(i -> _restore!(particles.coords[i], p.coords[i], "particle coords[$i]"), eachindex(particles.coords))
    _restore!(particles.index, p.index, "particle index")
    args = pdata["particle_args"]
    length(args) == length(particle_args) ||
        error("restart: $(length(args)) particle fields in the checkpoint, $(length(particle_args)) here")
    foreach(i -> _restore!(particle_args[i], args[i], "particle field $i"), eachindex(particle_args))
    c = pdata["chain"]
    foreach(i -> _restore!(chain.coords[i], c.coords[i], "chain coords[$i]"), eachindex(chain.coords))
    foreach(i -> _restore!(chain.coords0[i], c.coords0[i], "chain coords0[$i]"), eachindex(chain.coords0))
    _restore!(chain.h_vertices, c.h_vertices, "chain h_vertices")
    _restore!(chain.h_vertices0, c.h_vertices0, "chain h_vertices0")
    _restore!(chain.index, c.index, "chain index")
    return nothing
end
