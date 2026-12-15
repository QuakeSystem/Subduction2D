using GeophysicalModelGenerator
using SpecialFunctions: erfc

"""
Like `GMG_subduction_2D`, but also returns the non-uniform 1D coordinate vectors
needed by the DYREL grid setup:
`xvi` (staggered/vertex coordinates) and `xci` (cell-center coordinates) in meters.

The non-uniform axis refinement itself lives in NonuniformGrid.jl
(`poisson_coords_1d`, built on PoissonGrids.jl's `solve_grid`) -- this function
just supplies the subduction-specific monitors, defaults, and geometry (phases,
temperature fields).
"""
function GMG_subduction_2D_with_coords(
        nx_vertices::Int,
        ny_vertices::Int;
        ref_grid::Int = 0,
        h_fine::Float64 = 0.5,                        # km, target resolution inside the refined zones
        h_coarse::Float64 = 4.0,                      # km, background resolution away from the zones
        κ_x::Float64 = 0.05,                           # x transition sharpness [1/km]; larger = shorter transition, more stretching
        κ_z::Float64 = 0.05,                           # z transition sharpness [1/km]
        x_zone::NTuple{2, Float64} = (800.0, 1100.0),  # refined x range [km] -- must bracket the trench/slab geometry
        z_zone::NTuple{2, Float64} = (-80.0, 0.0),     # refined z range [km] -- top of the domain
        verbose::Int = 1,
    )
    model_depth = 400.0 # km
    x0_km, x1_km = 0.0, 1500.0
    air_thickness = 0.0
    z0_km, z1_km = -model_depth * 1.0, air_thickness

    # Monitor contrast: cell width ~ 1/M, so M = 1 + α inside the refined zone and
    # M = 1 outside it gives a fine/coarse width ratio of h_coarse/h_fine.
    α = h_coarse / h_fine - 1.0

    # Our coordinate arrays are "points" for CartData: xvi has length nx_vertices.
    # Each tanh edge is pushed outward by 1.5/κ so the zone sits on the monitor's
    # plateau (M ≥ ~0.95 * max) rather than on its transition slope.
    δx = 1.5 / κ_x
    Mx = window_monitor(α, κ_x, (x_zone[2] - x_zone[1]) / 2 + δx, sum(x_zone) / 2)
    x = poisson_coords_1d(
        nx_vertices, x0_km, x1_km;
        ref_grid = ref_grid, monitor = Mx, verbose = verbose, label = "x",
    )

    δz = 1.5 / κ_z
    Mz = tanh_monitor(α, κ_z, z_zone[1] - δz)  # 1 → 1+α for z > z_zone[1], so the surface stays fine
    z = poisson_coords_1d(
        ny_vertices, z0_km, z1_km;
        ref_grid = ref_grid, monitor = Mz, verbose = verbose, label = "z",
    )

    Grid2D = CartData(xyz_grid(x, 0, z))

    # Phases and temperature on the CartData grid points ------------------
    Phases = zeros(Int64, nx_vertices, 1, ny_vertices)
    Temp = zeros(Float64, nx_vertices, 1, ny_vertices)   # °C, filled by szu2019_initial_T below


    # phases
    # These were all unique up to v0.75 (28 jan 2026). Now made contiguous for simplicity (and prevent ABI overload).
    # v0.435: one phase per SZU2019 rock id (init.t3c ROCKS_BOXES), so every SZU material field is visible.
    # Phases 8/9/10 have the same properties as 6/7/1, exactly as in SZU (rocks 5=6, 3=4, 9=10).
    #  JR phase   SZU rock   init.t3c box
    #  1          10         Mantle_DRY_1 (whole domain)
    #  2          0          Air (0-12.5 km)
    #  3          12         Mantle_Weak_zone
    #  4          7          Hydrated_fractured_top_oceanic_crust_Thrust_Interface (+ Deflected_...)
    #  5          8          Oceanic_Crust_(Gabbro) (+ Deflected_Crust_(Gabbro))
    #  6          5          Felsic_Crust1 (two boxes)
    #  7          3          Passive_margin_sediments, first box
    #  8          6          Felsic_Crust2
    #  9          4          Passive_margin_sediments, second box
    #  10         9          Mantle_DRY_1 (full width, 19.5-70 km)

    # Initial temperature: the T_STRUCTURE rules of SZU2019 init.t3c, evaluated the way
    # in2evps_omp.c (~line 1190-1300) does it (see szu2019_initial_T at the bottom of this file).
    xkm, zkm = Grid2D.x.val, Grid2D.z.val
    for I in eachindex(Temp)
        Temp[I] = szu2019_initial_T(xkm[I], -zkm[I]) - 273.0   # K -> °C (converted back with +273 below)
    end

    # Left side rift to detach plate
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (x0_km, x0_km, x0_km + 20, x0_km + 80),
        zlim = (-100, -12.5, -12.5, -100),
        T = ConstantTemp(T=1300) # not in SZU2019 (SZU detaches the plate with η = 1e20 in the left 3 grid columns); kept from before
    )



    #### Material phases described with polygons similar to SZU2019.
    #  asthenosphere - mantle
    add_box!(
        Phases,
        Temp,
        Grid2D;
        xlim = (x0_km, x1_km),
        zlim = (-model_depth, 0),
        phase = ConstantPhase(1),
    )
    # air
    add_box!(
        Phases,
        Temp,
        Grid2D;
        xlim = (x0_km, x1_km),
        zlim = (-12.5, z1_km),
        phase = ConstantPhase(2),
    )

    # mantle lithosphere box: SZU rock 9 (Mantle_DRY_1, full width, 19.5-70 km). Until v0.434 this was a
    # legacy phase-1 polygon down to z_lab = -112.5 km, invisible because it had the background phase
    add_box!(
        Phases,
        Temp,
        Grid2D;
        xlim = (x0_km, x1_km),
        zlim = (-70, -19.5),
        phase = ConstantPhase(10),
    )


    # mantle weakzone
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (920, 1035, 1050, 970),
        zlim = (-25, -80, -80, -38),
        phase = ConstantPhase(3)
    )

    # oceanic crust/interface material
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (x0_km, x0_km, 906, 902),
        zlim = (-12.5, -14.5, -14.5, -12.5),
        phase = ConstantPhase(4)
    )

    # oceanic gabbro
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (x0_km, x0_km, 916, 906),
        zlim = (-14.5, -19.5, -19.5, -14.5),
        phase = ConstantPhase(5)
    )

    # felsic crust 1: SZU rock 5 (two boxes)
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (954, 854, x1_km, x1_km),
        zlim = (-8, -19.5, -11.5, -8),
        phase = ConstantPhase(6)
    )
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (854, 890, x1_km, x1_km),
        zlim = (-19.5, -23, -23, -11.5),
        phase = ConstantPhase(6)
    )

    # felsic crust 2: SZU rock 6
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (890, 960, x1_km, x1_km),
        zlim = (-23, -38, -38, -23),
        phase = ConstantPhase(8)
    )

    # sediments: SZU rock 3
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (954, 854, 1007, 1030),
        zlim = (-8, -12.5, -19.5, -8),
        phase = ConstantPhase(7)
    )

    # sediments 2: SZU rock 4
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (854, 960, 970, 1007),
        zlim = (-12.5, -38, -38, -19.5),
        phase = ConstantPhase(9)
    )


    #   /Deflected_Hydrated_fractured_top_oceanic_crust_Thrust_Interface
    # Same rheology as Oceanic Crust (4)
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (854, 854, 967, 980),
        zlim = (-12.5, -18.5, -39.3, -33),
        phase = ConstantPhase(4)
    )

    #    /Deflected_Crust_(Gabbro)
    # Same rheology as Oceanic crust (Gabbro) (5)
    add_polygon!(
        Phases,
        Temp,
        Grid2D;
        xlim = (854, 854, 925, 900),
        zlim = (-14.5, -19.5, -32, -21),
        phase = ConstantPhase(5)
    )

    # v0.437: push box at the SZU2019 position (init.t3c SUBDUCTING_PLATE "Vx 176 184 58 90 2.37661e-09"
    # = grid columns 176-184, rows 58-90 → x 352-368 km, y 29-45 km below the model top, i.e. 16.5-32.5 km
    # below the ocean surface). Was cenz -54.8, 20 x 23.6 km (x 350-370, z -66.6 to -43), from old DYREL setups
    add_vel_box!(
        cenx = 360 * 1.0e3,  # m
        cenz = -37 * 1.0e3,           # m
        widthx = 16 * 1.0e3,          # m
        widthz = 16 * 1.0e3,          # m
        vx = 7.5 * 0.01 / (3600 * 24 * 365)             # m/s (optional)
        #    vy     = -4.0e-9,                    # m/s (optional)
    )

    Grid2D = addfield(Grid2D, (; Phases, Temp))
    # write_paraview(Grid2D, "Initial_Setup_Subduction_rank")

    # Convert coordinates/geometry to meters for DYREL
    li = (abs(last(x) - first(x)), abs(last(z) - first(z))) .* 1.0e3
    origin = (x[1], z[1]) .* 1.0e3

    ph = Phases[:, 1, :]
    T = Temp[:, 1, :] .+ 273

    # Staggered grid coordinate vectors in meters:
    # - xvi are vertices (length nx_vertices)
    # - xci are cell centers (length nx_vertices-1)
    xv, yv = (x .* 1.0e3, z .* 1.0e3)
    # xci = (
    #     0.5 .* (x[1:(end - 1)] .+ x[2:end]) .* 1.0e3,
    #     0.5 .* (z[1:(end - 1)] .+ z[2:end]) .* 1.0e3,
    # )

    return li, origin, ph, T, (xv, yv)
end


# SZU2019 initial temperature (init.t3c, T_STRUCTURE_DESCRIPTION), in K.
# x_km from the left edge, y_km DOWN from the model top (= -z); the air top is y = 0,
# the ocean surface y = 12.5 km, the overriding-plate surface y = 8 km.
# Each box has corners 0 = top-left, 1 = bottom-left, 2 = top-right, 3 = bottom-right
# (straight edges in between), corner temperatures t0..t3; later rules overwrite earlier ones.
function szu2019_initial_T(x_km, y_km)
    yr = 3.15576e7
    # box test and relative coordinates (ξ across, η down), as in in2evps_omp.c
    function inbox(bx, by)
        xl = bx[1] + (y_km - by[1]) * (bx[2] - bx[1]) / (by[2] - by[1])   # left edge
        xr = bx[3] + (y_km - by[3]) * (bx[4] - bx[3]) / (by[4] - by[3])   # right edge
        (x_km >= xl && x_km <= xr) || return (false, 0.0, 0.0, 0.0)
        yt = by[1] + (x_km - bx[1]) * (by[3] - by[1]) / (bx[3] - bx[1])   # top edge
        yb = by[2] + (x_km - bx[2]) * (by[4] - by[2]) / (bx[4] - bx[2])   # bottom edge
        (y_km >= yt && y_km <= yb) || return (false, 0.0, 0.0, 0.0)
        return (true, (x_km - xl) / (xr - xl), (y_km - yt) / (yb - yt), yt)
    end
    linear(ξ, η, t) = (t[1] + η * (t[2] - t[1])) * (1 - ξ) + (t[3] + η * (t[4] - t[3])) * ξ
    # half-space cooling, depth below the box top edge yt; age_Myr, κ = 1e-6 m²/s
    halfspace(ξ, yt, t, age_Myr) =
        (t[2] + (t[4] - t[2]) * ξ) -
        erfc((y_km - yt) * 1e3 / 2 / sqrt(1e-6 * age_Myr * 1e6 * yr)) * ((t[2] - t[1]) * (1 - ξ) + (t[4] - t[3]) * ξ)

    T = NaN
    # 1. background: 1600 K at the model top, 2000 K at 800 km depth (0.5 K/km)
    ok, ξ, η, _ = inbox((0.0, 0.0, 1500.0, 1500.0), (0.0, 800.0, 0.0, 800.0))
    ok && (T = linear(ξ, η, (1600.0, 2000.0, 1600.0, 2000.0)))
    # 2. top 20 km at 273 K (air; the rock part is overwritten below)
    ok, ξ, η, _ = inbox((0.0, 0.0, 1500.0, 1500.0), (0.0, 20.0, 0.0, 20.0))
    ok && (T = 273.0)
    # 3. oceanic plate, x 0-854 km, 12.5-150 km: half-space cooling, 40 Myr, 273 -> 1675 K (type 4)
    t = (273.0, 1675.0, 273.0, 1675.0)
    ok, ξ, η, yt = inbox((0.0, 0.0, 854.0, 854.0), (12.5, 150.0, 12.5, 150.0))
    ok && (T = halfspace(ξ, yt, t, 40.0))
    # 4. transition, x 854-1077 km: half-space (40 Myr, 1675 K) blended into linear 273 -> 1573 K (type 5)
    t = (273.0, 1675.0, 273.0, 1573.0)
    ok, ξ, η, yt = inbox((854.0, 854.0, 1077.0, 1077.0), (12.5, 150.0, 8.0, 100.0))
    ok && (T = halfspace(ξ, yt, t, 40.0) * (1 - ξ) + linear(ξ, η, t) * ξ)
    # 5. overriding plate, x >= 987 km, 8-100 km: linear 273 -> 1573 K (type 0)
    ok, ξ, η, _ = inbox((987.0, 987.0, 1500.0, 1500.0), (8.0, 100.0, 8.0, 100.0))
    ok && (T = linear(ξ, η, (273.0, 1573.0, 273.0, 1573.0)))
    return T
end
