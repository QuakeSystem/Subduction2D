using GeoParams.Dislocation
using GeoParams.Diffusion
using GeoParams.MaterialParameters

#=
Below function added to combine all rheologies used in SZU2019 model. No need for modularity currently.

    1. Function has been edited to make phase numbers contiguous (28 jan, v0.76)
    2. Conductivity (v0.431): TP_Conductivity with SZU2019 kt, kf, c = 77, d = 4e-11/Pa (SZU kp 4e-6/bar). The old commented value 4e-6*1e-5*1e-6 had an extra 1e-6.
    3. Rheology names are kept the same as in SZU2019 for clarity.

=#
function init_rheologies()

    # common physical properties
    α = 2.4e-5 # 1 / K
    # lambda λ is Pf/Ps, 0.4 for any hydrostatic material, 0.6 for some and 0.95 for weak materials.
    λ_hydrostatic = 0.4
    λ_medium = 0.6
    λ_weak = 0.95
    ν = 0.49    # v0.436: near-incompressible like SZU2019 (div v = 0: markevps_omp.c:791 maa = 0, :802 mdro = -mdi0 = 0 → dro = drp = 0 in moveevps_omp.c:1906-1909); was 0.45. 0.499 (Kb ≈ 500 G) made the solver ~6x slower, 0.49 (Kb ≈ 50 G) is the compromise; 0.5 gives Kb = Inf
    Ψ = 0
    η_vp = 1e18
    
    # Cp = 750    # J / kg K
    # Define rheology struct
    return rheology = (
                        # SZU material 10
        #Mantle1_DRY_OL_Ranalli1995
        SetMaterialParams(; Name="Mantle1_DRY_0",
            Phase=1,
            # Density = PT_Density(; ρ0 = 3.3e3, α = α, β = 0/kbar, T0 = 20C),
            Density = PT_Density(; ρ0 = 3.3e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was ρ0 3200 at 1747 K, α 2.4e-5, β 0
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.73, b=1293.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 9/10: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.20E-08), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=6.7e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=2.513e-17,
                E=5.32e5,
                V=8.0e-6,
                n=3.5,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.6*(1-λ_hydrostatic)), # v0.263
                    η_vp=η_vp,
                    Ψ = Ψ
                )
            )),
        ),
        # SZU material 0
        #       /Air
        SetMaterialParams(;
            Name="Air",
            Phase=2,
            Density=ConstantDensity(; ρ=1.00),
            HeatCapacity=ConstantHeatCapacity(; Cp=1e3*2700), # scale with felsic. sed. rock is 2600 but is too different from 3000 oceanic crust
            Conductivity=ConstantConductivity(; k=2.5),
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+18),)),
         ),

        # SZU material 12
        #       /Mantle_Weak_zone
        #       Shear_Zone_Mantle4_WET_OL_Ranalli1995
        SetMaterialParams(; Name="Mantle_Weak_zone",
            Phase=3, #4, #Making phases contiguous (28 jan, v0.76)
            # Density = PT_Density(; ρ0 = 3.3e3, α = α, β = 0/kbar, T0 = 20C),
            Density = PT_Density(; ρ0 = 3.3e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was ρ0 3200 at 1747 K, α 2.4e-5, β 0
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.73, b=1293.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rock 12: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.20e-08), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=6.7e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=1.9960e-21,
                E=4.7e5,
                V=8.0e-6,
                n=4,
                ),
                DruckerPrager_regularised(;
                    C=1e7, # SZU2019 init.t3c rock 12 (was 1e6 since v0.101)
                    ϕ=asind(0.100*(1-λ_weak)),
                    η_vp=η_vp,
                    Ψ = Ψ
                )
            )),
        ),

        # SZU material 7
        #       Oceanic crust-interface material
        #       /Hydrated_fractured_top_oceanic_crust_Thrust_Interface
        #       /Basalts_WET_QUARTZITE_RANALLI_1995
        SetMaterialParams(; Name="Hydrated_fractured_top_oceanic_crust_Thrust_Interface",
            Phase=4, #5, #Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 3.0e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 3000
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=1.18, b=474.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rock 7: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=0.25e-06), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=2.5e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=5.076142131979696e-18,
                E=1.54e5,
                V=8.0e-6,
                n=2.3,
                ),
                DruckerPrager_regularised(;
                    C=6e6, # SZU2019 init.t3c rock 7 (was 1e6)
                    ϕ=asind(0.5*(1-λ_weak)), # static μs 0.5 (SZU2019 static_fric_mtvw, loadevps_omp.c:1536) × (1 − λ_weak) = 0.025. SZU's geodynamic-phase 0.15 = slip-weakened (1 − 0.7)·0.5 (i2evps_omp.c:105); not used, as Sub2D has no slip-rate weakening
                    η_vp=η_vp,
                    Ψ = Ψ)
            )),
        ),

        # SZU material 8
        #       /Oceanic_Crust_(Gabbro)
        #       /Basic_Crust2_An75_Ranalli1995
        SetMaterialParams(; Name="Oceanic_Crust_(Gabbro)",
            Phase=5, # 6, #Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 3.0e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 3000
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=1.18, b=474.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rock 8: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=0.25e-06), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=2.5e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=2.0833333333333332e-23,
                E=2.38e5,
                V=8.0e-6,
                n=3.2,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.85*(1-λ_weak)),
                    η_vp=η_vp,
                    Ψ = Ψ)
            )),
        ),

        # SZU material 5/6
        #       /Felsic_Crust1
        #       /Felsic_Crust1_WET_QUARTZITE_RANALLI_1995
        SetMaterialParams(; Name="Felsic_Crust1",
            Phase=6, # 7, #Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 2.7e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2700
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 5/6: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=1.00e-06), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=2.5e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=5.076142131979696e-18,
                E=1.54e5,
                V=12e-6,
                n=2.3,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.72*(1-λ_hydrostatic)),
                    η_vp=η_vp,
                    Ψ = Ψ)
            )),
        ),

        # SZU material 3
        #       /Passive_margin_sediments
        #       /Sediments2_WET_QUARTZITE_RANALLI_1995
        SetMaterialParams(; Name="Passive_margin_sediments2",
            Phase=7, # 9,#Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 2.6e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2600
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 3/4: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.00e-06), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=1.0e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=5.076142131979696e-18,
                E=1.54e5,
                V=8e-6,
                n=2.3,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.35*(1-λ_medium)),
                    η_vp=η_vp,
                    Ψ = Ψ)
            )),
            ),
    
        # SZU material 6 (Felsic_Crust2 box, 23–38 km); same properties as phase 6 (rock 5)
        SetMaterialParams(; Name="Felsic_Crust2",
            Phase=8, # v0.435: own phase for visualisation
            Density = PT_Density(; ρ0 = 2.7e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2700
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 5/6: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=1.00e-06), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=2.5e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=5.076142131979696e-18,
                E=1.54e5,
                V=12e-6,
                n=2.3,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.72*(1-λ_hydrostatic)),
                    η_vp=η_vp,
                    Ψ = Ψ)
            )),
        ),

        # SZU material 4 (second passive-margin sediment box); same properties as phase 7 (rock 3)
        SetMaterialParams(; Name="Passive_margin_sediments_rock4",
            Phase=9, # v0.435: own phase for visualisation
            Density = PT_Density(; ρ0 = 2.6e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2600
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 3/4: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.00e-06), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=1.0e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=5.076142131979696e-18,
                E=1.54e5,
                V=8e-6,
                n=2.3,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.35*(1-λ_medium)),
                    η_vp=η_vp,
                    Ψ = Ψ)
            )),
            ),

        # SZU material 9 (Mantle_DRY_1 box, 19.5–70 km); same properties as phase 1 (rock 10)
        SetMaterialParams(; Name="Mantle1_DRY_lithosphere",
            Phase=10, # v0.435: own phase for visualisation
            # Density = PT_Density(; ρ0 = 3.3e3, α = α, β = 0/kbar, T0 = 20C),
            Density = PT_Density(; ρ0 = 3.3e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was ρ0 3200 at 1747 K, α 2.4e-5, β 0
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.73, b=1293.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 9/10: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.20E-08), # W/m3
            CompositeRheology=CompositeRheology((
                ConstantElasticity(; G=6.7e10, ν = ν),
                DislocationCreep(;
                Apparatus=GeoParams.Invariant, # SZU2019 NU0 is per second invariant (A = 1/NU0); the default AxialCompression made creep 3–8x faster
                A=2.513e-17,
                E=5.32e5,
                V=8.0e-6,
                n=3.5,
                ),
                DruckerPrager_regularised(;
                    C=1e7,
                    ϕ=asind(0.6*(1-λ_hydrostatic)), # v0.263
                    η_vp=η_vp,
                    Ψ = Ψ
                )
            )),
        ),
    )
end

function init_rheologies_start()
            # common physical properties
        α = 2.4e-5 # 1 / K
        # lambda λ is Pf/Ps, 0.4 for any hydrostatic material, 0.6 for some and 0.95 for weak materials.
        λ_hydrostatic = 0.4
        λ_medium = 0.6
        λ_weak = 0.95
        ν = 0.45
        Ψ = 0
        η_vp = 1e20
    
        return rheology = (
        # SZU material 10
        #Mantle1_DRY_OL_Ranalli1995
        SetMaterialParams(; Name="Mantle1_DRY_0",
            Phase=1,
            # Density = PT_Density(; ρ0 = 3.3e3, α = α, β = 0/kbar, T0 = 20C),
            Density = PT_Density(; ρ0 = 3.3e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was ρ0 3200 at 1747 K, α 2.4e-5, β 0
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.73, b=1293.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 9/10: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.20E-08), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),
        # SZU material 0
        #       /Air
        SetMaterialParams(;
            Name="Air",
            Phase=2,
            Density=ConstantDensity(; ρ=1.00),
            HeatCapacity=ConstantHeatCapacity(; Cp=1e3*2700), # scale with felsic. sed. rock is 2600 but is too different from 3000 oceanic crust
            Conductivity=ConstantConductivity(; k=2.5),
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
         ),

        # SZU material 12
        #       /Mantle_Weak_zone
        #       Shear_Zone_Mantle4_WET_OL_Ranalli1995
        SetMaterialParams(; Name="Mantle_Weak_zone",
            Phase=3, #4, #Making phases contiguous (28 jan, v0.76)
            # Density = PT_Density(; ρ0 = 3.3e3, α = α, β = 0/kbar, T0 = 20C),
            Density = PT_Density(; ρ0 = 3.3e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was ρ0 3200 at 1747 K, α 2.4e-5, β 0
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.73, b=1293.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rock 12: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.20e-08), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),

        # SZU material 7
        #       Oceanic crust-interface material
        #       /Hydrated_fractured_top_oceanic_crust_Thrust_Interface
        #       /Basalts_WET_QUARTZITE_RANALLI_1995
        SetMaterialParams(; Name="Hydrated_fractured_top_oceanic_crust_Thrust_Interface",
            Phase=4, #5, #Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 3.0e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 3000
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=1.18, b=474.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rock 7: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=0.25e-06), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),

        # SZU material 8
        #       /Oceanic_Crust_(Gabbro)
        #       /Basic_Crust2_An75_Ranalli1995
        SetMaterialParams(; Name="Oceanic_Crust_(Gabbro)",
            Phase=5, # 6, #Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 3.0e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 3000
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=1.18, b=474.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rock 8: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=0.25e-06), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),

        # SZU material 5/6
        #       /Felsic_Crust1
        #       /Felsic_Crust1_WET_QUARTZITE_RANALLI_1995
        SetMaterialParams(; Name="Felsic_Crust1",
            Phase=6, # 7, #Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 2.7e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2700
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 5/6: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=1.00e-06), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),

        # SZU material 3
        #       /Passive_margin_sediments
        #       /Sediments2_WET_QUARTZITE_RANALLI_1995
        SetMaterialParams(; Name="Passive_margin_sediments2",
            Phase=7, # 9,#Making phases contiguous (28 jan, v0.76)
            Density = PT_Density(; ρ0 = 2.6e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2600
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 3/4: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.00e-06), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),
        
        # SZU material 6 (Felsic_Crust2 box, 23–38 km); same properties as phase 6 (rock 5)
        SetMaterialParams(; Name="Felsic_Crust2",
            Phase=8, # v0.435: own phase for visualisation
            Density = PT_Density(; ρ0 = 2.7e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2700
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 5/6: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=1.00e-06), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),

        # SZU material 4 (second passive-margin sediment box); same properties as phase 7 (rock 3)
        SetMaterialParams(; Name="Passive_margin_sediments_rock4",
            Phase=9, # v0.435: own phase for visualisation
            Density = PT_Density(; ρ0 = 2.6e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was constant 2600
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.64, b=807.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 3/4: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.00e-06), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),

        # SZU material 9 (Mantle_DRY_1 box, 19.5–70 km); same properties as phase 1 (rock 10)
        SetMaterialParams(; Name="Mantle1_DRY_lithosphere",
            Phase=10, # v0.435: own phase for visualisation
            # Density = PT_Density(; ρ0 = 3.3e3, α = α, β = 0/kbar, T0 = 20C),
            Density = PT_Density(; ρ0 = 3.3e3, α = 3.0e-5, β = 1.0e-11, T0 = 298.15), # SZU2019 init.t3c: ro(1 - 3e-5 (T - 298.15 K))(1 + 1e-3/kbar P); was ρ0 3200 at 1747 K, α 2.4e-5, β 0
            HeatCapacity=ConstantHeatCapacity(; Cp=1.00e3),
            Conductivity=TP_Conductivity(; a=0.73, b=1293.0, c=77.0, d=4.0e-11), # SZU2019 init.t3c rocks 9/10: k = (kt + kf/(T+77))·exp(kp·P), kp 4e-6/bar = 4e-11/Pa; was constant 2.5
            RadioactiveHeat=ConstantRadioactiveHeat(; H_r=2.20E-08), # W/m3
            CompositeRheology=CompositeRheology((LinearViscous(; η=1.00E+22),)),
        ),
    )
end


function init_phases!(phases, phase_grid, particles, xvi)
    ni = size(phase_grid) .- 1
    return @parallel (@idx ni) _init_phases!(phases, phase_grid, particles.coords, particles.index, xvi)
end

@parallel_indices (I...) function _init_phases!(phases, phase_grid, pcoords::NTuple{N, T}, index, xvi) where {N, T}

    ni = size(phase_grid)
    # particle cell arrays carry one ghost cell per side: grid cell I is particle cell I .+ 1
    Ip = I .+ 1

    for ip in cellaxes(phases)
        # quick escape
        @index(index[ip, Ip...]) == 0 && continue

        pᵢ = ntuple(Val(N)) do i
            @index pcoords[i][ip, Ip...]
        end

        d = Inf # distance to the nearest particle
        particle_phase = -1
        for offi in 0:1, offj in 0:1
            ii = I[1] + offi
            jj = I[2] + offj

            !(ii ≤ ni[1]) && continue
            !(jj ≤ ni[2]) && continue

            xvᵢ = (
                xvi[1][ii],
                xvi[2][jj],
            )
            d_ijk = √(sum((pᵢ[i] - xvᵢ[i])^2 for i in 1:N))
            if d_ijk < d
                d = d_ijk
                particle_phase = phase_grid[ii, jj]
            end
        end
        @index phases[ip, Ip...] = Float64(particle_phase)
    end

    return nothing
end