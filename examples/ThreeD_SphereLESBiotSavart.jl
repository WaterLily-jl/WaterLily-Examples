using Printf, StaticArrays, CUDA, JLD2, WaterLily, BiotSavartBCs

# Large-eddy simulation of the flow past a sphere at Re=3700 with Biot-Savart boundary conditions.
# Options are given as `--name=value` or `--name value`, for example
#   julia --project examples/ThreeD_SphereLESBiotSavart.jl --p=5 --sgs=wale
#   --p=4              resolution: the diameter is 2^(p+1) cells
#   --sgs=smagorinsky  explicit LES with the `smagorinsky`, `vreman` or `wale` model and `cds_blend`
#                      convection, or `none` for an implicit LES with `quick` convection
#   --restart=0        time (in CTU) of the saved state to continue from; 0 starts from rest
#   --datadir=...      directory of the saved states, `data_p$(p)_$(sgs)` by default
function option(name, default::T) where T
    i = findfirst(a -> a=="--$name" || startswith(a, "--$name="), ARGS)
    isnothing(i) && return default
    v = occursin('=', ARGS[i]) ? split(ARGS[i], "="; limit=2)[2] : ARGS[i+1]
    T <: AbstractString ? String(v) : parse(T, v)
end

# `udf` and its keyword arguments for `sim_step!`: an SGS model of WaterLily with its default constant and filter width `Δ=1`
sgs_model(sgs) = sgs=="none" ? (nothing, (;)) : (sgs!, (; νₜ=getfield(WaterLily, Symbol(sgs))))

# Convection scheme of the explicit LES: non-dissipative `cds` with 10% of `quick`, which removes the grid-scale streaks
# that pure `cds` leaves upstream of the sphere
cds_blend(u,c,d) = (9cds(u,c,d)+quick(u,c,d))/10

# Sphere of diameter 2R=2^(p+1) cells, centred 1.5R from the inlet of a (7.5R,4R,4R) domain.
# A domain narrower than two diameters increases the drag.
function sphere(p; Re=3700, U=1, T=Float32, mem=CuArray, λ=cds_blend)
    R = 2^p; center = SA[3R÷2,2R,2R]
    body = AutoBody((x,t)->√sum(abs2,x-center)-R)
    BiotSimulation((15R÷2,4R,4R), (U,0,0), 2R; ν=U*2R/Re, body, T, mem, λ)
end

# Metrics
drag_coefficient(sim) = -WaterLily.total_force(sim)[1]/(0.5sim.U^2*π*(sim.L/2)^2) # `total_force` is the force on the fluid
time_average(f, t) = sum(f[2:end].*diff(t))/sum(diff(t))
function recirculation_length(U, L) # from the rear of the sphere to where the mean velocity on the wake axis changes sign, in diameters
    c, x₀ = size(U,2)÷2, 3L÷4 # the axis is between the cells c and c+1, and the sphere centre is at x=x₀
    u = [sum(U[i,j,k,1] for j ∈ c:c+1, k ∈ c:c+1)/4 for i ∈ axes(U,1)]
    r = x₀+L÷2+3:length(u)-1 # behind the sphere
    i = r[findfirst(i -> u[i] < 0 ≤ u[i+1], r)]
    (i-2+u[i]/(u[i]-u[i+1])-x₀)/L-1/2 # u[i] is at x=i-2
end

# I/O
state_files(datadir, p, t) = joinpath(datadir, @sprintf("p%i_t%i", p, t)) .* (".jld2", "_meanflow.jld2", "_force.jld2")
function save_state(datadir, p, sim, meanflow, CD, t)
    fsim, fmean, fforce = state_files(datadir, p, floor(sim_time(sim)))
    save!(fsim, sim); save!(fmean, meanflow); jldsave(fforce; CD, t)
    println("Saved: $fsim")
end
function load_stats!(datadir, p, restart, meanflow)
    _, fmean, fforce = state_files(datadir, p, restart)
    load!(meanflow; fname=fmean)
    jldopen(f -> (f["CD"], f["t"]), fforce)
end

# Run until `time_max`. From `stats_init` on, the mean flow and the drag are sampled every `stats_interval` and the state
# is saved every `save_interval` (all in CTU). `restart` is the time of the saved state to continue from; if it is
# `time_max` or later, the saved results are only loaded.
# The explicit LES uses `cds_blend`, and the implicit LES relies on the dissipation of `quick`.
function sphere_les(p=4; sgs="smagorinsky", restart=0, datadir="data_p$(p)_$(sgs)",
        time_max=300, stats_init=100, stats_interval=0.1, save_interval=50, kwargs...)
    sim = sphere(p; λ=sgs=="none" ? quick : cds_blend, kwargs...)
    udf, udf_kwargs = sgs_model(sgs)
    println("Sphere LES: p=$p, sgs=$sgs, datadir=$datadir")
    mkpath(datadir)
    restart > 0 && load!(sim; fname=state_files(datadir, p, restart)[1])
    sim_step!(sim, stats_init; remeasure=false, verbose=true, udf, udf_kwargs...)

    meanflow = MeanFlow(sim; uu_stats=true)
    CD, t = eltype(sim.flow.p)[], eltype(sim.flow.p)[]
    restart > 0 && ((CD, t) = load_stats!(datadir, p, restart, meanflow))

    next_save = sim_time(sim) + save_interval
    while sim_time(sim) < time_max
        sim_step!(sim, sim_time(sim)+stats_interval; remeasure=false, udf, udf_kwargs...)
        sim_info(sim)
        WaterLily.update!(meanflow, sim)
        push!(CD, drag_coefficient(sim)); push!(t, sim_time(sim))
        if sim_time(sim) ≥ min(next_save, time_max)
            save_state(datadir, p, sim, meanflow, CD, t)
            next_save += save_interval
        end
    end
    return sim, meanflow, CD, t
end

options = ("p", "sgs", "restart", "datadir")
for a in filter(startswith("--"), ARGS)
    first(split(a[3:end], "=")) ∈ options || error("unknown option $a, the options are --", join(options, ", --"))
end
p, sgs = option("p", 4), option("sgs", "smagorinsky")
sim, meanflow, CD, t = sphere_les(p; sgs, datadir=option("datadir", "data_p$(p)_$(sgs)"), restart=option("restart", 0))
# DNS of Rodriguez et al. 2011 (https://doi.org/10.1017/jfm.2011.136): CD=0.394, L/D=2.28
println("▷ ΔT [CTU] = "*@sprintf("%.2f", WaterLily.time(meanflow)*sim.U/sim.L))
println("▷ CD_mean = "*@sprintf("%.3f", time_average(CD, t)))
println("▷ L/D = "*@sprintf("%.2f", recirculation_length(meanflow.U|>Array, sim.L)))

## Visualization (in an interactive session) -------
if isinteractive()
    using GLMakie
    viz!(sim) # 3D
    viz!(sim; d=2) # 2D
    # Run and visualize
    udf, udf_kwargs = sgs_model(sgs)
    viz!(sim; duration=10, remeasure=false, udf, udf_kwargs=pairs(udf_kwargs))

    # Visualize the meanflow
    viz!(sim, meanflow.U[:,:,:,1]; d=2, levels=20)
    viz!(sim, uu(meanflow)[:,:,:,1,1]; d=2, clims=(0.00552,0.0554), threshhold=1e-5,levels=12) # same contour levels as Rodriguez et al. 2011
end
