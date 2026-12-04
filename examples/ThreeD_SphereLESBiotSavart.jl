using Printf, StaticArrays, CUDA, JLD2, WaterLily, BiotSavartBCs
using WaterLily: sgs!

# Large-eddy simulation of the flow past a sphere at Re=3700 with Biot-Savart boundary conditions.
# Options are given as `--name=value`, for example
#   julia --project examples/ThreeD_SphereLESBiotSavart.jl --p=5 --sgs=false
#   --p=4         resolution: the diameter is 2^(p+1) cells
#   --sgs=true    explicit LES (Smagorinsky model, `cds` convection); false: implicit LES (`quick` convection)
#   --restart=0   time (in CTU) of the saved state to continue from; 0 starts from rest
#   --datadir=... directory of the saved states, `data_p$(p)_sgs` or `data_p$(p)` by default
function option(name, default::T) where T
    i = findfirst(startswith("--$name="), ARGS)
    isnothing(i) && return default
    v = split(ARGS[i], "="; limit=2)[2]
    T <: AbstractString ? String(v) : parse(T, v)
end

# Smagorinsky-Lilly SGS model
smagorinsky(I::CartesianIndex{m}; S, Cs, Δ) where m = (Cs*Δ)^2*sqrt(2sum(S[I,i,j]^2 for i ∈ 1:m, j ∈ 1:m))
# Keyword arguments of `sgs!`: the model, its constants and `S`, a working array holding a tensor for each cell
function sgs_kwargs(sim; Cs=0.17, Δ=√3)
    p = sim.flow.p; T = eltype(p)
    S = similar(p, size(p)..., ndims(p), ndims(p)); S .= 0
    (; νₜ=smagorinsky, S, Cs=T(Cs), Δ=T(Δ))
end

# Sphere of diameter 2R=2^(p+1) cells, centred 1.5R from the inlet of a (7.5R,3R,3R) domain
function sphere(p; Re=3700, U=1, T=Float32, mem=CuArray, λ=cds)
    R = 2^p; m = 3R
    body = AutoBody((x,t)->√sum(abs2,x .- m÷2)-R)
    BiotSimulation((5m÷2,m,m), (U,0,0), 2R; ν=U*2R/Re, body, T, mem, λ)
end

# Metrics
drag_coefficient(sim) = -WaterLily.total_force(sim)[1]/(0.5sim.U^2*π*(sim.L/2)^2) # `total_force` is the force on the fluid
time_average(f, t) = sum(f[2:end].*diff(t))/sum(diff(t))
function recirculation_length(U, L) # from the sphere centre to where the mean velocity on the wake axis changes sign, in diameters
    c = size(U,2)÷2 # the axis is between the cells c and c+1, and the sphere centre is at x=c-1
    u = [sum(U[i,j,k,1] for j ∈ c:c+1, k ∈ c:c+1)/4 for i ∈ axes(U,1)]
    r = c+L÷2+2:length(u)-1 # behind the sphere
    i = r[findfirst(i -> u[i] < 0 ≤ u[i+1], r)]
    (i-2+u[i]/(u[i]-u[i+1])-(c-1))/L # u[i] is at x=i-2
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
# The explicit LES uses the non-dissipative `cds` scheme, so the SGS model is the only grid-scale dissipation;
# the implicit LES relies on the dissipation of `quick`.
function sphere_les(p=4; explicit=true, restart=0, datadir=explicit ? "data_p$(p)_sgs" : "data_p$(p)",
        time_max=300, stats_init=100, stats_interval=0.1, save_interval=50, kwargs...)
    sim = sphere(p; λ=explicit ? cds : quick, kwargs...)
    udf, udf_kwargs = explicit ? (sgs!, sgs_kwargs(sim)) : (nothing, (;))
    println("Sphere LES: p=$p, $(explicit ? "Smagorinsky + cds" : "implicit (quick)"), datadir=$datadir")
    mkpath(datadir)
    restart > 0 && load!(sim; fname=state_files(datadir, p, restart)[1])
    sim_step!(sim, stats_init; remeasure=false, verbose=true, udf, udf_kwargs...)

    meanflow = MeanFlow(sim.flow; uu_stats=true)
    CD, t = eltype(sim.flow.p)[], eltype(sim.flow.p)[]
    restart > 0 && ((CD, t) = load_stats!(datadir, p, restart, meanflow))

    next_save = sim_time(sim) + save_interval
    while sim_time(sim) < time_max
        sim_step!(sim, sim_time(sim)+stats_interval; remeasure=false, udf, udf_kwargs...)
        sim_info(sim)
        WaterLily.update!(meanflow, sim.flow)
        push!(CD, drag_coefficient(sim)); push!(t, sim_time(sim))
        if sim_time(sim) ≥ min(next_save, time_max)
            save_state(datadir, p, sim, meanflow, CD, t)
            next_save += save_interval
        end
    end
    return sim, meanflow, CD, t
end

p, explicit = option("p", 4), option("sgs", true)
datadir = option("datadir", explicit ? "data_p$(p)_sgs" : "data_p$(p)")
sim, meanflow, CD, t = sphere_les(p; explicit, datadir, restart=option("restart", 0))
# DNS of Rodriguez et al. 2011 (https://doi.org/10.1017/jfm.2011.136): CD=0.394
println("▷ ΔT [CTU] = "*@sprintf("%.2f", WaterLily.time(meanflow)*sim.U/sim.L))
println("▷ CD_mean = "*@sprintf("%.3f", time_average(CD, t)))
println("▷ L/D = "*@sprintf("%.2f", recirculation_length(meanflow.U|>Array, sim.L)))

## Visualization (in an interactive session) -------
if isinteractive()
    using GLMakie
    viz!(sim) # 3D
    viz!(sim; d=2) # 2D
    # Run and visualize
    udf, udf_kwargs = explicit ? (sgs!, pairs(sgs_kwargs(sim))) : (nothing, nothing)
    viz!(sim; duration=10, remeasure=false, udf, udf_kwargs)

    # Visualize the meanflow
    viz!(sim, meanflow.U[:,:,:,1]; d=2, levels=20)
    viz!(sim, uu(meanflow)[:,:,:,1,1]; d=2, clims=(0.00552,0.0554), threshhold=1e-5,levels=12) # same contour levels as Rodriguez et al. 2011
end
