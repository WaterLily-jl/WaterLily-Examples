using WaterLily
using StaticArrays
using Plots
"""Circle function"""
function circle(L=32;m=6,n=4,Re=80,U=1,T=Float32)
    radius, center = L/2, max(n*L/2,L)
    body = AutoBody((x,t)->√sum(abs2, x .- center) - radius)
    Simulation((m*L,n*L), (U,0), radius; ν=U*radius/Re, body, T)
end

# make the sim
sim = circle(64;m=24,n=16,Re=80,U=1,T=Float32)

# allows logging the pressure solver results
WaterLily.logger("test_psolver")

# intialize
t₀ = sim_time(sim); duration = 1; tstep = 0.1
forces_p = []; forces_ν = []; times = []

# step and plot
anim  = @animate for tᵢ in range(t₀,t₀+duration;step=tstep)
    # update until time tᵢ in the background
    while sim_time(sim) < tᵢ

        # update flow
        sim_step!(sim;remeasure=false)
        push!(times,sim_time(sim))

        # pressure force
        force = -2WaterLily.pressure_force(sim)[1]
        push!(forces_p,force)
        vforce = -2WaterLily.total_force(sim)[1]-force
        push!(forces_ν,vforce)
    end

    # print time step
    println("tU/L=",round(tᵢ,digits=4),",  Δt=",round(sim.clock.Δt,digits=3))
    a = sim.flow.σ;
    @inside a[I] = WaterLily.curl(3,I,sim.flow.u)*sim.L/sim.U
    flood(a[inside(a)],clims=(-10,10), legend=false); body_plot!(sim)
    Plots.contour!(sim.flow.p[inside(a)]',levels=range(-1,1,length=10),
             color=:black,linewidth=0.5,legend=false)
end
gif(anim,"cylinder.gif")

# show the pressure logger
plot_logger("test_psolver")
savefig("psolver.png")

plot(times[4:end],forces_p[4:end]/(2sim.L),label="pressure force")
plot!(times[4:end],forces_ν[4:end]/(2sim.L),label="viscous force")
xlabel!("tU/L"); ylabel!("force/ρU²D")
savefig("forces.png")