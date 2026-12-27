using WaterLily,GLMakie,Pathlines

function rings(R; Re=4000, U=1, n=8, ε=0.1, T=Float32, mem=Array)
    U,ε = T(U),T(ε)
    # A puff of fluid with an n-lobed edge moving towards the z=0 wall.
    # The symmetry walls mirror it into two rings colliding head-on.
    function u0(i,xyz)
        x,y,z = xyz
        edge = R*(1+ε*cos(n*atan(y,x)))
        i==3 && √(x^2+y^2) < edge && abs(z-2.5R) < R/2 && return -U
        return zero(U)
    end
    Simulation((6R,6R,3R), (0,0,0), R; U, u0, ν=U*R/Re, T, mem)
end

# using CUDA
sim = rings(2^5)#; mem=CuArray)

# pathlines of the octant mirrored into the full collision
viz!(sim; duration=32, step=0.05, sym=(1,1,1), N=60_000, K=16, linewidth=2,
     colormap=:inferno, colorrange=(0,0.25), elevation=π/10, video="rings.mp4")
