using KdotP
using Test
using Crystalline
using LinearAlgebra

# ---------------------------------------------------------------------------------------- #

@testset "All irreps/coreps have a k⋅p model" begin
    for spinful in (false, true), D in 1:3
        for sgnum in 1:MAX_SGNUM[D]
            lgirsd = lgirreps(sgnum, Val(D); spinful=Val(spinful))
            for timereversal in (false, true)
                for (klab, lgirs) in lgirsd
                    timereversal && (lgirs = realify(lgirs))
                    for lgir in lgirs
                        Hs = kdotp(lgir; timereversal)
                        @test !isempty(only(Hs).cs) # test that some model is identified
                    end
                end
            end
        end
    end
end

# ---------------------------------------------------------------------------------------- #

@testset "k⋅p models behave as functors" begin
    # 3D
    lgir = lgirreps(222,3)["R"][end]
    H = kdotp(lgir)[1]
    k = [.1,.2,-.3]
    @test (.9H(k, 1) - .7H(k,2)) ≈ H(k, [.9,-.7])

    # in place: into a supplied buffer, overwriting its contents
    Hwork = Hermitian(ones(ComplexF64, irdim(H), irdim(H)))
    @test H(k, [.9,-.7], Hwork) === Hwork
    @test Hwork ≈ H(k, [.9,-.7])

    # a full expansion: the sum of its terms; without allocating, given a buffer
    Hs = kdotp(lgir; degree=2)
    qss = [rand(length(H.cs)) for H in Hs]
    @test Hs(k, qss) ≈ sum(H(k, qs) for (H, qs) in zip(Hs, qss))
    evaluate!(Hwork, Hs, k, qss) = Hs(k, qss, Hwork)
    evaluate!(Hwork, Hs, k, qss)
    @test (@allocated evaluate!(Hwork, Hs, k, qss)) == 0
end

# ---------------------------------------------------------------------------------------- #
# Plane group 17, K-point (Dirac cone)

lgirsd = lgirreps(17, Val(2))
lgir = lgirsd["K"][end] # K₃ (a 2D irrep)

Hs = kdotp(lgir)
H = Hs[1]
@test [0 1.0; 1.0 0]      ∈ H.hs # σ₁ must be in H
@test [0 -1.0im; 1.0im 0] ∈ H.hs # σ₂ must be in H
@test H((.1,.2)) isa AbstractMatrix{ComplexF64}

# using PlotlyJS
# kxys = range(-.2, .2, 50)
# Es = [eigvals(H((kx,ky))) for kx in kxys, ky in kxys]
# plot(map(i->PlotlyJS.surface(z=getindex.(Es, i)), 1:irdim(H)))

# ---------------------------------------------------------------------------------------- #

include("antiunitary_corep.jl")
include("weyl.jl")
include("dirac.jl")
include("chern.jl")

# ---------------------------------------------------------------------------------------- #

#=
function pick_lgirrep(sgnum, irlab, timereversal=true)
    lgirsd = lgirreps(sgnum)
    klab = string(first(irlab))
    lgirs = timereversal ? realify(lgirsd[klab]) : lgirsd[klab]
    
    idx = something(findfirst(==(irlab), label.(lgirs)))
    return lgirs[idx]
end

# Space group 222, R-point (6-fold degeneracy)

lgir = pick_lgirrep(222, "R₄", false) # R₄ (a 6D irrep)
H = kdotp(lgir)[1]

using PlotlyJS
kxys = range(-.2, .2, 50)
Es = [eigvals(H((kx,ky,ky), 1)) for kx in kxys, ky in kxys]
plot(map(i->PlotlyJS.surface(z=getindex.(Es, i), surfacecolor=1000*i/N*ones(50^2)'), 1:irdim(H)))

using Brillouin
pts = [-[1,1,1].*.2, [0,0,0], [-1,0,-1]*.2] # from Γ, to R, to X (relative to R)
ks = Brillouin.interpolate(pts, 50)
kdists = Brillouin.cumdists(ks)

Es = [eigvals(H(k, [1,0])) for k in ks]
plot(map(i->PlotlyJS.scatter(x=kdists, y=getindex.(Es, i)), 1:irdim(H)))
=#