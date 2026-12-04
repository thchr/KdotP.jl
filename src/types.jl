"""
    MonomialHamiltonian{D}

## Fields

- `hs   :: Vector{Hermitian{ComplexF64, Matrix{ComplexF64}}}`
- `bᴹ   :: MonomialBasis{D}`
- `cs   :: Vector{Vector{Vector{Float64}}}`

## Description

A `MonomialHamiltonian` `Hᴹ` parameterizes the form of a **k**⋅**p** Hamiltonian of monomial
**k**-dependence of degree ``M =`` `degree(Hᴹ)`:

```math
H^M(\\mathbf{k}) = \\sum_a q_a^M H_a^M(\\mathbf{k})
```

where ``q_a^M`` are free (expansion) coefficients and ``H_a^M(\\mathbf{k})`` are the basis
elements of the allowed **k**⋅**p** Hamiltonian terms of monomial degree ``M``.

A `MonomialHamiltonian` contains the basis elements ``\\{H_a(\\mathbf{k})\\}``, allowing
only monomial terms of degree ``M`` in momentum. In particular, the data structure for the
fixed, **k**-dependent matrices ``H_a(\\mathbrm{k})`` are of the form:

``H_a(\\mathbf{k}) = \\sum_n`` `H.hs[n]` ``\\sum_j`` `H.cs[a][j][n]` ``k_j^M``

with `H` denoting an instance of the type `MonomialHamiltonian` and ``k_j^M`` denoting a
basis element of the monomials of degree `M` (see also [`KdotP.Monomial`](@ref) and
[`KdotP.MonomialBasis`](@ref)).
"""
struct MonomialHamiltonian{D}
    hs   :: Vector{Hermitian{ComplexF64, Matrix{ComplexF64}}}
    bᴹ   :: MonomialBasis{D}
    cs   :: Vector{Vector{Vector{Float64}}} # TODO: change to Vector{Matrix{Float64}}?
end
irdim(H::MonomialHamiltonian) = size(first(H.hs), 1)

"""
    degree(H::MonomialHamiltonian) --> Int

Return the degree of the `H`, i.e., the order or overall exponent of the **k**-polynomial
in `H`.

See also [`degree(::MonomialBasis)`](@ref).
"""
degree(H::MonomialHamiltonian) = degree(H.bᴹ)

"""
    (H::MonomialHamiltonian{D})(k, a::Integer=1, [Hwork])
                                        --> Hermitian{ComplexF64, Matrix{ComplexF64}}

Evaluate the `a`th basis element of `H`, i.e. ``H_a(\\mathbf{k})``, at the **k**-point `k`.

## Workspace
The result is written to, and returned as, the workspace matrix
`Hwork :: Hermitian{ComplexF64, Matrix{ComplexF64}}`, which must be of a size appropriate
for `H` (i.e., `size(Hwork) == (irdim(H), irdim(H))`); supply it to evaluate without
allocating. If not supplied, it is initialized as a zero matrix a size appropriate for `H`.
"""
function (H::MonomialHamiltonian{D})(
    k,
    a::Integer=1,
    Hwork::Hermitian{ComplexF64, Matrix{ComplexF64}} = _init_zero(H)
) where D
    length(k) == D || throw(DimensionMismatch("incompatible dimensions of H and k"))
    fill!(Hwork, zero(eltype(Hwork))) # ensure workspace is zeroed
    return add_hamiltonian!(Hwork, H, k, a)
end

"""
    (H::MonomialHamiltonian{D})(k, qs::AbstractVector{<:Real}, [Hwork])
                                        --> Hermitian{ComplexF64, Matrix{ComplexF64}}

Evaluate the expansion of `H` at **k**-point `k` for the expansion coefficients `qs`.
"""
function (H::MonomialHamiltonian{D})(
    k,
    qs::AbstractVector{<:Real},
    Hwork::Hermitian{ComplexF64, Matrix{ComplexF64}} = _init_zero(H)
) where D
    length(k) == D || throw(DimensionMismatch("incompatible dimensions of H and k"))
    fill!(Hwork, zero(eltype(Hwork))) # ensure workspace is zeroed
    return add_hamiltonian!(Hwork, H, k, qs)
end

_init_zero(H::MonomialHamiltonian) = (N = irdim(H); Hermitian(zeros(ComplexF64, N, N)))

# Add ∑ₙ cₙ(𝐤) `H.hs[n]` to `Hwork`, with cₙ(𝐤) = ∑ⱼ wⱼₙ kⱼᴹ (kⱼᴹ the `j`th monomial): one
# scalar per matrix `H.hs[n]`, so that each is added once. The weights wⱼₙ are
# `H.cs[a][j][n]` for the `a`th basis element, and ∑ₐ `qs[a] * H.cs[a][j][n]` for the
# expansion coefficients `qs`.
function add_hamiltonian!(
    Hwork::Hermitian{ComplexF64, Matrix{ComplexF64}},
    H::MonomialHamiltonian,
    k,
    a_or_qs::Union{Integer, AbstractVector{<:Real}}
)
    for n in eachindex(H.hs)
        c = zero(Float64)
        for j in eachindex(H.bᴹ)
            w = _monomial_weight(H, a_or_qs, j, n)
            iszero(w) || (c += w * H.bᴹ[j](k))
        end
        _add_hermitian_term!(Hwork, c, H.hs[n]) # in-place `Hwork += c * H.hs[n]`
    end
    return Hwork
end
_monomial_weight(H::MonomialHamiltonian, a::Integer, j::Int, n::Int) = H.cs[a][j][n]
function _monomial_weight(H::MonomialHamiltonian, qs::AbstractVector{<:Real}, j::Int, n::Int)
    init = zero(promote_type(Float64, eltype(qs)))
    return sum(a -> qs[a] * H.cs[a][j][n], eachindex(qs); init)
end

# in-place, non-allocating `Hwork += c * Hn` for Hermitian matrices; necessary since 
# `Hwork .+= c .* Hn` does not work for Hermitian matrices
function _add_hermitian_term!(
    Hwork::Hermitian{ComplexF64, Matrix{ComplexF64}},
    c::Real,
    Hn::Hermitian{ComplexF64, Matrix{ComplexF64}}
)
    iszero(c) && return Hwork
    Hwork.uplo == Hn.uplo || throw(ArgumentError("input must have the same `uplo`"))
    parent(Hwork) .+= c .* parent(Hn) # TODO: Could we do better than this?
    return Hwork
end


# ---------------------------------------------------------------------------------------- #
struct HamiltonianExpansion{D, IR <: AbstractLGIrrep{D}} <: AbstractVector{MonomialHamiltonian{D}}
    lgir   :: IR
    Hᴹs    :: Vector{MonomialHamiltonian{D}}
    degree :: Int
end
Base.size(Hs::HamiltonianExpansion) = size(Hs.Hᴹs)
Base.getindex(Hs::HamiltonianExpansion, i::Int) = getindex(Hs.Hᴹs, i)
irdim(Hs::HamiltonianExpansion) = irdim(Hs.lgir)
function Crystalline.isspinful(::Type{<:HamiltonianExpansion{D, IR}}) where {D, IR}
    return isspinful(IR)
end
Crystalline.isspinful(Hs::HamiltonianExpansion) = isspinful(typeof(Hs))

"""
    degree(Hs::HamiltonianExpansion) --> Int

Return the maximum degree of the `MonomialHamiltonian`s contained in `Hs`.

See also [`degree(::MonomialHamiltonian)`](@ref).
"""
degree(Hs::HamiltonianExpansion) = Hs.degree

"""
    (Hs::HamiltonianExpansion{D})(
        k,
        qss::AbstractVector{<:AbstractVector{<:Real}},
        [Hwork]
    ) --> Hermitian{ComplexF64, Matrix{ComplexF64}}

Evaluate the full **k**⋅**p** Hamiltonian of the expansion `Hs` at **k**-point `k`, i.e.,
the sum of `Hs[i](k, qss[i])` over `i`, for the expansion coefficients `qss[i]` of `Hs[i]`.
"""
function (Hs::HamiltonianExpansion{D})(
    k,
    qss::AbstractVector{<:AbstractVector{<:Real}},
    Hwork::Hermitian{ComplexF64, Matrix{ComplexF64}} = _init_zero(first(Hs))
) where D
    length(k) == D || throw(DimensionMismatch("incompatible dimensions of Hs & k"))
    length(Hs) == length(qss) || throw(DimensionMismatch("Hs & qss have incompatible sizes"))
    fill!(Hwork, zero(eltype(Hwork))) # ensure workspace is zeroed
    for (H, qs) in zip(Hs, qss)
        add_hamiltonian!(Hwork, H, k, qs)
    end
    return Hwork
end
