# Time-reversal for little group irreps: the unitary part Γ of the antiunitary element 𝒯g₀
# of the gray little group, for spinless (`LGIrrep`) and spinful (`DLGIrrep`) irreps.
# NB: This file is meant to be upstreamed to Crystalline.jl (to sit alongside the point and
#     site group methods of `timereversal_unitary` in `src/irreps_physical_reality.jl`);
#     until then, it is defined here as `_timereversal_unitary` (to avoid type piracy; to be
#     renamed `timereversal_unitary` upstream), and uses Crystalline internals to keep the
#     move simple.

## --------------------------------------------------------------------------------------- #
# IMPLEMENTATION NOTES / THEORY

#=
**Time-reversal in the gray little group**
Time-reversal 𝒯 maps 𝐤 to -𝐤. Hence 𝒯 is itself an element of the gray little group M(𝐤)
of 𝐤 only if 𝐤 ≡ -𝐤 (i.e., at time-reversal invariant momenta); more generally, the
antiunitary elements of M(𝐤) are of the form 𝒯g₀ with g₀ an element of the space group
with g₀𝐤 ≡ -𝐤 (and exist only if -𝐤 is in the star of 𝐤). We consider the unitary part Γ
of the corep of 𝒯g₀, i.e., D(𝒯g₀) = ΓK with K denoting complex conjugation. Note that it is
not possible to obtain Γ from separate corep matrices of 𝒯 and g₀, since, unless 𝐤 ≡ -𝐤
and g₀ = 1, neither 𝒯 nor g₀ are elements of M(𝐤). By default, g₀ = 1 is picked if
possible (cf. `minus_k_operation`), so that Γ is the unitary part of 𝒯 itself at
time-reversal invariant momenta.

**The defining relations of Γ**
The corep matrices of an antiunitary element B and of any element S of a magnetic group
compose as D(B)D*(S) = D(BS) [Bradley & Cracknell, Eqs. (7.3.19c,d)], since B acts as
D(B)K. With B = 𝒯g₀ and S = g ∈ G(𝐤), and since 𝒯 commutes with g and g₀:
   Γ D*(g) = D(𝒯g₀g) = D(g₀gg₀⁻¹ ⋅ 𝒯g₀) = D(g₀gg₀⁻¹) Γ,
i.e.,
   Γ D*(g) Γ⁻¹ = D(g₀gg₀⁻¹)    ∀g ∈ G(𝐤).                                            (I)
This differs from Eq. (S58) of Bradlyn et al., Science (2016) by a complex conjugation; see
the footnote [¹] below. Additionally, B = S = 𝒯g₀ gives
   Γ Γ* = D((𝒯g₀)²) = D(𝒯²g₀²),                                                     (II)
with 𝒯² = 1 for spinless irreps and 𝒯² = Ē for spinful irreps (𝒯 commutes with every
operation, including those of the double group). Since Ē is represented by -𝟙,
D(𝒯²g₀²) = ±D(g₀²).

**Finding Γ**
Relation (I) is linear in Γ, but alone determines Γ up to a scalar only if D is irreducible.
This is not so for coreps glued together by `realify` (which are reducible as
representations of the unitary little group G(𝐤)), and (I) then leaves a multidimensional
space of solutions. Relation (II) fixes the remaining freedom, but is not linear in Γ (and
was previously imposed by numerical optimization). However, since the Γ we seek is unitary,
(Γ*)⁻¹ = Γᵀ, and (II) is then equivalent to the linear condition
   Γ = D(𝒯²g₀²) Γᵀ,                                                                 (II′)
a "twisted" transpose symmetry. NB: this does not assume that the solutions of the linear
equations (I) and (II′) are unitary; rather, it uses that the sought Γ is unitary to show
that Γ is among those solutions. If the solutions form a one-dimensional space, every
solution is hence of the form cΓ for some scalar c: and while cΓ is not unitary unless
|c| = 1, it is made so by rescaling (`mapto_canonical_unitary`), which also leaves (I) and
(II) intact. Conversely, if the space were larger, a solution of (I) and (II′) need not be a
multiple of a unitary matrix, nor obey (II); `find_twisted_intertwiner` then throws an
error. In practice, the space is one-dimensional for every corep (as can be shown by Schur's
lemma, case by case for the three kinds of coreps [Bradley & Cracknell, Sec. 7.3]; and as
is verified in tests).

Crystalline.jl's `timereversal_unitary` (for point and site group irreps) obtains Γ in the
same way, as the intertwiner of D* and D under (I) and (II′) with g₀ = 1. There,
D(𝒯²g₀²) = ±𝟙, and (II′) is the constraint that Γ is symmetric (spinless) or antisymmetric
(spinful), cf. `find_intertwiner(conj.(Xs), Xs; transpose_symmetry = ±1)` in
`_real_matrices` and `_spinful_canonical_matrices`. For g₀ ≠ 1, D(𝒯²g₀²) is generally not
±𝟙, and (II′) is imposed by `find_twisted_intertwiner` below.
Unlike Crystalline's `timereversal_unitary`, however, we do not go on to transform the
irrep to a basis where Γ takes a canonical form (𝟙 or J, cf. `physical_realify`): for
g₀ ≠ 1, Γ is not a fixed matrix, but varies with the irrep (and with 𝐤, via the
translation phases in D(𝒯²g₀²)). Instead, Γ is returned in the basis of the provided irrep.

---
[¹] Eq. (S58) of Bradlyn et al., Science (2016) states that D(𝒯g₀) must obey:
   D(𝒯g₀) D(gᵢ) D(𝒯g₀ )⁻¹  =  D*(g₀gᵢg₀⁻¹)
However, trying to derive this, I get a different answer. In particular, the unitary part
D(B) of a corep associated with an antiunitary operation B, should act on the unitary part
of a corep associated with any operation S of a magnetic space group like so:
   D(B)D*(S) = D(BS)                   [cf. Eq. (7.3.19cd) of Bradley & Cracknell]    (A)
since B "acts" as D(B)K with K denoting complex conjugation. Conversely, for R denoting
any unitary operation in the group:
   D(R)D(S) = D(RS)                    [cf. Eq. (7.3.19ab) of Bradley & Cracknell]    (B)
Then, we first choose consider D(R)D(S), choosing
   R = gᵢ   and  S = 𝒯g₀⁻¹
Such that:
   D(R)D(S) = D(gᵢ)D(𝒯g₀⁻¹) = D(gᵢ)[D(𝒯g₀)⁻¹]* = D(gᵢ𝒯g₀⁻¹)                           (C)
where the second equality sign follows from the rule D(B⁻¹) = [D(B)⁻¹]*, which follows
from (A) with S=B⁻¹.
Then, inserting (C) into (A) with B = 𝒯g₀ and S = gᵢ𝒯g₀⁻¹, we get:
   D(𝒯g₀)D*(gᵢ𝒯g₀⁻¹) = D(𝒯g₀)[D(gᵢ)[D(𝒯g₀)⁻¹]*]* = D(𝒯g₀)D*(gᵢ)D(𝒯g₀)⁻¹
                     = D(𝒯g₀gᵢ𝒯g₀⁻¹) = D(g₀gᵢg₀⁻¹)    [since 𝒯 commutes with gᵢ, g₀]
This would then require that:
   D(𝒯g₀) D*(gᵢ) D(𝒯g₀)⁻¹ = D(g₀gᵢg₀⁻¹),
i.e., Eq. (I), which, if we conjugate, gives:
   D*(𝒯g₀) D(gᵢ) D*(𝒯g₀)⁻¹ = D*(g₀gᵢg₀⁻¹)
So that there is a conjugation-difference between Bradlyn's Eq. (S58) and our derivation
of the unitary part of D(𝒯g₀): i.e., Eq. (S58) holds for D*(𝒯g₀) rather than D(𝒯g₀), as
would follow from the convention that the antiunitary operation acts as KD(𝒯g₀) rather than
as D(𝒯g₀)K. In testing, I found that Bradlyn's Eq. (S58) mostly works (the two agree
whenever D(𝒯g₀) is real up to a phase), but causes trouble for three LGIrreps, namely the
P₁ irrep of ⋕109 and (P₁,P₂) irreps of ⋕141. Hence, **we go with Eq. (I)**.
=#

## --------------------------------------------------------------------------------------- #
# IMPLEMENTATION

"""
    _timereversal_unitary(
        lgir::AbstractLGIrrep,
        g₀::AbstractOperation = minus_k_operation(lgir),
        αβγ::Union{AbstractVector{<:Real}, Nothing} = nothing
    ) --> Matrix{ComplexF64}

Return the unitary part `Γ` of the antiunitary operation `𝒯g₀ = ΓK` of the gray little group
of `lgir`, with `K` denoting complex conjugation, `𝒯` denoting time-reversal, and `g₀` an
operation of the space group that maps the **k**-point of `lgir` to minus itself (modulo a
reciprocal lattice vector). `Γ` is given in the basis of `lgir`, evaluated at `αβγ`.

By default, `g₀` is the operation returned by [`minus_k_operation`](@ref): the identity if
the **k**-point of `lgir` is a time-reversal invariant momentum (so that `Γ` is the unitary
part of time-reversal itself), and otherwise the first operation of the space group (in
the order of `spacegroup`) that maps **k** to -**k**. If no such operation exists,
time-reversal is not an element of the gray little group, and an error is thrown. Note that
`Γ` depends on the choice of `g₀`; to evaluate at a choice of `αβγ`, `g₀` must be
provided explicitly.

`Γ` obeys `Γ*conj(D(g))*Γ' ≈ D(g₀gg₀⁻¹)` for every `g` in the little group (with `D(g)`
denoting the matrix of `g` in `lgir(αβγ)`) and `Γ*conj(Γ) ≈ D((𝒯g₀)²)`, with
`(𝒯g₀)² = Ēg₀²` for spinful irreps (Ē represented by `-𝟙`), and `g₀²` otherwise. `Γ` is
determined up to an overall phase, which is fixed by requiring `det(Γ) = 1`.

The input irrep must be one that `realify` leaves unchanged: i.e., either an irrep that has
already been glued together with its time-reversal partner (`iscorep(lgir) = true`) or one
whose `Reality` type requires no gluing (`REAL` for spinless irreps, `PSEUDOREAL` for
spinful ones).
"""
function _timereversal_unitary(
    lgir::AbstractLGIrrep{D},
    g₀::Union{AbstractOperation{D}, Nothing} = minus_k_operation(lgir),
    αβγ::Union{AbstractVector{<:Real}, Nothing} = nothing
) where D
    lg = group(lgir)
    kv = position(lg)
    if isnothing(g₀)
        error(lazy"no operation maps the k-point of $(label(lgir)) to minus itself: time-reversal is not an element of its gray little group")
    elseif !isapprox(g₀*kv, -kv, centering(lg))
        error(lazy"the provided operation g₀ = $(seitz(g₀)) does not map the k-point of $(label(lgir)) to minus itself")
    end
    if !Crystalline.iscorep(lgir)
        # the input must be an irrep that `realify` leaves alone (cf. `physical_realify`)
        r_untouched = isspinful(lgir) ? PSEUDOREAL : REAL
        if reality(lgir) ≠ r_untouched
            error(lazy"cannot find the unitary part of time-reversal for a $(reality(lgir)) irrep that is not already a corep: pass the input through `realify` first")
        end
    end

    Xs = lgir(αβγ)                                       # D(g)
    Ys = trs_transformed_irreps(Xs, lg, g₀, αβγ)         # D(g₀gg₀⁻¹)
    # (𝒯g₀)² = 𝒯²g₀², since 𝒯 commutes with g₀; here, 𝒯² is the identity for spinless
    # irreps, but Ē (a 2π rotation) for spinful irreps (see `timereversal_squared`)
    𝒯²g₀² = compose(timereversal_squared(g₀), compose(g₀, g₀, #=modτ=#false), #=modτ=#false)
    D_𝒯²g₀² = irrep_matrix(𝒯²g₀², Xs, lg, αβγ)          # D((𝒯g₀)²) = D(𝒯²g₀²)

    # NB: `map(conj, Xs)` rather than `conj.(Xs)`, which does not infer (as of Julia 1.13)
    U = find_twisted_intertwiner(map(conj, Xs), Ys; transpose_symmetry = D_𝒯²g₀²)
    Γ = Crystalline.mapto_canonical_unitary(U) # U = cΓ, c a scalar: rescale to unitary
    Γ*conj(Γ) ≈ D_𝒯²g₀² || error("Γ does not fulfil ΓΓ* = D((𝒯g₀)²)")
    if !all(((X, Y),) -> Γ*conj(X)*Γ' ≈ Y, zip(Xs, Ys))
        error("Γ does not map the conjugated matrices onto their g₀-conjugated counterparts")
    end

    return Γ
end

# the operation 𝒯², for 𝒯 denoting time-reversal, as an operation of the same type as `op`:
# the identity for spinless operations, and Ē (the barred identity, i.e., a 2π rotation,
# represented by `-𝟙` in spinful irreps) for spinful operations
timereversal_squared(::SymOperation{D}) where D = one(SymOperation{D})
function timereversal_squared(::DSymOperation{D}) where D
    return DSymOperation{D}(one(SymOperation{D}), -one(SU2))
end

"""
    minus_k_operation(lg::AbstractLittleGroup)    --> Union{AbstractOperation, Nothing}
    minus_k_operation(lgir::AbstractLGIrrep)      --> Union{AbstractOperation, Nothing}

Return an operation g₀ of the space group of the little group `lg` (or of the little group
of `lgir`) that maps its **k**-point to minus itself, modulo a reciprocal lattice vector,
i.e., with g₀**k** ≡ -**k**. If no such operation exists, return `nothing`.

The identity is returned if **k** ≡ -**k**, i.e., at time-reversal invariant momenta;
otherwise, the first such operation of the space group (in the order of `spacegroup`) is
returned. For a spinful (double) little group, g₀ is an operation of the double space group.

Technically, 𝒯g₀, with 𝒯 denoting time-reversal, is a coset representative of the
antiunitary coset of the gray little group M(**k**) = G(**k**) + 𝒯g₀G(**k**), with G(**k**)
the (unitary) little group.
"""
function minus_k_operation(lg::AbstractLittleGroup{D}) where D
    # TODO: upstream to Crystalline alongside `timereversal_unitary`, using it also in
    #       `realify(::AbstractVector{<:AbstractLGIrrep})`, which finds this operation
    #       (as `g₋`) inline
    sg = spacegroup(num(lg), Val(D); spinful=Val(isspinful(lg)))
    cntr = centering(sg)
    kv = position(lg)
    g₀_idx = findfirst(g -> isapprox(g*kv, -kv, cntr), sg) # NB: identity is first in `sg`
    return isnothing(g₀_idx) ? nothing : sg[g₀_idx]
end
minus_k_operation(lgir::AbstractLGIrrep) = minus_k_operation(group(lgir))

# Find the intertwiner `U` with `U*froms[i] = tos[i]*U ∀i` which, additionally, obeys the
# "twisted" transpose symmetry `U = transpose_symmetry*Uᵀ`. Generalizes
# `Crystalline.find_intertwiner`, whose `transpose_symmetry = ±1` is the special case
# `transpose_symmetry = ±𝟙`, and follows the same implementation. Errors if there is more
# than one choice of intertwiner, up to a scalar.
# TODO: upstream as the `transpose_symmetry::AbstractMatrix` case of `find_intertwiner` in
#       Crystalline (i.e., `transpose_symmetry::Union{Int, AbstractMatrix}`); callers with
#       `transpose_symmetry = ±𝟙` could then pass `±1` instead
function find_twisted_intertwiner(
    froms::AbstractVector{<:AbstractMatrix},
    tos::AbstractVector{<:AbstractMatrix};
    transpose_symmetry::AbstractMatrix
)
    N = LinearAlgebra.checksquare(first(froms))
    M = length(froms)
    if (!all(X->LinearAlgebra.checksquare(X)==N, froms) ||
        !all(Y->LinearAlgebra.checksquare(Y)==N, tos) || length(tos) ≠ M ||
        LinearAlgebra.checksquare(transpose_symmetry) ≠ N)
        error("`froms`, `tos`, & `transpose_symmetry` matrices are not square, or not of compatible sizes or lengths")
    end

    # enforce that U*froms[i] - tos[i]*U = 0 ∀i; i.e., `∑ₖ Uᵢₖ froms[i]ₖⱼ - tos[i]ᵢₖ Uₖⱼ = 0`
    # for the element `Uᵢⱼ`, which is the `(i-1)*N + j`th entry of the vectorized `U` (cf.
    # the `permutedims(reshape(...))` below). As a matrix acting on the vectorized `U`, this
    # is `𝟙 ⊗ froms[i]ᵀ - tos[i] ⊗ 𝟙`; but the Kronecker products with `𝟙` only place the
    # elements of `froms[i]` and `tos[i]`, so we write them out (cf. the construction of `J`
    # in Crystalline's `timereversal_unitary`)
    # TODO: `Crystalline.find_intertwiner` builds these rows via generic `kron`s with `I(N)`;
    #       it could adopt the explicit construction as well
    N² = N^2
    T = promote_type(eltype(first(froms)), eltype(first(tos)), eltype(transpose_symmetry))
    Q = zeros(T, M*N², N²)
    for (m, (X, Y)) in enumerate(zip(froms, tos))
        # below is `Q[(m-1)*N²+(1:N²), :] = I(N) ⊗ transpose(X) - Y ⊗ I(N)` w/o allocs.
        for i in 1:N
            for j in 1:N
                r = (m-1)*N² + (i-1)*N + j # row of the (i,j) element of `U*X - Y*U`
                for k in 1:N
                    Q[r, (i-1)*N + k] += X[k, j] # (U*X)ᵢⱼ = ∑ₖ Uᵢₖ Xₖⱼ
                    Q[r, (k-1)*N + j] -= Y[i, k] # (Y*U)ᵢⱼ = ∑ₖ Yᵢₖ Uₖⱼ
                end
            end
        end
    end

    # remove zero-rows from Q for performance and numerical stability
    vs = Vector{Vector{T}}()
    for q in eachrow(Q)
        norm(q) < Crystalline.DEFAULT_ATOL || push!(vs, q)
    end

    # enforce that U - P*Uᵀ = 0, with P = `transpose_symmetry`, i.e., that
    # `Uᵢⱼ - ∑ₖ Pᵢₖ Uⱼₖ = 0`; the element `Uᵢⱼ` is the `(i-1)*N + j`th entry of the
    # vectorized `U` (cf. the `permutedims(reshape(...))` below). For unitary `U`, this is
    # equivalent to `U*conj(U) = P` (since `conj(U) = inv(Uᵀ)`), which is not linear in `U`;
    # we use it with P = D((𝒯g₀)²) to impose the latter (cf. theory notes, (II) & (II′))
    P = transpose_symmetry
    S = zeros(T, N², N²)
    for i in 1:N, j in 1:N
        r = (i-1)*N + j
        S[r, r] += 1
        for k in 1:N
            S[r, (j-1)*N + k] -= P[i,k]
        end
    end
    for s in eachrow(S)
        norm(s) < Crystalline.DEFAULT_ATOL || push!(vs, s)
    end
    if isempty(vs) # if there were no constraints; e.g., already real 1D irrep (with P = 1)
        return Matrix{T}(I(N))
    end
    C = stack(vs; dims=1)

    # finally, to find a matrix `U` which obeys these constraints, we solve for the
    # nullspace of `C` (NB: the resulting `U` might not yet be unitary (but can become so))
    Uv = nullspace(C, atol=1e-10)
    if size(Uv, 2) ≠ 1
        error(lazy"failed to determine a unique intertwiner: nullspace dimension is $(size(Uv, 2)), not 1")
    end
    return permutedims(reshape(Uv[:,1], N, N))
end

# compute right-hand-side of Γ D*(gᵢ) Γ⁻¹ = D(g₀gᵢg₀⁻¹) without knowing Γ, via the input
# `Zs[i]` = D(gᵢ)
# NB: `realify(::AbstractVector{<:AbstractLGIrrep})` computes the analogous characters of
#     g₋⁻¹gg₋ inline, when searching for complex partners
function trs_transformed_irreps(
    Zs::AbstractVector{<:AbstractMatrix},
    lg::AbstractLittleGroup{D},
    g₀::AbstractOperation{D},
    αβγ::Union{AbstractVector{<:Real}, Nothing} = nothing
) where D
    g₀⁻¹ = inv(g₀)
    return map(lg) do gᵢ
        g₀gᵢg₀⁻¹ = compose(g₀, compose(gᵢ, g₀⁻¹, #=modτ=#false), #=modτ=#false)
        irrep_matrix(g₀gᵢg₀⁻¹, Zs, lg, αβγ)
    end
end

# the irrep matrix D(op) of an operation `op` that is equivalent to an operation of `lg`,
# given the irrep matrices `Zs` of `lg`'s operations (including the translation phase)
# TODO: upstream to Crystalline as a functor method `lgir(op, αβγ)`, evaluating an
#       `AbstractLGIrrep` at an operation `op` equivalent to one in its little group (the
#       name `irrep_matrix` is internal only, and should not be transferred), and use it
#       in `realify` and `calc_reality`, which repeat the `findequiv` + phase logic inline
function irrep_matrix(
    op::AbstractOperation{D},
    Zs::AbstractVector{<:AbstractMatrix},
    lg::AbstractLittleGroup{D},
    αβγ::Union{AbstractVector{<:Real}, Nothing} = nothing
) where D
    idx, Δw = something(Crystalline.findequiv(op, operations(lg), centering(lg)))
    kv = position(lg)(αβγ)
    return Zs[idx] * cispi(2*dot(kv, Δw))
end
