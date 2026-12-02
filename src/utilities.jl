@doc raw"""
    Base.ndims(unit_cell::UnitCell{D}) where {D}

    Base.ndims(lattice::Lattice{D}) where {D}

    Base.ndims(bond::Bond{D}) where {D}

Return the spatial dimensions of a [`UnitCell`](@ref), [`Lattice`](@ref) or [`Bond`](@ref).
"""
Base.ndims(unit_cell::UnitCell{D}) where {D} = D
Base.ndims(lattice::Lattice{D}) where {D} = D
Base.ndims(bond::Bond{D}) where {D} = D

@doc raw"""
    norbits(unit_cell::UnitCell)

Return the number of orbitals in a unit cell.
"""
norbits(unit_cell::UnitCell) = unit_cell.n

@doc raw"""
    nsites(unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    nsites(; unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

Return the total number of sites/orbitals in a finite lattice.
"""
nsites(unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D} = unit_cell.n * lattice.N
nsites(; unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D} = nsites(unit_cell, lattice)


"""
    valid_site(s::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    valid_site(; s, unit_cell, lattice) = valid_site(s, unit_cell, lattice)

Return whether `s` is a valid site index.
"""
function valid_site(s::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    N = nsites(unit_cell, lattice)
    return 0 < s <= N
end

valid_site(; s, unit_cell, lattice) = valid_site(s, unit_cell, lattice)

"""
    site_to_unitcell(s::Int, unit_cell::UnitCell)

Return the unit cell `u` containing lattice site `s`.
"""
function site_to_unitcell(s::Int, unit_cell::UnitCell)

    return (s-1) ÷ unit_cell.n + 1 
end

site_to_unitcell(; s, unit_cell) = site_to_unitcell(s, unit_cell)


"""
    site_to_orbital(s::Int, unit_cell::UnitCell)

Return the orbtial species of site `s`.
"""
function site_to_orbital(s::Int, unit_cell::UnitCell)

    return mod1(s, unit_cell.n)
end


"""
    site_to_loc!(l::AbstractVector{Int}, s::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    site_to_loc!(; l::AbstractVector{Int}, s::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

For a given site `s` in the lattice, calculate the location `l` of the unit cell it is in
and return the orbital species `o` of the site.
"""
function site_to_loc!(l::AbstractVector{Int}, s::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    o = site_to_orbital(s, unit_cell)
    u = site_to_unitcell(s, unit_cell)
    unitcell_to_loc!(l, u, lattice)
    return o
end

site_to_loc!(; l::AbstractVector{Int}, s::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D} = site_to_loc!(l, s, unit_cell, lattice)

"""
    site_to_loc(s::Int, unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}

For a given site `s` in the lattice, return the location `l` of the unit cell it is in
and the orbital species `o`.
"""
function site_to_loc(s::Int, unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}

    l = zeros(Int, D)
    o = site_to_loc!(l, s, unit_cell, lattice)
    return (SVector{D,Int}(l), o)
end

site_to_loc(; s, unit_cell, lattice) = site_to_loc(s, unit_cell, lattice)


"""
    loc_to_site(l, o::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

Given a unit cell location `l` and orbital species `o`, return the corresponding
site `s` in the lattice. If the location is not valid owing to open boundary conditions
then return `s = 0`.
"""
function loc_to_site(l, o::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}
    
    if valid_loc(l, lattice)
        u = loc_to_unitcell(l, lattice)
        s = loc_to_site(u, o, unit_cell)
    else
        s = 0
    end
    
    return s
end

"""
    loc_to_site(u::Int, o::Int, unit_cell::UnitCell{D}) where {D}

Given a unit cell index `u` and orbital `o`, return the correspond site `s`.
"""
function loc_to_site(u::Int, o::Int, unit_cell::UnitCell{D}) where {D}

    (; n) = unit_cell
    s = n * (u-1) + o
    return s
end


"""
    site_to_site(s::Int, Δl, o::Int, unit_cell::UnitCell, lattice::Lattice)

Given an initial site `s`, and a displacement in unit cells `Δl` and a terminating orbital
species `o`, return the resulting site `s′` in the lattice. If the displacement is
not allowed as a result of open boundary conditions, then  `s′=0` is returned.

!!! warning
    This function uses `lattice.lvec` as scratch space, so it is not safe to call concurrently
    on the same `lattice` from multiple threads. Give each thread its own `Lattice` instead.
"""
function site_to_site(s::Int, Δl, o::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    l = lattice.lvec

    # get unit cell location containing s₁
    o′ = site_to_loc!(l, s, unit_cell, lattice)

    # displace unit cell location
    @. l += Δl

    # apply periodic boundary conditions
    pbc!(l, lattice)

    # get final site
    s′ = loc_to_site(l, o, unit_cell, lattice)

    return s′
end

site_to_site(; s₁, Δl, o₂, unit_cell, lattice) = site_to_site(s₁, Δl, o₂, unit_cell, lattice)


"""
    simplify!(Δl::AbstractVector{Int}, lattice::Lattice{D}) where {D}

Simplify displacement `Δl` so that it is as short as possible accounting
for periodic boundary conditions where necessary.

In each periodic direction `d` the displacement is mapped into the range `(-L[d]/2, L[d]/2]`.
When `L[d]` is even, a displacement of half the lattice is therefore always returned as `+L[d]/2`.
Displacements in open directions are left unchanged.
"""
function simplify!(Δl::AbstractVector{Int}, lattice::Lattice{D}) where {D}

    (; L, periodic) = lattice

    # map each periodic direction into (-L/2, L/2]
    @inbounds for d in eachindex(Δl)
        if periodic[d]
            Δl[d] = mod(Δl[d], L[d])
            if 2*Δl[d] > L[d]
                Δl[d] -= L[d]
            end
        end
    end

    return nothing
end

simplify!(; Δl, lattice) = simplify!(Δl, lattice)

"""
    simplify(bond::Bond{D}, lattice::Lattice{D}) where {D}

Simplify a bond so that the displacement is the shortest possible accounting
for periodic boundary conditions where necessary, returning the new bond.
"""
function simplify(bond::Bond{D}, lattice::Lattice{D}) where {D}

    Δl = zeros(Int, D)
    copyto!(Δl, bond.displacement)
    simplify!(Δl, lattice)

    return Bond(bond.orbitals, Δl)
end

simplify(; bond, lattice) = simplify(bond, lattice)


"""
    function sites_to_displacement!(Δl::AbstractVector{Int}, s::Int, s′::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

When getting displaced from site `s` to `s′`, calculate the corresponding displacement in unit cells `Δl`.

!!! warning
    This function uses `lattice.lvec` as scratch space, so it is not safe to call concurrently
    on the same `lattice` from multiple threads. Give each thread its own `Lattice` instead.
"""
function sites_to_displacement!(Δl::AbstractVector{Int}, s::Int, s′::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    # calculate displacement in unit cells
    l = lattice.lvec
    l′ = Δl
    site_to_loc!(l, s, unit_cell, lattice)
    site_to_loc!(l′, s′, unit_cell, lattice)
    @. Δl = l′ - l

    # simplify the displacement
    simplify!(Δl, lattice)

    return nothing
end

sites_to_displacement!(; Δl, s, s′, unit_cell, lattice) = sites_to_displacement!(Δl, s, s′, unit_cell, lattice)


"""
    function sites_to_displacement(s::Int, s′::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

When getting displaced from site `s` to `s′`, return the corresponding displacement in unit cells `Δl::MVector{D,Int}`.
"""
function sites_to_displacement(s::Int, s′::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    Δl = MVector{D,Int}(undef)
    sites_to_displacement!(Δl, s, s′, unit_cell, lattice)

    return Δl
end

sites_to_displacement(; s, s′, unit_cell, lattice) = sites_to_displacement(s, s′, unit_cell, lattice)


"""
    sites_to_bond(s::Int, s′::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

Return the [`Bond`](@ref) associated with getting displaced from site `s` to `s′`. 
"""
function sites_to_bond(s::Int, s′::Int, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    Δl = sites_to_displacement(s, s′, unit_cell, lattice)
    o  = site_to_orbital(s, unit_cell)
    o′ = site_to_orbital(s′, unit_cell)

    return Bond((o,o′), Δl)
end

sites_to_bond(; s, s′, unit_cell, lattice) = sites_to_bond(s, s′, unit_cell, lattice)


"""
    calc_k_point!(k_point::AbstractVector{T}, k_loc,
                  unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}

Calculate the k-point `k_point` corresponding to the k-point location `k_loc` where
`k_loc` is a vector of tuple of integers of length `D`.
"""
function calc_k_point!(k_point::AbstractVector{T}, k_loc,
                       unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}


    (; reciprocal_vecs) = unit_cell
    (; L, periodic) = lattice

    fill!(k_point,0.0)
    @fastmath @inbounds for d in eachindex(k_point)
        L_d = max( L[d]*periodic[d] , 1 )
        @views @. k_point += (k_loc[d]/L_d) * reciprocal_vecs[:,d]
    end

    return nothing
end

calc_k_point!(; k_point, k_loc, unit_cell, lattice) = calc_k_point!(k_point, k_loc, unit_cell, lattice)

"""
    calc_k_point(k_loc, unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}

Return the k-point corresponding to the k-point location `k_loc`.
"""
function calc_k_point(k_loc, unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}
    
    k_point = MVector{D,T}(undef)
    calc_k_point!(k_point, k_loc, unit_cell, lattice)

    return k_point
end

calc_k_point(; k_loc, unit_cell, lattice) = calc_k_point(k_loc, unit_cell, lattice)


"""
    calc_k_points!(k_points::AbstractArray{T}, unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}

Calculate the k-point grid `k_points` assicated with a finite lattice.
"""
function calc_k_points!(k_points::AbstractArray{T}, unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}
    
    (; L, periodic) = lattice
    (; reciprocal_vecs) = unit_cell
    L′ = @view L[periodic]
    N′ = prod(L′)
    fill!(k_points,0)
    reciprocal_vecs′ = @view reciprocal_vecs[:,periodic]
    k_indices = reshape(1:N′, L′...)
    k_points′ = reshape(k_points, (D,N′))
    @fastmath @inbounds for k_loc in CartesianIndices(k_indices)
        k_point = @view k_points′[:,k_indices[k_loc]]
        for d in eachindex(L′)
            b_d = @view reciprocal_vecs′[:,d]
            @. k_point += (k_loc.I[d]-1)/L′[d] * b_d
        end
    end

    return nothing
end

calc_k_points!(; k_points, unit_cell, lattice) = calc_k_points!(k_points, unit_cell, lattice)

"""
    calc_k_points(unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}    

Return the k-points associated with a finite lattice as a vector of static vectors, `Vector{SVector{D,T}}`.
If the system has open boundary conditions in a given direction, it will treat the linear
extent of the system in that direction as equalling `L=1` for the purposes of calculating the k-points.
"""
function calc_k_points(unit_cell::UnitCell{D,T}, lattice::Lattice{D}) where {D,T}
    
    (; L, periodic) = lattice
    L′ = lattice.lvec
    @. L′ = max(L*periodic, 1)
    k_points = zeros(T, D, L′...)
    calc_k_points!(k_points, unit_cell, lattice) 

    return _svectorsarray(k_points)
end

calc_k_points(; unit_cell, lattice) = calc_k_points(unit_cell, lattice)

# given a D dimensional array, return a D-1 dimensional array of static vectors
function _svectorsarray(k::AbstractArray{T}) where {T}

    L = size(k)
    k′ = reinterpret(SVector{L[1],T}, vec(k))
    k″ = copy(reshape(k′, L[2:end]))
    return k″
end


"""
    bond_to_vec!(Δr::AbstractVector{T}, bond::Bond{D}, unit_cell::UnitCell{D,T}) where {D,T}

Calculate the displacement vector associated with a `bond`.
"""
function bond_to_vec!(Δr::AbstractVector{T}, bond::Bond{D}, unit_cell::UnitCell{D,T}) where {D,T}

    (; lattice_vecs, basis_vecs) = unit_cell
    (; displacement, orbitals) = bond
    @. Δr = basis_vecs[orbitals[2]] - basis_vecs[orbitals[1]]
    @fastmath @inbounds for d in axes(lattice_vecs,2)
        a_d = @view lattice_vecs[:,d]
        @. Δr += displacement[d] * a_d
    end

    return nothing
end

bond_to_vec!(; Δr, bond, unit_cell) = bond_to_vec!(Δr, bond, unit_cell)

"""
    bond_to_vec(bond::Bond{D}, unit_cell::UnitCell{D,T}) where {D,T}

Return the displacement vector associated with a `bond` as `SVector{D,T}`.
"""
function bond_to_vec(bond::Bond{D}, unit_cell::UnitCell{D,T}) where {D,T}

    Δr = zeros(T,D)
    bond_to_vec!(Δr, bond, unit_cell)
    return SVector{D,T}(Δr)
end

bond_to_vec(; bond, unit_cell) = bond_to_vec(bond, unit_cell)


"""
    build_neighbor_table(bond::Bond{D}, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

Construct the neighbor table corresponding to `bond`.
"""
function build_neighbor_table(bond::Bond{D}, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    (; N) = lattice
    (; displacement, orbitals) = bond

    # initialize empty neighbor table
    neighbor_table = Vector{Int}[]

    # iterate over all unit cells
    for u in 1:N
        # get initial site
        s = loc_to_site(u, orbitals[1], unit_cell)
        # get final site
        s′ = site_to_site(s, displacement, orbitals[2], unit_cell, lattice)
        # check if final site was found
        if s′ != 0
            # add to neighbor table
            push!(neighbor_table, [s,s′])
        end
    end

    if isempty(neighbor_table)
        return zeros(Int, 2, 0)
    else
        return hcat(neighbor_table...)
    end
end

"""
    build_neighbor_table(bonds, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

Construct the neighbor table corresponding `bonds`, a tuple/vector of [`Bond`](@ref) defintions.
"""
function build_neighbor_table(bonds, unit_cell::UnitCell{D}, lattice::Lattice{D}) where {D}

    return reduce(hcat, (build_neighbor_table(bond, unit_cell, lattice) for bond in bonds); init = zeros(Int, 2, 0))
end


"""
    map_neighbor_table(neighbor_table::Matrix{Int})

For a given neighbor table, return a dictionary that reports the bonds and neighbors
associated with each site in the lattice. If `neighbor_table` is modified,
then a new map must be constructed.
"""
function map_neighbor_table(neighbor_table::Matrix{Int})

    @assert size(neighbor_table,1) == 2
    nt_map = Dict{Int, @NamedTuple{bonds::Vector{Int}, neighbors::Vector{Int}}}()
    for b in axes(neighbor_table,2)
        i           = neighbor_table[1,b]
        j           = neighbor_table[2,b]
        info_i      = get!(() -> (bonds=Int[], neighbors=Int[]), nt_map, i)
        info_j      = get!(() -> (bonds=Int[], neighbors=Int[]), nt_map, j)
        bonds_i     = info_i.bonds
        neighbors_i = info_i.neighbors
        bonds_j     = info_j.bonds
        neighbors_j = info_j.neighbors
        push!(bonds_i, b)
        push!(bonds_j, b)
        push!(neighbors_i, j)
        push!(neighbors_j, i)
    end

    return nt_map
end


"""
    translational_avg!(
        # ARGUMENTS
        fg::AbstractArray{Complex{T}},
        f::AbstractArray{Complex{T}},
        g::AbstractArray{Complex{T}};
        # KEYWORD ARGUMENTS
        pfft!::Union{AbstractFFTs.Plan, Nothing} = nothing,
        pifft!::Union{AbstractFFTs.Plan, Nothing} = nothing,
        restore::Bool = true
    ) where {T<:AbstractFloat}


Let `f[i]` and `g[j]` be two distinct multi-dimensional arrays, where `i` and `j` represent
an index into them and also correspond to the position of a unit cell in a periodic finite lattice
This method then computes in-place the product `(f⋅g)[i-j]` that is averaged over translation symmetry.
If `restore = true` then `f` and `g` are left unchanged, otherwise they will be left modified.
"""
function translational_avg!(
    fg::AbstractArray{Complex{T}},
    f::AbstractArray{Complex{T}},
    g::AbstractArray{Complex{T}};
    pfft!::Union{AbstractFFTs.Plan, Nothing} = nothing,
    pifft!::Union{AbstractFFTs.Plan, Nothing} = nothing,
    restore::Bool = true
) where {T<:AbstractFloat}

    lmul_fft!(pfft!, f)
    lmul_fft!(pfft!, g)
    N  = length(f)
    g′ = fg
    circshift!(g′, g, Tuple(size(fg,d)-1 for d in 1:ndims(fg)))
    reverse!(g′)
    @. fg = f * g′ / N
    ldiv_fft!(pifft!, fg)
    if restore
        ldiv_fft!(pifft!, f)
        ldiv_fft!(pifft!, g)
    end
    return nothing
end

# all keyword arguments api
translational_avg!(;
    # KEYWORD ARGUMENTS
    fg, f, g,
    pfft! = nothing, pifft! = nothing, restore = true
) = translational_avg!(
    fg, f, g,
    pfft! = pfft!, pifft! = pifft!, restore = restore
)

lmul_fft!(pfft!::Nothing, a) = fft!(a)
lmul_fft!(pfft!::AbstractFFTs.Plan, a) = mul!(a, pfft!, a)

ldiv_fft!(pifft!::Nothing, a) = ifft!(a)
ldiv_fft!(pifft!::AbstractFFTs.Plan, a) = mul!(a, pifft!, a)