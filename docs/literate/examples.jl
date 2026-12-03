# # Examples

# This page includes several examples on how to use the
# [`LatticeUtilities.jl`](https://SmoQySuite.github.io/LatticeUtilities.jl/dev/) package.

using LatticeUtilities

# ## Kagome Lattice

# As a first example we will represent a Kagome lattice.
# The lattice vectors for the Kagome lattice are
#
# ```math
# \begin{align*}
# \mathbf{a}_{1} &= \left(1,0\right)\\
# \mathbf{a}_{2} &= \left(\frac{1}{2},\frac{\sqrt{3}}{2}\right),
# \end{align*}
# ```
#
# and with three orbitals per unit cell, the basis vectors are
#
# ```math
# \begin{align*}
# \mathbf{r}_{{\rm 1}} &= \left(0,0\right)\\
# \mathbf{r}_{{\rm 2}} &= \left(\frac{1}{2},0\right)\\
# \mathbf{r}_{{\rm 3}} &= \left(\frac{1}{4},\frac{\sqrt{3}}{4}\right).
# \end{align*}
# ```
#
# The reciprocal lattice vectors are then
#
# ```math
# \begin{align*}
# \mathbf{b}_{1} &= 2\pi \left(1,-\frac{1}{\sqrt{3}}\right)\\
# \mathbf{b}_{2} &= 2\pi \left(0,\frac{2}{\sqrt{3}}\right).
# \end{align*}
# ```
#
# We begin by constructing an instance of the type [`UnitCell`](@ref) to represent
# the Kagome lattice unit cell:

kagome = UnitCell(lattice_vecs = [[1.0,0.0], [1/2,√3/2]],
                  basis_vecs   = [[0.0,0.0], [1/2,0.0], [1/4,√3/4]])

# It is straightforward to calculate position space vectors of the form
# ``\mathbf{r} = n_1 \mathbf{a}_1 + n_2 \mathbf{a}_2 + \mathbf{r}_\alpha``
# using the method [`loc_to_pos`](@ref), where ``\mathbf{r}_\alpha`` is one of the
# three possible basis vectors:

n₁, n₂, α = 1, 1, 2
loc_to_pos([n₁,n₂], α, kagome)

# Displacement vectors of the form
# ``\mathbf{r} = n_1 \mathbf{a}_1 + n_2 \mathbf{a}_2 + (\mathbf{r}_\beta - \mathbf{r}_\alpha)``
# can also be calculate using the [`displacement_to_vec`](@ref) method:

n₁, n₂, α, β = 1, 1, 2, 3
displacement_to_vec([n₁,n₂], α, β, kagome)

# Note that there are memory allocation free variants of many methods, such as [`loc_to_pos!`](@ref)
# and [`displacement_to_vec!`](@ref), with names ending in `!` that work by modifying
# the first array argument in place.
#
# The next step is to construct an instance of the type [`Lattice`](@ref), which can be used in conjunction
# with a [`UnitCell`](@ref) instance of like dimension `D`, to represent a finite lattice.
# In this example we will consider a ``3 \times 3`` unit cell Kagome lattice with periodic boundary conditions
# in the direction of both lattice vectors:

lattice = Lattice(L = [3,3], periodic = [true,true])

# Given an initial site, a displacement in unit cells, and a terminating orbital species,
# we can calculate the final site using the [`site_to_site`](@ref) method:

site_to_site(17, (1,1), 2, kagome, lattice)

# The set of relevant ``\mathbf{k}``-points associated with a finite lattice in
# three dimensions is given by
# ```math
# \mathbf{k} = \frac{n_1}{L_1}\mathbf{b}_1 + \frac{n_2}{L_2}\mathbf{b}_2 + \frac{n_3}{L_3}\mathbf{b}_3
# ```
# where each index runs from ``n_i = 0, 1, \dots, L_i-1``.
# This set of ``\mathbf{k}``-points can be constructed using the [`calc_k_points`](@ref) method:

calc_k_points(kagome, lattice)

# Individual ``\mathbf{k}``-points can be calculated using the [`calc_k_point`](@ref)
# and [`calc_k_point!`](@ref) methods.
#
# If we concern ourselves with just nearest neighbor bonds,
# we need to define six instances of [`Bond`](@ref) type:

bond_1 = Bond(orbitals = (1,2), displacement = [0,0])
#-
bond_2 = Bond((1,3), [0,0])
#-
bond_3 = Bond((2,3), [0,0])
#-
bond_4 = Bond((2,1), [1,0])
#-
bond_5 = Bond((3,1), [0,1])
#-
bond_6 = Bond((3,2), [-1,1])

# Now we are ready to build the corresponding neighbor table:

neighbor_table = build_neighbor_table([bond_1, bond_2, bond_3,
                                       bond_4, bond_5, bond_6],
                                      kagome, lattice)

# It is frequently useful to have a reference that lists the neighbors
# associated with each site in the lattice, as well as the bonds, which
# are specified by a column index into `neighbor_table`. This information
# is returned by the function [`map_neighbor_table`](@ref):

neighbor_table_map = map_neighbor_table(neighbor_table)

# ## Cubic Lattice and Boundary Conditions

# In this section we consider a simple cubic lattice.
# As usual, we begin by defining a [`UnitCell`](@ref):

cubic = UnitCell(lattice_vecs = [[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
                 basis_vecs   = [[0.,0.,0.]])

# Next we define four instances of the type [`Lattice`](@ref).
# The first one represents a lattice that is periodic in the direction
# of all three lattice vectors:

lattice_ppp = Lattice([4,4,4],[true,true,true])

# The second defines a lattice that is periodic only in the direction of the
# first two lattice vectors, ``\hat{\mathbf{x}}`` and ``\hat{\mathbf{y}}``:

lattice_ppo = Lattice([4,4,4],[true,true,false])

# The third defines a lattice that is periodic only in the direction
# of the first lattice vector, ``\hat{\mathbf{x}}``:

lattice_poo = Lattice([4,4,4],[true,false,false])

# Lastly, we define a lattice with strictly open boundary conditions:

lattice_ooo = Lattice([4,4,4],[false,false,false])

# Note that the set of ``\mathbf{k}``-points generated by the function
# [`calc_k_points`](@ref) changes with the boundary conditions.
# In particular, if a lattice has open boundary conditions
# in the direction of the lattice vector ``\mathbf{a}_i``, then it
# treats ``L_i = 1`` when calculating the relevant set of
# ``\mathbf{k}``-points associated with a lattice:

size( calc_k_points(cubic,lattice_ppp) )
#-
size( calc_k_points(cubic,lattice_ppo) )
#-
size( calc_k_points(cubic,lattice_poo) )
#-
size( calc_k_points(cubic,lattice_ooo) )
#-
calc_k_points(cubic,lattice_ooo)

# As you can see, in the case that the lattice only has open boundary
# conditions, then just the ``\mathbf{k} = 0`` point is returned.
#
# Next we will consider how the boundary conditions effect how neighbor tables
# are computed. Considering just nearest neighbors, we have three bonds to define:

bond_x = Bond(orbitals = (1,1), displacement = [1,0,0])
#-
bond_y = Bond((1,1), [0,1,0])
#-
bond_z = Bond((1,1), [0,0,1])

# Base on these three bonds, the neighbor table generated using [`build_neighbor_table`](@ref)
# will depend on the boundary conditions used:

nt_ppp = build_neighbor_table([bond_x,bond_y,bond_z], cubic, lattice_ppp)
#-
nt_ppo = build_neighbor_table([bond_x,bond_y,bond_z], cubic, lattice_ppo)
#-
nt_poo = build_neighbor_table([bond_x,bond_y,bond_z], cubic, lattice_poo)
#-
nt_ooo = build_neighbor_table([bond_x,bond_y,bond_z], cubic, lattice_ooo)

# ## Honeycomb Lattice and Bond Operations

# In this section we consider the Honeycomb, or Hexagonal, lattice
# with just nearest neighbor interactions. The lattice vectors for
# the honeycomb lattice are
#
# ```math
# \begin{align*}
# \mathbf{a}_{1} =&	\left(\frac{3}{2},\frac{\sqrt{3}}{2}\right)\\
# \mathbf{a}_{2} =&	\left(\frac{3}{2},-\frac{\sqrt{3}}{2}\right),
# \end{align*}
# ```
#
# and basis vectors are
#
# ```math
# \begin{align*}
# \mathbf{r}_{1} =&	\left(0,0\right)\\
# \mathbf{r}_{2} =&	\left(1,0\right).
# \end{align*}
# ```
#
# The corresponding reciprocal lattice vectors are
#
# ```math
# \begin{align*}
# \mathbf{b}_{1} =&	2\pi\left(\frac{1}{3},\frac{\sqrt{3}}{3}\right)\\
# \mathbf{b}_{2} =&	2\pi\left(\frac{1}{3},-\frac{\sqrt{3}}{3}\right).
# \end{align*}
# ```
#
# As usual, we begin by constructing an instance of the type [`UnitCell`](@ref)
# to reflect this:

honeycomb = UnitCell(lattice_vecs = [[3/2,√3/2],[3/2,-√3/2]],
                     basis_vecs   = [[0.,0.],[1.,0.]])

# And again, we define an instance of the type [`Lattice`](@ref) to
# represent a finite lattice:

lattice = Lattice([3,3],[true,true])

# If we consider just nearest neighbor relations, three types of bonds
# need to be defined:

bond_1 = Bond(orbitals = (1,2), displacement = [0,0])
#-
bond_2 = Bond((1,2), [-1,0])
#-
bond_3 = Bond((1,2), [0,-1])

# We could just as well define the bonds in this way.

bond_1′ = Bond(orbitals = (1,2), displacement = [0,0])
#-
bond_2′ = Bond((2,1), [1,0])
#-
bond_3′ = Bond((2,1), [0,1])

# We can do equivalency tests between bonds, but note that directionality
# matters when you perform these tests.

bond_1 == bond_1′
#-
bond_2 == bond_2′
#-
bond_3 == bond_3′
#-
bond_1 == bond_2′

# Note that while not explicitly enforced, for comparison operations like this
# to be valid each bond definition needs to be defined assuming shared lattice
# vector definitions, which themselves are not unique.
#
# Lastly, given a pair of sites in a finite lattice, it is very easy
# to determine the bond definition connecting the two sites using the
# [`sites_to_bond`](@ref) function:

bond_1_2 = sites_to_bond(1, 2, honeycomb, lattice)
#-
bond_1_3 = sites_to_bond(1, 3, honeycomb, lattice)
