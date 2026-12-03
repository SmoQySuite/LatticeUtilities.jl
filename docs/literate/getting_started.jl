# # Getting Started

# First the [`LatticeUtilities.jl`](https://SmoQySuite.github.io/LatticeUtilities.jl/dev/)
# package needs to be imported.

using LatticeUtilities

# As an initial example, we construct an instance of the [`UnitCell`](@ref) type
# to represent the unit cell for a square lattice:

square = UnitCell(lattice_vecs = [[1.,0.],[0.,1.]],
                  basis_vecs   = [[0.,0.]])

# Next we construct an instance of the type [`Lattice`](@ref) that describes the size
# of a finite lattice for a given unit cell definition. In the example below we assume
# periodic boundary conditions in the direction of both lattice vectors:

lattice = Lattice(L = [4,4], periodic = [true,true])

# Bonds (or edges) in a lattice are represented by the [`Bond`](@ref) type.
# Considering just nearest neighbors, there are two bonds that need to be defined:

bond_x = Bond(orbitals = (1,1), displacement = [1,0])
#-
bond_y = Bond((1,1), [0,1])

# Using these two bond definitions, we can construct the corresponding neighbor table
# using the [`build_neighbor_table`](@ref) method:

neighbor_table = build_neighbor_table([bond_x,bond_y], square, lattice)
