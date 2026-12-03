using LatticeUtilities
using LinearAlgebra
using FFTW
using Test

# Test fixtures.
# A 2D rectangular lattice with two orbitals, a non-square finite lattice (so the two
# directions can't be mixed up), and one periodic and one open direction.
const UC2 = UnitCell(
    lattice_vecs = [[1.0, 0.0], [0.5, 2.0]],
    basis_vecs   = [[0.0, 0.0], [0.25, 0.5]]
)
const LAT_MIXED = Lattice(L = [4, 3], periodic = [true, false])
const LAT_PBC   = Lattice(L = [4, 3], periodic = [true, true])
const LAT_OBC   = Lattice(L = [4, 3], periodic = [false, false])

# simple square lattice with one orbital
const UC_SQ = UnitCell([[1.0, 0.0], [0.0, 1.0]], [[0.0, 0.0]])

@testset "LatticeUtilities.jl" begin

    @testset "UnitCell" begin
        # matrix and vector-of-vectors constructors agree
        uc_mat = UnitCell([1.0 0.5; 0.0 2.0], [0.0 0.25; 0.0 0.5])
        @test uc_mat.lattice_vecs == UC2.lattice_vecs
        @test uc_mat.basis_vecs == UC2.basis_vecs
        @test norbits(UC2) == 2
        @test ndims(UC2) == 2
        # reciprocal vectors satisfy a_i ⋅ b_j = 2π δ_ij
        @test UC2.lattice_vecs' * UC2.reciprocal_vecs ≈ 2π * I
        # 1D and 3D unit cells
        uc1 = UnitCell(reshape([2.0], 1, 1), reshape([0.0], 1, 1))
        @test ndims(uc1) == 1
        @test uc1.reciprocal_vecs[1, 1] ≈ π
        uc3 = UnitCell([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]], [[0.0, 0, 0], [0.5, 0.5, 0.5]])
        @test ndims(uc3) == 3
        @test norbits(uc3) == 2
    end

    @testset "positions and displacement vectors" begin
        a1, a2 = UC2.lattice_vecs[:, 1], UC2.lattice_vecs[:, 2]
        b1, b2 = UC2.basis_vecs
        @test loc_to_pos([2, 1], UC2) ≈ 2a1 + a2
        @test loc_to_pos([2, 1], 2, UC2) ≈ 2a1 + a2 + b2
        r = zeros(2)
        loc_to_pos!(r, [1, 2], 1, UC2)
        @test r ≈ a1 + 2a2 + b1
        @test displacement_to_vec([1, -1], 1, 2, UC2) ≈ a1 - a2 + b2 - b1
        @test displacement_to_vec(Δl = [1, -1], o_init = 1, o_final = 2, unit_cell = UC2) ≈ a1 - a2 + b2 - b1
        Δr = zeros(2)
        displacement_to_vec!(Δr, [0, 1], 2, 1, UC2)
        @test Δr ≈ a2 + b1 - b2
        # bond_to_vec agrees with displacement_to_vec
        bond = Bond((1, 2), [1, -1])
        @test bond_to_vec(bond, UC2) ≈ displacement_to_vec([1, -1], 1, 2, UC2)
        @test bond_to_vec(bond = bond, unit_cell = UC2) ≈ bond_to_vec(bond, UC2)
    end

    @testset "Lattice" begin
        @test LAT_MIXED.N == 12
        @test ndims(LAT_MIXED) == 2
        @test LAT_MIXED.L == [4, 3]
        @test LAT_MIXED.periodic == [true, false]

        # valid_loc
        @test valid_loc([0, 0], LAT_MIXED)
        @test valid_loc([3, 2], LAT_MIXED)
        @test !valid_loc([4, 0], LAT_MIXED)
        @test !valid_loc([0, 3], LAT_MIXED)
        @test !valid_loc([-1, 0], LAT_MIXED)
        @test !valid_loc([0], LAT_MIXED)        # too short
        @test !valid_loc([0, 0, 0], LAT_MIXED)  # too long
        @test valid_loc(l = [1, 1], lattice = LAT_MIXED)

        # pbc! only wraps periodic directions
        l = [5, 4]
        pbc!(l, LAT_MIXED)
        @test l == [1, 4]
        l = [-1, -1]
        pbc!(l = l, lattice = LAT_PBC)
        @test l == [3, 2]

        # unit cell <-> location round trip, with the first direction varying fastest
        @test unitcell_to_loc(1, LAT_MIXED) == [0, 0]
        @test unitcell_to_loc(2, LAT_MIXED) == [1, 0]
        @test unitcell_to_loc(5, LAT_MIXED) == [0, 1]
        @test unitcell_to_loc(12, LAT_MIXED) == [3, 2]
        @test unitcell_to_loc(u = 6, lattice = LAT_MIXED) == [1, 1]
        l = zeros(Int, 2)
        for u in 1:LAT_MIXED.N
            unitcell_to_loc!(l, u, LAT_MIXED)
            @test valid_loc(l, LAT_MIXED)
            @test loc_to_unitcell(l, LAT_MIXED) == u
            @test unitcell_to_loc(u, LAT_MIXED) == l
        end
        @test loc_to_unitcell(l = [3, 2], lattice = LAT_MIXED) == 12

        # 3D round trip
        lat3 = Lattice([2, 3, 4], [true, false, true])
        @test lat3.N == 24
        @test all(loc_to_unitcell(unitcell_to_loc(u, lat3), lat3) == u for u in 1:lat3.N)
    end

    @testset "Bond" begin
        b = Bond((1, 2), [1, 0])
        @test b.orbitals == (1, 2)
        @test b.displacement == [1, 0]
        @test ndims(b) == 2
        @test b == Bond([1, 2], (1, 0))
        @test b == Bond(orbitals = (1, 2), displacement = [1, 0])
        @test b != Bond((2, 1), [1, 0])
        @test b != Bond((1, 2), [0, 1])
        @test b != Bond((1, 2), [1, 0, 0])
    end

    @testset "sites" begin
        Ns = nsites(UC2, LAT_MIXED)
        @test Ns == 24
        @test nsites(unit_cell = UC2, lattice = LAT_MIXED) == Ns
        @test valid_site(1, UC2, LAT_MIXED)
        @test valid_site(Ns, UC2, LAT_MIXED)
        @test !valid_site(0, UC2, LAT_MIXED)
        @test !valid_site(Ns + 1, UC2, LAT_MIXED)
        @test valid_site(s = 3, unit_cell = UC2, lattice = LAT_MIXED)

        # orbitals vary fastest, then unit cells
        @test site_to_unitcell(1, UC2) == 1
        @test site_to_unitcell(2, UC2) == 1
        @test site_to_unitcell(3, UC2) == 2
        @test site_to_unitcell(s = 4, unit_cell = UC2) == 2
        @test site_to_orbital(1, UC2) == 1
        @test site_to_orbital(2, UC2) == 2
        @test site_to_orbital(3, UC2) == 1

        # site <-> (location, orbital) round trip
        l = zeros(Int, 2)
        for s in 1:Ns
            o = site_to_loc!(l, s, UC2, LAT_MIXED)
            @test o == site_to_orbital(s, UC2)
            @test site_to_loc(s, UC2, LAT_MIXED) == (l, o)
            @test loc_to_site(l, o, UC2, LAT_MIXED) == s
            @test loc_to_site(site_to_unitcell(s, UC2), o, UC2) == s
        end
        @test site_to_loc(s = 3, unit_cell = UC2, lattice = LAT_MIXED) == ([1, 0], 1)
        @test site_to_loc!(l = l, s = 4, unit_cell = UC2, lattice = LAT_MIXED) == 2

        # locations outside the lattice map to site 0
        @test loc_to_site([4, 0], 1, UC2, LAT_MIXED) == 0
        @test loc_to_site([0, -1], 1, UC2, LAT_MIXED) == 0
    end

    @testset "site_to_site" begin
        # check against doing the displacement by hand
        for lattice in (LAT_MIXED, LAT_PBC, LAT_OBC), s in 1:nsites(UC2, lattice), o in 1:2, Δl in ([1, 0], [-1, 0], [0, 1], [2, -1], [-5, 4])
            l, _ = site_to_loc(s, UC2, lattice)
            l′ = l + Δl
            valid = all(d -> lattice.periodic[d] || 0 <= l′[d] < lattice.L[d], 1:2)
            l′ = [lattice.periodic[d] ? mod(l′[d], lattice.L[d]) : l′[d] for d in 1:2]
            expected = valid ? loc_to_site(l′, o, UC2, lattice) : 0
            @test site_to_site(s, Δl, o, UC2, lattice) == expected
        end
        # periodic wrap and open boundary
        s = loc_to_site([3, 2], 1, UC2, LAT_MIXED)
        @test site_to_site(s, [1, 0], 2, UC2, LAT_MIXED) == loc_to_site([0, 2], 2, UC2, LAT_MIXED)
        @test site_to_site(s, [0, 1], 2, UC2, LAT_MIXED) == 0
        @test site_to_site(s₁ = s, Δl = [1, 0], o₂ = 2, unit_cell = UC2, lattice = LAT_MIXED) == loc_to_site([0, 2], 2, UC2, LAT_MIXED)
    end

    @testset "simplify" begin
        # odd L: displacements fold into [-(L-1)/2, (L-1)/2]
        lat = Lattice([5, 5], [true, false])
        for x in -4:4
            Δl = [x, x]
            simplify!(Δl, lat)
            @test -2 <= Δl[1] <= 2
            @test mod(Δl[1] - x, 5) == 0
            @test Δl[2] == x  # open direction is unchanged
        end
        Δl = [3, 0]
        simplify!(Δl = Δl, lattice = lat)
        @test Δl == [-2, 0]

        # even L, away from the L/2 boundary
        Δl = [3, -3]
        simplify!(Δl, LAT_PBC)
        @test Δl == [-1, 0]

        # any input, however large, folds into (-L/2, L/2]; ties at L/2 go to +L/2
        lat = Lattice([4, 5], [true, true])
        for x in -13:13
            Δl = [x, x]
            simplify!(Δl, lat)
            @test -2 < Δl[1] <= 2
            @test -3 < Δl[2] <= 2
            @test mod(Δl[1] - x, 4) == 0
            @test mod(Δl[2] - x, 5) == 0
        end
        for x in (-6, -2, 2, 6)
            Δl = [x, 0]
            simplify!(Δl, lat)
            @test Δl == [2, 0]
        end

        # open directions are never changed, even when large
        Δl = [7, 7]
        simplify!(Δl, Lattice([4, 4], [false, true]))
        @test Δl == [7, -1]

        # half-lattice bonds have the same sign in both directions
        s  = loc_to_site([0, 0], 1, UC_SQ, LAT_PBC)
        s′ = loc_to_site([2, 0], 1, UC_SQ, LAT_PBC)
        @test sites_to_bond(s, s′, UC_SQ, LAT_PBC) == Bond((1, 1), [2, 0])
        @test sites_to_bond(s′, s, UC_SQ, LAT_PBC) == Bond((1, 1), [2, 0])

        @test simplify(Bond((1, 2), [3, 2]), LAT_PBC) == Bond((1, 2), [-1, -1])
        @test simplify(bond = Bond((1, 2), [3, 2]), lattice = LAT_PBC) == Bond((1, 2), [-1, -1])
    end

    @testset "sites_to_displacement and sites_to_bond" begin
        for lattice in (LAT_MIXED, LAT_PBC, LAT_OBC), s in 1:nsites(UC2, lattice), s′ in 1:nsites(UC2, lattice)
            Δl = sites_to_displacement(s, s′, UC2, lattice)
            bond = sites_to_bond(s, s′, UC2, lattice)
            @test bond.orbitals == (site_to_orbital(s, UC2), site_to_orbital(s′, UC2))
            @test bond.displacement == Δl
            # following the bond from s lands on s′
            @test site_to_site(s, Δl, site_to_orbital(s′, UC2), UC2, lattice) == s′
        end
        Δl = zeros(Int, 2)
        sites_to_displacement!(Δl, 1, loc_to_site([1, 1], 2, UC2, LAT_OBC), UC2, LAT_OBC)
        @test Δl == [1, 1]
        @test sites_to_displacement(s = 1, s′ = 3, unit_cell = UC2, lattice = LAT_OBC) == [1, 0]
        @test sites_to_bond(s = 1, s′ = 4, unit_cell = UC2, lattice = LAT_OBC) == Bond((1, 2), [1, 0])
    end

    @testset "k-points" begin
        # calc_k_point uses integer k-point locations (0-based)
        b1, b2 = UC2.reciprocal_vecs[:, 1], UC2.reciprocal_vecs[:, 2]
        @test calc_k_point([1, 2], UC2, LAT_PBC) ≈ b1 / 4 + 2b2 / 3
        # open directions are treated as L = 1
        @test calc_k_point([1, 2], UC2, LAT_MIXED) ≈ b1 / 4 + 2b2
        k = zeros(2)
        calc_k_point!(k, [3, 1], UC2, LAT_PBC)
        @test k ≈ 3b1 / 4 + b2 / 3
        @test calc_k_point(k_loc = [3, 1], unit_cell = UC2, lattice = LAT_PBC) ≈ k

        for lattice in (LAT_PBC, LAT_MIXED, LAT_OBC)
            k_points = calc_k_points(UC2, lattice)
            @test size(k_points) == Tuple(max(lattice.L[d] * lattice.periodic[d], 1) for d in 1:2)
            for I in CartesianIndices(k_points)
                k_loc = collect(Tuple(I)) .- 1
                @test k_points[I] ≈ calc_k_point(k_loc, UC2, lattice)
                # Bloch phase is 1 for a translation across the whole periodic lattice
                for d in 1:2
                    if lattice.periodic[d]
                        @test exp(im * dot(k_points[I], lattice.L[d] * UC2.lattice_vecs[:, d])) ≈ 1
                    end
                end
            end
            @test calc_k_points(unit_cell = UC2, lattice = lattice) ≈ k_points
            k_array = zeros(2, size(k_points)...)
            calc_k_points!(k_array, UC2, lattice)
            @test all(k_array[:, I] ≈ k_points[I] for I in CartesianIndices(k_points))
        end
        k_obc = calc_k_points(UC2, LAT_OBC)
        @test size(k_obc) == (1, 1)
        @test k_obc[1] == [0.0, 0.0]
    end

    @testset "neighbor tables" begin
        bx = Bond((1, 1), [1, 0])
        by = Bond((1, 1), [0, 1])

        # periodic square lattice: every site has 4 nearest neighbors
        nt = build_neighbor_table([bx, by], UC_SQ, LAT_PBC)
        @test size(nt) == (2, 2 * LAT_PBC.N)
        @test build_neighbor_table((bx, by), UC_SQ, LAT_PBC) == nt
        nt_map = map_neighbor_table(nt)
        @test length(nt_map) == LAT_PBC.N
        for s in 1:LAT_PBC.N
            @test length(nt_map[s].neighbors) == 4
            @test length(nt_map[s].bonds) == 4
            for (b, n) in zip(nt_map[s].bonds, nt_map[s].neighbors)
                @test (nt[1, b] == s && nt[2, b] == n) || (nt[2, b] == s && nt[1, b] == n)
            end
        end

        # each column follows the bond
        for b in axes(nt, 2)
            bond = b <= LAT_PBC.N ? bx : by
            @test nt[2, b] == site_to_site(nt[1, b], bond.displacement, bond.orbitals[2], UC_SQ, LAT_PBC)
        end

        # open boundaries drop bonds that leave the lattice
        @test size(build_neighbor_table(bx, UC_SQ, LAT_OBC), 2) == (4 - 1) * 3
        @test size(build_neighbor_table(by, UC_SQ, LAT_OBC), 2) == 4 * (3 - 1)
        @test size(build_neighbor_table(by, UC_SQ, LAT_MIXED), 2) == 4 * (3 - 1)

        # a bond longer than the lattice in an open direction has no entries
        empty_nt = build_neighbor_table(Bond((1, 1), [0, 3]), UC_SQ, LAT_MIXED)
        @test empty_nt isa Matrix{Int}
        @test size(empty_nt) == (2, 0)

        # bonds between different orbitals
        nt12 = build_neighbor_table(Bond((1, 2), [0, 0]), UC2, LAT_PBC)
        @test nt12 == [loc_to_site(u, o, UC2) for o in 1:2, u in 1:LAT_PBC.N]

        # empty inputs
        @test build_neighbor_table(Bond{2}[], UC_SQ, LAT_PBC) == zeros(Int, 2, 0)
        @test build_neighbor_table(Bond{2}[], UC_SQ, LAT_PBC) isa Matrix{Int}
        @test isempty(map_neighbor_table(zeros(Int, 2, 0)))
    end

    @testset "translational_avg!" begin
        L = (4, 3)
        N = prod(L)
        f0 = rand(ComplexF64, L)
        g0 = rand(ComplexF64, L)
        # (fg)[r] = (1/N) Σ_i f[i + r] g[i] with periodic boundaries
        expected = [
            sum(f0[mod1(i + r1, L[1]), mod1(j + r2, L[2])] * g0[i, j] for i in 1:L[1], j in 1:L[2]) / N
            for r1 in 0:L[1]-1, r2 in 0:L[2]-1
        ]

        f, g, fg = copy(f0), copy(g0), similar(f0)
        translational_avg!(fg, f, g)
        @test fg ≈ expected
        @test f ≈ f0
        @test g ≈ g0

        f, g, fg = copy(f0), copy(g0), similar(f0)
        translational_avg!(fg, f, g; restore = false)
        @test fg ≈ expected
        @test f ≈ fft(f0)

        f, g, fg = copy(f0), copy(g0), similar(f0)
        translational_avg!(fg, f, g; pfft! = plan_fft!(copy(f0)), pifft! = plan_ifft!(copy(f0)))
        @test fg ≈ expected
        @test f ≈ f0
        @test g ≈ g0

        f, g, fg = copy(f0), copy(g0), similar(f0)
        translational_avg!(fg = fg, f = f, g = g)
        @test fg ≈ expected

        # 1D
        f0 = rand(ComplexF64, 5)
        g0 = rand(ComplexF64, 5)
        f, g, fg = copy(f0), copy(g0), similar(f0)
        translational_avg!(fg, f, g)
        @test fg ≈ [sum(f0[mod1(i + r, 5)] * g0[i] for i in 1:5) / 5 for r in 0:4]
    end

    @testset "show" begin
        # TOML-style output labels lattice vectors a_i, reciprocal vectors b_i, basis vectors r_i
        uc_str = sprint(show, MIME("text/plain"), UC2)
        @test occursin("[UnitCell.lattice_vecs]\n\na_1 = [1.0, 0.0]\na_2 = [0.5, 2.0]", uc_str)
        @test occursin("[UnitCell.reciprocal_vecs]\n\nb_1 = ", uc_str)
        @test occursin("[UnitCell.basis_vecs]\n\nr_1 = [0.0, 0.0]\nr_2 = [0.25, 0.5]", uc_str)
        @test count("b_", uc_str) == 2

        for x in (UC2, LAT_MIXED, Bond((1, 2), [1, 0]))
            @test !isempty(sprint(show, x))
            @test !isempty(sprint(show, MIME("text/plain"), x))
        end
    end
end
