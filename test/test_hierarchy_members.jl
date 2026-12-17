# Members of merged hierarchies as the engine writes them from fork tag v2026.07.32 (every member in the place of its
# name), beside the layout of earlier tags. The snapshots are laid out by hand from the description of the two layouts
# in src/io/conf3.jl; the expected answers are the stars of the inner pair the snapshot was made from.
@testset "members of merged hierarchies" begin
    nd = Nbody6Dynamics
    n0 = 12                                        # initial number of bodies; the stars are named 1 to 12
    params = zeros(Float32, 20)
    # stars named 1:12 with unequal masses on a loose grid, a few named ones put together by the caller
    function snapshot(order, places; pairs, masses = Dict{Int,Float64}())
        n = length(order)
        mass = Float32[get(masses, k, 0.010 + 0.001 * order[k]) for k in 1:n]
        pos = zeros(Float32, 3, n)
        for k in 1:n
            pos[:, k] .= get(places, order[k], (1.0 + 0.3 * k, -0.5 * k, 0.2 * k))
        end
        return nd.Snapshot(
            nd.SnapshotHeader(Int32(n), Int32(1), Int32(1), Int32(20), params),
            Int32.(order),
            mass,
            pos,
            zeros(Float32, 3, n),
            Float32[],
            Float32[],
            length(pairs),
            Int32[p[1] for p in pairs],
            Float32[p[2] for p in pairs],
        )
    end
    m(names...) = sum(k -> 0.010 + 0.001 * k, names)
    second(s, p) = nd._bpop_second_inner(s, p, 2 * s.npairs, falses(length(s.mass)))
    census(s) =
        [(Int(s.name[a]), Int(s.name[b])) for (a, b) in nd._bpop_components(s, :ks, 6, 1, 0.1)[1]]

    inner = Dict(1 => (0.0, 0.0, 0.0), 2 => (1e-5, 0.0, 0.0))

    @testset "triple" begin
        order = [1, 3, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12]
        s = snapshot(order, merge(inner, Dict(3 => (2e-4, 0.0, 0.0))); pairs = [(-1, m(1, 2, 3))])
        @test nd._holds_members(s, 1) && !nd._is_deep_slot(s, 1)
        @test s.name[second(s, 1)] == 2 && census(s) == [(1, 2)]
        # an unrelated star between the two, and the outer body nearer than the second inner component
        s = snapshot(
            order,
            merge(inner, Dict(3 => (8e-6, 0.0, 0.0), 7 => (0.0, 5e-6, 0.0)));
            pairs = [(-1, m(1, 2, 3))],
        )
        @test s.name[second(s, 1)] == 2
        # the component is not in the file (its mass is nowhere): none
        s = snapshot(order, inner; pairs = [(-1, m(1, 2, 3))], masses = Dict(3 => 0.0))
        @test second(s, 1) == 0
        # equal masses: every single has the mass of the component, the nearest one is taken
        same = Dict(k => 0.01 for k in 1:12)
        near = merge(inner, Dict(3 => (2e-4, 0.0, 0.0), 7 => (0.0, 5e-6, 0.0)))
        s = snapshot(order, near; pairs = [(-1, 0.03)], masses = same)
        @test s.name[second(s, 1)] == 7
        # a heavy body in the hierarchy: the other members are 8e-6 of its mass and still found
        heavy = Dict(1 => 1.0, 2 => 8e-6, 3 => 9e-6)
        s = snapshot(
            order,
            merge(inner, Dict(3 => (2e-4, 0.0, 0.0)));
            pairs = [(-1, 1.0 + 1.7e-5)],
            masses = heavy,
        )
        @test nd._holds_members(s, 1) && s.name[second(s, 1)] == 2
        # equal masses with a star of twice the mass inside and an unrelated pair of that mass far away: the nearer
        # of the two that close the mass, the star
        equal = Dict(k => 0.01 for k in 1:12)
        equal[5] = 0.02                            # column 5 is star 2
        s = snapshot(
            [1, 3, 8, 9, 2, 4, 5, 6, 7, 10, 11, 12],
            merge(inner, Dict(3 => (2e-4, 0.0, 0.0)));
            pairs = [(-1, 0.04), (n0 + 8, 0.02)],
            masses = equal,
        )
        @test s.name[second(s, 1)] == 2 && census(s) == [(1, 2), (8, 9)]
    end

    @testset "quadruple of two pairs" begin
        outer = Dict(3 => (3e-4, 0.0, 0.0), 4 => (3.1e-4, 0.0, 0.0))
        order = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
        pairs = [(-1, m(1, 2, 3, 4)), (n0 + 3, m(3, 4))]
        s = snapshot(order, merge(inner, outer, Dict(9 => (0.0, 3e-6, 0.0))); pairs)
        @test nd._holds_members(s, 1) && !nd._holds_members(s, 2)
        @test second(s, 1) == 2 && census(s) == [(1, 2), (3, 4)]
        units = nd._departure_units(s)
        @test units.cols[1] == [1, 2] && units.hierarchy[1] && units.complete[1]
        @test units.cols[2] == [3, 4] && !units.hierarchy[2]
        @test sum(units.mass) ≈ sum(Float64, s.mass) rtol = 1e-12
        # the earlier layout: star 2's data at the outer pair's centre of mass under its name, star 2's own name on
        # the outer pair's entry; the file does not hold the component, the nearest single lies outside the slot
        old = snapshot(
            [1, n0 + 3, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
            merge(inner, outer, Dict(n0 + 3 => (3.05e-4, 0.0, 0.0)));
            pairs = [(-1, m(1, 2, 3, 4)), (2, m(3, 4))],
            masses = Dict(2 => m(2)),
        )
        @test !nd._holds_members(old, 1)
        @test second(old, 1) == 0 && census(old) == [(3, 4)]
        # a triple beside it in the same file is read by its masses, whatever the names of the other slots
        beside = snapshot(
            [1, n0 + 3, 3, 4, 5, 11, 6, 7, 8, 9, 10, 12],
            merge(
                inner,
                outer,
                Dict(
                    n0 + 3 => (3.05e-4, 0.0, 0.0),
                    5 => (0.5, 0.0, 0.0),
                    6 => (0.50001, 0.0, 0.0),
                    11 => (0.5002, 0.0, 0.0),
                ),
            );
            pairs = [(-1, m(1, 2, 3, 4)), (2, m(3, 4)), (-5, m(5, 6, 11))],
            masses = Dict(2 => m(2)),
        )
        @test !nd._holds_members(beside, 1) && nd._holds_members(beside, 3)
        @test census(beside) == [(3, 4), (5, 6)]
    end

    @testset "hierarchies of hierarchies" begin
        # [[B(1,2),S3],S4]: star 3 in the slot, 2 and 4 among the singles; the name is lowered by 2 N₀
        places = merge(inner, Dict(3 => (2e-4, 0.0, 0.0), 4 => (4e-3, 0.0, 0.0)))
        order = [1, 3, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12]
        deep_pairs = [(-2n0 - 1, m(1, 2, 3, 4))]
        s = snapshot(order, places; pairs = deep_pairs)
        @test nd._is_deep_slot(s, 1) && nd._holds_members(s, 1)
        @test s.name[second(s, 1)] == 2 && census(s) == [(1, 2)]
        # every star has its own place in the products that go by name
        @test [nd._imbh_index(s, k) for k in (1, 2, 3, 4)] == [1, 3, 2, 4]
        @test nd._imbh_in_hierarchy(s, 2) && nd._imbh_in_hierarchy(s, 3)
        @test nd._ghost_hierarchy_members!(s) == (; parked = 0, ghost_pair_stars = 0, slots = 0)
        # all four belong to the hierarchy, no other star does
        @test [nd._imbh_in_hierarchy(s, c) for c in 1:12] == [fill(true, 4); fill(false, 8)]
        # the inner pair at apocentre, the first-level outer star nearer to star 1 than star 2 is (a stable
        # system: m = 0.1, 1, 0.1, e = 0.9, outer distance 2.9 a): still the pair (1, 2)
        wide = Dict(
            1 => (-1.727e-5, 0.0, 0.0),
            2 => (1.73e-6, 0.0, 0.0),
            3 => (-2.9e-5, 0.0, 0.0),
            4 => (4e-3, 0.0, 0.0),
        )
        light = Dict(1 => 0.1, 2 => 0.102, 3 => 1.0, 4 => 0.103)           # columns: stars 1, 3, 2, 4
        s = snapshot(order, wide; pairs = [(-2n0 - 1, 1.305)], masses = light)
        @test s.name[second(s, 1)] == 2 && census(s) == [(1, 2)]
        # an unrelated star inside the outer orbit is no member
        s = snapshot(order, merge(places, Dict(9 => (1e-3, 0.0, 0.0))); pairs = deep_pairs)
        @test s.name[second(s, 1)] == 2 &&
              !nd._imbh_in_hierarchy(s, 9) &&
              nd._imbh_in_hierarchy(s, 4)
        # no set of bodies has the mass of the entry: no pair is formed, every star keeps its own place
        s = snapshot(order, places; pairs = [(-2n0 - 1, m(1, 2, 3, 4) + 0.0031)])
        @test nd._holds_members(s, 1) && second(s, 1) == 0 && nd._imbh_index(s, 3) == 2
        # [[B(1,2),B(3,4)],S5]: the inner pair is the slot, the pair that joined it has its own
        s = snapshot(
            1:12,
            merge(
                inner,
                Dict(3 => (3e-4, 0.0, 0.0), 4 => (3.1e-4, 0.0, 0.0), 5 => (6e-3, 0.0, 0.0)),
            );
            pairs = [(-2n0 - 1, m(1, 2, 3, 4, 5)), (n0 + 3, m(3, 4))],
        )
        @test second(s, 1) == 2 && census(s) == [(1, 2), (3, 4)]
        # the outer pair and the star that joined last are members
        @test [nd._imbh_in_hierarchy(s, c) for c in 1:12] == [fill(true, 5); fill(false, 7)]
        # [[B(1,2),S3],B(4,5)]: a pair and a star beside the slot as well, but the star is the nearer one
        s = snapshot(
            [1, 3, 4, 5, 2, 6, 7, 8, 9, 10, 11, 12],
            merge(places, Dict(4 => (6e-3, 0.0, 0.0), 5 => (6.01e-3, 0.0, 0.0)));
            pairs = [(-2n0 - 1, m(1, 2, 3, 4, 5)), (n0 + 4, m(4, 5))],
        )
        @test s.name[second(s, 1)] == 2 && census(s) == [(1, 2), (4, 5)]
        # [[B(1,2),S3],[B(4,5),S6]]: the slot of the hierarchy that joined is a triple of its own
        s = snapshot(
            [1, 3, 4, 6, 2, 5, 7, 8, 9, 10, 11, 12],
            merge(
                places,
                Dict(4 => (6e-3, 0.0, 0.0), 5 => (6.01e-3, 0.0, 0.0), 6 => (6.2e-3, 0.0, 0.0)),
            );
            pairs = [(-2n0 - 1, m(1, 2, 3, 4, 5, 6)), (-4, m(4, 5, 6))],
        )
        @test nd._holds_members(s, 1) && nd._holds_members(s, 2)
        @test census(s) == [(1, 2), (4, 5)]
        # the earlier layout as read_conf3 gives it (a member at the ghost coordinate with its mass) and as
        # read_all_conf3 does (the first star stands for the inner system): the members are not in the file
        ghost = Dict(2 => (1.0e6, 0.0, 0.0), 4 => (1.0e6, 0.0, 0.0))
        old = snapshot(order, merge(places, ghost); pairs = deep_pairs)
        @test !nd._holds_members(old, 1) && second(old, 1) == 0 && isempty(census(old))
        @test nd._imbh_index(old, 3) == 0 && nd._imbh_index(old, 1) == 1
        @test nd._ghost_hierarchy_members!(old) == (; parked = 2, ghost_pair_stars = 0, slots = 1)
        @test !nd._holds_members(old, 1) && second(old, 1) == 0
        @test nd._imbh_index(old, 3) == 0
        # a hierarchy that another one absorbed, both stars massless: no member
        absorbed = snapshot(order, places; pairs = deep_pairs, masses = Dict(1 => 0.0, 2 => 0.0))
        @test !nd._holds_members(absorbed, 1)
    end
end
