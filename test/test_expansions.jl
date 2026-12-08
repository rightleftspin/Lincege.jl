@testset verbose = true "Expansions" begin

        @testset "Square Lattice pipeline" begin
                m_order = 3
                lattice = SiteExpansionLattice(m_order, square_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)

                expansion = Expansion(iso_clusters, lattice)
                summation!(expansion, m_order)

                @test Set(values(weights(expansion, 1))) == Set((1.0))
                @test Set(values(weights(expansion, 2))) == Set((-4.0, 2.0))
                @test Set(values(weights(expansion, 3))) == Set((6.0, -12.0, 6.0))

        end

        @testset "Kagome Lattice pipeline" begin
                m_order = 3
                lattice = SiteExpansionLattice(m_order, kagome_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)

                expansion = Expansion(iso_clusters, lattice)
                summation!(expansion, m_order)

                @test Set([round(v, digits=6) for v in values(weights(expansion, 1))]) == Set((1.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 2))]) == Set((-4.0, 2.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 3))]) == Set((6.0, -10.0, round(2 / 3, digits=6), 4.0))
        end

        @testset "Pyrochlore Lattice Unit Cell pipeline" begin
                m_order = 3
                lattice = StrongClusterExpansionLattice(m_order, pyro_exp_uc_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)

                expansion = Expansion(iso_clusters, lattice)
                summation!(expansion, m_order)

                @test Set([round(v, digits=6) for v in values(weights(expansion, 1))]) == Set((1.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 2))]) == Set((0.25, -1.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 3))]) == Set((-3.0, 1.5, 0.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 4))]) == Set((16.5, -27.0, 10.5, 1.0, 1.0, 0.0))
        end

        @testset "Square Lattice Cluster pipeline" begin
                m_order = 3
                lattice = WeakClusterExpansionLattice(m_order, square_cluster_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)

                expansion = Expansion(iso_clusters, lattice)
                summation!(expansion, m_order)

                @test Set([round(v, digits=6) for v in values(weights(expansion, 1))]) == Set((1.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 2))]) == Set((0.5, -2.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 3))]) == Set((-2.0, 1.0, 1.0))
                @test Set([round(v, digits=6) for v in values(weights(expansion, 4))]) == Set((3.0, -6.0, 2.0, 1.0, 0.0))
        end

        @testset "Single-site weights" begin
                @testset "WeakClusterExpansionLattice (SymmetricClusterSet)" begin
                        m_order = 3
                        lattice = WeakClusterExpansionLattice(m_order, square_cluster_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        sym_clusters = SymmetricClusterSet(lattice, :Square)
                        reduce_clusters!(sym_clusters, trans_clusters)
                        expansion = Expansion(sym_clusters, lattice)
                        summation!(expansion, m_order)

                        @test Set([round(v, digits=6) for v in values(weights(expansion, 1))]) == Set((1.0))
                end

                @testset "FiniteWeakClusterExpansionLattice (SymmetricClusterSet)" begin
                        m_order = 3
                        lattice = FiniteWeakClusterExpansionLattice((3, 3), square_cluster_uc, m_order)
                        connected_clusters = ConnectedClusterSet(lattice)
                        clusters_from_lattice!(connected_clusters, lattice)
                        sym_clusters = SymmetricClusterSet(lattice, :Square)
                        reduce_clusters!(sym_clusters, connected_clusters)
                        expansion = Expansion(sym_clusters, lattice)
                        summation!(expansion, m_order)

                        @test Set([round(v, digits=6) for v in values(weights(expansion, 1))]) == Set((1.0))
                end

                @testset "StrongClusterExpansionLattice with unequal site colors (IsomorphicClusterSet)" begin
                        m_order = 2
                        two_color_uc = ExpansionUnitCell(pyro_exp_uc_uc.basis, pyro_exp_uc_uc.primitive_vectors, [[1, 1, 1, 2]],
                                pyro_exp_uc_uc.translation_labels, pyro_exp_uc_uc.bonds, pyro_exp_uc_uc.expansion_bonds)
                        lattice = StrongClusterExpansionLattice(m_order, two_color_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        iso_clusters = IsomorphicClusterSet(lattice)
                        reduce_clusters!(iso_clusters, trans_clusters)
                        expansion = Expansion(iso_clusters, lattice)
                        summation!(expansion, m_order)

                        @test Set([round(v, digits=6) for v in values(weights(expansion, 1))]) == Set((0.75, 0.25))
                end
        end

        @testset "write_to_json" begin
                expected_keys = ["bonds", "cluster_hash", "coordinates",
                        "n_sites", "order", "site_colors", "weights"]

                @testset "SiteExpansionLattice" begin
                        m_order = 3
                        lattice = SiteExpansionLattice(m_order, square_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        iso_clusters = IsomorphicClusterSet(lattice)
                        reduce_clusters!(iso_clusters, trans_clusters)
                        expansion = Expansion(iso_clusters, lattice)
                        summation!(expansion, m_order)

                        mktempdir() do dir
                                path = joinpath(dir, "expansion.json")
                                write_to_json(expansion, lattice, path)
                                data = JSON.parse(read(path, String))

                                @test length(data) == length(iso_clusters)

                                for entry in data
                                        @test sort(collect(keys(entry))) == expected_keys
                                end

                                order1 = filter(e -> e["n_sites"] == 1, data)
                                @test length(order1) == 1
                                @test length(order1[1]["bonds"]) == 0
                                @test order1[1]["weights"] == [1, -4, 6]

                                order2 = filter(e -> e["n_sites"] == 2, data)
                                @test length(order2) == 1
                                @test length(order2[1]["bonds"]) == 1
                                @test order2[1]["bonds"][1][end] == 1
                                @test order2[1]["weights"] == [0, 2, -12]

                                order3 = filter(e -> e["n_sites"] == 3, data)
                                @test length(order3) == 1
                                @test length(order3[1]["bonds"]) == 2
                                @test order3[1]["bonds"][1][end] == 1
                                @test order3[1]["weights"] == [0, 0, 6]
                        end
                end

                @testset "StrongClusterExpansionLattice" begin
                        m_order = 2
                        lattice = StrongClusterExpansionLattice(m_order, pyro_exp_uc_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        iso_clusters = IsomorphicClusterSet(lattice)
                        reduce_clusters!(iso_clusters, trans_clusters)
                        expansion = Expansion(iso_clusters, lattice)
                        summation!(expansion, m_order)

                        mktempdir() do dir
                                path = joinpath(dir, "expansion.json")
                                write_to_json(expansion, lattice, path)
                                data = JSON.parse(read(path, String))

                                @test length(data) == length(iso_clusters) + n_unique_sites(iso_clusters)

                                for entry in data
                                        @test sort(collect(keys(entry))) == expected_keys
                                end

                                order1 = filter(e -> e["order"] == 1, data)
                                @test !isempty(order1)
                                @test all(e -> e["n_sites"] == 1, order1)
                                @test length(order1[1]["bonds"]) == 0
                                @test order1[1]["weights"] == [1, -1, 0]

                                order2 = filter(e -> e["order"] == 2, data)
                                @test length(order2) == 1
                                @test length(order2[1]["bonds"]) == 6
                                @test order2[1]["bonds"][1][end] == 1
                                @test order2[1]["weights"] == [0, 0.25, -3.0]

                                order3 = filter(e -> e["order"] == 3, data)
                                @test length(order3) == 1
                                @test length(order3[1]["bonds"]) == 13
                                @test order3[1]["bonds"][1][end] == 1
                                @test order3[1]["weights"] == [0, 0, 1.5]
                        end
                end

                @testset "WeakClusterExpansionLattice" begin
                        m_order = 2
                        lattice = WeakClusterExpansionLattice(m_order, square_cluster_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        iso_clusters = IsomorphicClusterSet(lattice)
                        reduce_clusters!(iso_clusters, trans_clusters)
                        expansion = Expansion(iso_clusters, lattice)
                        summation!(expansion, m_order)

                        mktempdir() do dir
                                path = joinpath(dir, "expansion.json")
                                write_to_json(expansion, iso_clusters, lattice, path)
                                data = JSON.parse(read(path, String))

                                @test length(data) == length(iso_clusters) + n_unique_sites(iso_clusters)

                                for entry in data
                                        @test sort(collect(keys(entry))) == expected_keys
                                end

                                order1 = filter(e -> e["order"] == 1, data)
                                @test !isempty(order1)
                                @test all(e -> e["n_sites"] == 1, order1)
                                @test length(order1[1]["bonds"]) == 0
                                @test order1[1]["weights"] == [1, -2, 1]

                                order2 = filter(e -> e["order"] == 2, data)
                                @test length(order2) == 1
                                @test length(order2[1]["bonds"]) == 4
                                @test order2[1]["bonds"][1][end] == 1
                                @test order2[1]["weights"] == [0, 0.5, -2]

                                order3 = filter(e -> e["order"] == 3, data)
                                @test length(order3) == 1
                                @test length(order3[1]["bonds"]) == 8
                                @test order3[1]["bonds"][1][end] == 1
                                @test order3[1]["weights"] == [0, 0, 1]
                        end
                end

                @testset "WeakClusterExpansionLattice bonds belong to cluster units" begin
                        m_order = 4
                        lattice = WeakClusterExpansionLattice(m_order, square_cluster_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        iso_clusters = IsomorphicClusterSet(lattice)
                        reduce_clusters!(iso_clusters, trans_clusters)
                        expansion = Expansion(iso_clusters, lattice)
                        summation!(expansion, m_order)

                        mktempdir() do dir
                                path = joinpath(dir, "expansion.json")
                                write_to_json(expansion, iso_clusters, lattice, path)
                                data = JSON.parse(read(path, String))

                                @test all(e -> length(e["bonds"]) == 4 * (e["order"] - 1), data)
                        end
                end

                @testset "FiniteWeakClusterExpansionLattice bonds belong to cluster units" begin
                        m_order = 3
                        lattice = FiniteWeakClusterExpansionLattice((3, 3), square_cluster_uc, m_order)
                        connected_clusters = ConnectedClusterSet(lattice)
                        clusters_from_lattice!(connected_clusters, lattice)
                        iso_clusters = IsomorphicClusterSet(lattice)
                        reduce_clusters!(iso_clusters, connected_clusters)
                        expansion = Expansion(iso_clusters, lattice)
                        summation!(expansion, m_order)

                        mktempdir() do dir
                                path = joinpath(dir, "expansion.json")
                                write_to_json(expansion, iso_clusters, lattice, path)
                                data = JSON.parse(read(path, String))

                                @test all(e -> length(e["bonds"]) == 4 * (e["order"] - 1), data)
                        end
                end

                @testset "WeakClusterExpansionLattice bonds belong to cluster units (SymmetricClusterSet)" begin
                        m_order = 4
                        lattice = WeakClusterExpansionLattice(m_order, square_cluster_uc)
                        trans_clusters = TranslationClusterSet(lattice)
                        clusters_from_lattice!(trans_clusters, lattice)
                        sym_clusters = SymmetricClusterSet(lattice, :Square)
                        reduce_clusters!(sym_clusters, trans_clusters)
                        expansion = Expansion(sym_clusters, lattice)
                        summation!(expansion, m_order)

                        mktempdir() do dir
                                path = joinpath(dir, "expansion.json")
                                write_to_json(expansion, sym_clusters, lattice, path)
                                data = JSON.parse(read(path, String))

                                @test all(e -> length(e["bonds"]) == 4 * (e["order"] - 1), data)
                        end
                end
        end

        @testset "write_to_json isomorphic + symmetric relation" begin
                m_order = 3
                lattice = SiteExpansionLattice(m_order, square_uc)

                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)

                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)
                sym_clusters = SymmetricClusterSet(lattice, :Square)
                reduce_clusters!(sym_clusters, trans_clusters)

                iso_expansion = Expansion(iso_clusters, lattice)
                summation!(iso_expansion, m_order)
                sym_expansion = Expansion(sym_clusters, lattice)
                summation!(sym_expansion, m_order)

                adj = bond_matrix(lattice)
                colors = Lincege.get_site_colors(lattice)
                canon = Dict{UInt,Tuple}()
                for c in Iterators.flatten((collect(iso_clusters), collect(sym_clusters)))
                        h, perm = Lincege.ghash_with_permutation(iso_clusters.hasher, c.vertices)
                        order = sortperm(collect(perm))
                        v = collect(c.vertices)
                        form = (adj[v, v][order, order], collect(colors[v])[order])
                        if haskey(canon, h)
                                @test canon[h] == form
                        else
                                canon[h] = form
                        end
                end

                mktempdir() do dir
                        path = joinpath(dir, "related.json")
                        write_to_json(iso_expansion, iso_clusters, sym_expansion, sym_clusters, lattice, path)
                        data = JSON.parse(read(path, String))

                        @test length(data) == length(iso_clusters)

                        for entry in data
                                @test haskey(entry, "canonical_bonds")
                                @test haskey(entry, "canonical_site_colors")
                                @test haskey(entry, "related_symmetric")
                        end

                        total_related = sum(length(entry["related_symmetric"]) for entry in data)
                        @test total_related == length(sym_clusters)

                        for entry in data
                                n = entry["n_sites"]
                                for rel in entry["related_symmetric"]
                                        @test length(rel["permuted_coordinates"]) == n
                                        @test haskey(rel, "weights")
                                end
                        end
                end
        end

        @testset "write_to_json isomorphic + symmetric relation (WeakClusterExpansionLattice)" begin
                m_order = 4
                lattice = WeakClusterExpansionLattice(m_order, square_cluster_uc)

                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)

                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)
                sym_clusters = SymmetricClusterSet(lattice, :Square)
                reduce_clusters!(sym_clusters, trans_clusters)

                iso_expansion = Expansion(iso_clusters, lattice)
                summation!(iso_expansion, m_order)
                sym_expansion = Expansion(sym_clusters, lattice)
                summation!(sym_expansion, m_order)

                mktempdir() do dir
                        path = joinpath(dir, "related.json")
                        write_to_json(iso_expansion, iso_clusters, sym_expansion, sym_clusters, lattice, path)
                        data = JSON.parse(read(path, String))

                        @test length(data) == length(iso_clusters) + n_unique_sites(iso_clusters)
                        @test all(e -> length(e["canonical_bonds"]) == 4 * (e["order"] - 1), data)

                        total_related = sum(length(entry["related_symmetric"]) for entry in data)
                        @test total_related == length(sym_expansion.expansion_clusters)
                end
        end

        @testset "write_to_txt_file" begin
                for (name, lattice, m_order) in (
                        ("SiteExpansionLattice", SiteExpansionLattice(3, square_uc), 3),
                        ("StrongClusterExpansionLattice", StrongClusterExpansionLattice(2, pyro_exp_uc_uc), 2),
                        ("WeakClusterExpansionLattice", WeakClusterExpansionLattice(2, square_cluster_uc), 2),
                )
                        @testset "$name" begin
                                trans_clusters = TranslationClusterSet(lattice)
                                clusters_from_lattice!(trans_clusters, lattice)
                                iso_clusters = IsomorphicClusterSet(lattice)
                                reduce_clusters!(iso_clusters, trans_clusters)
                                expansion = Expansion(iso_clusters, lattice)
                                summation!(expansion, m_order)

                                mktempdir() do dir
                                        json_path = joinpath(dir, "expansion.json")
                                        txt_path = joinpath(dir, "expansion.txt")
                                        if lattice isa WeakClusterExpansionLattice
                                                write_to_json(expansion, iso_clusters, lattice, json_path)
                                                write_to_txt_file(expansion, iso_clusters, lattice, txt_path)
                                        else
                                                write_to_json(expansion, lattice, json_path)
                                                write_to_txt_file(expansion, lattice, txt_path)
                                        end
                                        data = JSON.parse(read(json_path, String))
                                        lines = readlines(txt_path)

                                        @test startswith(first(lines), "# n_sites : cluster_hash")
                                        records = [strip.(split(line, ':'; keepempty=true)) for line in lines[2:end]]
                                        expected = Dict(entry["cluster_hash"] => entry for entry in data)
                                        @test length(records) == length(data)
                                        @test Set(row[2] for row in records) == Set(keys(expected))

                                        for row in records
                                                @test length(row) == 7
                                                entry = expected[row[2]]
                                                bonds = collect.(Iterators.partition(parse.(Int, split(row[3])), 3))
                                                coordinates = [parse.(Float64, split(m.captures[1], ','))
                                                        for m in eachmatch(r"\(([^()]*)\)", row[4])]
                                                @test parse(Int, row[1]) == entry["n_sites"]
                                                @test bonds == entry["bonds"]
                                                @test coordinates == entry["coordinates"]
                                                @test parse.(Int, split(row[5])) == entry["site_colors"]
                                                @test parse.(Float64, split(row[6])) == entry["weights"]
                                                @test parse(Int, row[7]) == entry["order"]
                                        end
                                end
                        end
                end
        end

        @testset "write_to_txt_file isomorphic + symmetric relation" begin
                m_order = 3
                lattice = SiteExpansionLattice(m_order, square_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)
                sym_clusters = SymmetricClusterSet(lattice, :Square)
                reduce_clusters!(sym_clusters, trans_clusters)

                iso_expansion = Expansion(iso_clusters, lattice)
                summation!(iso_expansion, m_order)
                sym_expansion = Expansion(sym_clusters, lattice)
                summation!(sym_expansion, m_order)

                mktempdir() do dir
                        json_path = joinpath(dir, "related.json")
                        txt_path = joinpath(dir, "related.txt")
                        write_to_json(iso_expansion, iso_clusters, sym_expansion, sym_clusters, lattice, json_path)
                        write_to_txt_file(iso_expansion, iso_clusters, sym_expansion, sym_clusters, lattice, txt_path)
                        data = JSON.parse(read(json_path, String))
                        lines = readlines(txt_path)

                        @test startswith(lines[1], "# isomorphic :")
                        @test startswith(lines[2], "# symmetric :")
                        records = [strip.(split(line, ':'; keepempty=true)) for line in lines[3:end]]
                        iso_rows = filter(row -> row[1] == "isomorphic", records)
                        sym_rows = filter(row -> row[1] == "symmetric", records)
                        expected = Dict(entry["cluster_hash"] => entry for entry in data)
                        related = Dict((entry["cluster_hash"], cluster["cluster_hash"]) => cluster
                                for entry in data for cluster in entry["related_symmetric"])

                        @test length(records) == length(data) + length(sym_clusters)
                        @test length(iso_rows) == length(iso_clusters)
                        @test length(sym_rows) == length(sym_clusters)
                        @test Set(row[3] for row in iso_rows) == Set(keys(expected))
                        @test Set((row[2], row[3]) for row in sym_rows) == Set(keys(related))

                        for row in iso_rows
                                @test length(row) == 7
                                entry = expected[row[3]]
                                bonds = collect.(Iterators.partition(parse.(Int, split(row[4])), 3))
                                @test parse(Int, row[2]) == entry["n_sites"]
                                @test bonds == entry["canonical_bonds"]
                                @test parse.(Int, split(row[5])) == entry["canonical_site_colors"]
                                @test parse.(Float64, split(row[6])) == entry["weights"]
                                @test parse(Int, row[7]) == entry["order"]
                        end

                        for row in sym_rows
                                @test length(row) == 5
                                cluster = related[(row[2], row[3])]
                                coordinates = [parse.(Float64, split(m.captures[1], ','))
                                        for m in eachmatch(r"\(([^()]*)\)", row[4])]
                                @test coordinates == cluster["permuted_coordinates"]
                                @test parse.(Float64, split(row[5])) == cluster["weights"]
                        end
                end
        end

        @testset "import_from_json round-trip (SiteExpansionLattice)" begin
                m_order = 3
                lattice = SiteExpansionLattice(m_order, square_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)
                expansion = Expansion(iso_clusters, lattice)
                summation!(expansion, m_order)

                mktempdir() do dir
                        path = joinpath(dir, "expansion.json")
                        write_to_json(expansion, lattice, path)
                        raw = JSON.parse(read(path, String))
                        imported = import_from_json(path)

                        @test length(imported) == length(iso_clusters)
                        @test length(imported) == length(raw)

                        expansion_hashes = Set(Iterators.flatten(expansion.order_ids))
                        @test Set(c.cluster_hash for c in imported) == expansion_hashes

                        raw_by_hash = Dict(e["cluster_hash"] => e for e in raw)
                        for c in imported
                                key = string(c.cluster_hash)
                                @test haskey(raw_by_hash, key)
                                e = raw_by_hash[key]
                                @test c.order == e["order"]
                                @test c.n_sites == e["n_sites"]
                                @test c.site_colors == Int.(e["site_colors"])
                                @test length(c.bonds) == length(e["bonds"])
                                for (b, eb) in zip(c.bonds, e["bonds"])
                                        @test [b[1], b[2], b[3]] == Int.(eb)
                                end
                                @test isapprox(c.weights, Float64.(e["weights"]))
                        end
                end
        end

        @testset "import_from_json_by_order (SiteExpansionLattice)" begin
                m_order = 3
                lattice = SiteExpansionLattice(m_order, square_uc)
                trans_clusters = TranslationClusterSet(lattice)
                clusters_from_lattice!(trans_clusters, lattice)
                iso_clusters = IsomorphicClusterSet(lattice)
                reduce_clusters!(iso_clusters, trans_clusters)
                expansion = Expansion(iso_clusters, lattice)
                summation!(expansion, m_order)

                mktempdir() do dir
                        path = joinpath(dir, "expansion.json")
                        write_to_json(expansion, lattice, path)

                        by_order = import_from_json_by_order(path)
                        flat = import_from_json(path)

                        for order in eachindex(by_order)
                                @test all(c -> c.order == order, by_order[order])
                        end
                        @test sum(length, by_order) == length(flat)
                end
        end

        @testset "Resummations" begin
                # Alternating harmonic series: partial sums converge to log(2).
                n_orders = 30
                terms = [(-1.0)^(n + 1) / n for n in 1:n_orders]
                energy = [[t] for t in terms]
                specific_heat = [[0.0] for _ in terms]
                entropy = [[0.0] for _ in terms]
                temperatures = [1.0]
                result = NLCEResult(temperatures, energy, specific_heat, entropy, n_orders)

                @testset "euler_resummation" begin
                        resum = euler_resummation(result, 1)
			@test length(resum.energy) == n_orders + 1
                        @test isapprox(abs(resum.energy[end][1]), log(2), atol = 1e-6)
                end

                @testset "wynn_resummation" begin
                        resum = wynn_resummation(result, 6)
			@test length(resum.energy) == n_orders + 1
                        @test isapprox(resum.energy[end][1], log(2), atol = 1e-6)
                end

                @testset "apply_resummations" begin
                        chained = apply_resummations(result, [(:Euler, 1), (:Wynn, 5)])
			@test length(chained.energy) == n_orders + 2
                        @test isapprox(chained.energy[end][1], log(2), atol = 1e-6)
                        @test_throws ErrorException apply_resummations(result, [(:Unknown, 1)])
                end
        end

end # Expansions
