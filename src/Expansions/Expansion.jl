"""
    Expansion(clusters, lattice, max_order)

Arbitrary expansion of clusters in the NLCE sense, contains the weights necessary to perform the NLCE summation.
"""
struct Expansion <: AbstractExpansion
        expansion_clusters::Dict{UInt,ExpansionCluster}
        order_ids::Vector{Vector{UInt}}
        order_offset::Int
end

function _build_site_expansion(clusters::AbstractClusterSet, lattice::AbstractLattice)
        expansion_clusters = Dict{UInt,ExpansionCluster}()
        sizehint!(expansion_clusters, length(clusters))
        order_ids = [Vector{UInt}() for _ in 1:max_order(lattice)]

        cluster_vec = collect(clusters)
        results = Vector{ExpansionCluster}(undef, length(cluster_vec))
        @threads for i in eachindex(cluster_vec)
                results[i] = ExpansionCluster(cluster_vec[i], clusters, lattice)
        end
        for (cluster, ec) in zip(cluster_vec, results)
                push!(order_ids[length(cluster)], cluster.ghash)
                expansion_clusters[cluster.ghash] = ec
        end

        Expansion(expansion_clusters, order_ids, 0)
end

_single_site_representatives(lattice::AbstractClusterExpansionLattice) =
        unique(lv -> get_labels(lattice)[lv], eachindex(get_labels(lattice)))
_single_site_representatives(lattice::AbstractFiniteClusterExpansionLattice) = 1:n_unique_sites(lattice)

function _build_cluster_expansion(clusters::AbstractClusterSet, lattice::AbstractLattice)
        expansion_clusters = Dict{UInt,ExpansionCluster}()
        sizehint!(expansion_clusters, length(clusters) + n_unique_sites(clusters))
        order_ids = [Vector{UInt}() for _ in 1:(max_order(lattice)+1)]

        single_site_vertices = Dict{UInt,Int}()
        single_site_counts = Dict{UInt,Int}()
        for lv in _single_site_representatives(lattice)
                lv_hash = ghash(clusters, LatticeVertices(lv))

                if !haskey(single_site_vertices, lv_hash)
                        single_site_vertices[lv_hash] = lv
                        push!(order_ids[1], lv_hash)
                end

                single_site_counts[lv_hash] = get(single_site_counts, lv_hash, 0) + 1
        end
        for lv_hash in order_ids[1]
                expansion_clusters[lv_hash] = ExpansionCluster(single_site_vertices[lv_hash], lv_hash, single_site_counts[lv_hash] / n_unique_sites(lattice))
        end

        cluster_vec = collect(clusters)
        results = Vector{ExpansionCluster}(undef, length(cluster_vec))
        @threads for i in eachindex(cluster_vec)
                results[i] = ExpansionCluster(cluster_vec[i], clusters, lattice)
        end
        for (cluster, ec) in zip(cluster_vec, results)
                push!(order_ids[length(cluster)+1], cluster.ghash)
                expansion_clusters[cluster.ghash] = ec
        end

        Expansion(expansion_clusters, order_ids, 1)
end

function Expansion(clusters::AbstractClusterSet, lattice::SiteExpansionLattice)
        _build_site_expansion(clusters, lattice)
end

function Expansion(clusters::AbstractClusterSet, lattice::FiniteLattice)
        _build_site_expansion(clusters, lattice)
end

function Expansion(clusters::AbstractClusterSet, lattice::AbstractClusterExpansionLattice)
        _build_cluster_expansion(clusters, lattice)
end

function Expansion(clusters::AbstractClusterSet, lattice::AbstractFiniteClusterExpansionLattice)
        _build_cluster_expansion(clusters, lattice)
end

Base.getindex(e::Expansion, cluster_hash::UInt) = e.expansion_clusters[cluster_hash]
each_order(e::Expansion, max_order::Int) = @view e.order_ids[1:max_order]
order_offset(e::Expansion) = e.order_offset

"""
    weights(e::Expansion, order::Int) -> Dict{UInt, Float64}

Return the NLCE weights at the given `order` for all clusters.
Call `summation!` first to populate the underlying weights.
"""
function weights(e::Expansion, order::Int)
        result = Dict{UInt,Float64}()
        for ch in e.order_ids[order]
                cluster = e.expansion_clusters[ch]
                cluster_lattice_constant = cluster.lattice_constant
                for (k, v) in cluster.weights
                        result[k] = get(result, k, 0.0) + cluster_lattice_constant * v
                end
        end
        result
end
