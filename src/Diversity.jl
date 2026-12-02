# SPDX-License-Identifier: BSD-2-Clause

__precompile__()

"""
    Diversity package

The main **Diversity** package provides basic numbers-equivalent
diversity measures (described in
[Hill, 1973](http://www.jstor.org/stable/1934352)),
similarity-sensitive diversity measures (generalised from Hill, and
described in
[Leinster and Cobbold, 2012](http://www.esajournals.org/doi/abs/10.1890/10-2402.1)),
and related alpha, beta and gamma diversity measures at the level of
the metacommunity and its component subcommunities (generalised in
turn from Leinster and Cobbold, and described in
[Reeve et al, 2014](http://arxiv.org/abs/1404.6520)). The diversity
functions exist both with unicode names (e.g. ```ᾱ()```), which are
not automatically exported (as we feel they are too short) and with
matching longer ASCII names (e.g. ```NormalisedAlpha()```), which are.
We also provide functions to calculate appropriate
```subcommunityDiversity()``` and ```metacommunityDiversity()```
values for each measure, and a general ```diversity()``` function to
extract any diversity measure at a series of scales.
"""
module Diversity

using Compat: @compat

"""
    Diversity.API submodule

The `Diversity.API` submodule should be `import`ed if you want to create a
new type, partition or metacommunity subtype. Otherwise it can be
ignored.
"""
module API
include("API.jl")
# Base types
export AbstractPartition, AbstractTypes, AbstractMetacommunity

# Base class and functions required for each partition
export _getsubcommunitynames # required
export _countsubcommunities  # optional
export _subsetpartition      # optional

# Base class and functions required for each type
export _gettypenames, _calcsimilarity                 # required
export _counttypes, _calcabundance, _calcordinariness # optional
export _getdiversityname, _addedoutputcols, _getaddedoutput # optional
export _subsettypes                                         # optional
export _hassimilarity                                 # optional

# Base class and functions required for each metacommunity
export _gettypes, _getpartition, _getabundance  # required
export _getmetaabundance, _getweight            # optional
export _getordinariness!, _getmetaordinariness! # optional
export _getscale                                # optional

# Function with minimal default implementation for types and partitions
export floattypes
# Functions with standard implementations
export typematch, mcmatch
end

# Add in our user interface and the EcoBase higher level interface
include("Interface.jl")
export gettypes, getpartition
export counttypes, countsubcommunities
export gettypenames, getsubcommunitynames
export getabundance, getmetaabundance, getweight
export getordinariness!, getmetaordinariness!
export hassimilarity, calcsimilarity # Needed because it sometimes doesn't exist unless requested
export getdiversityname, addedoutputcols, getaddedoutput

# Inheritance from EcoBase
include("EcoBase.jl")

include("Iterators.jl")
export TypeIterator, SubcommunityIterator

include("Types.jl")
export UniqueTypes, Species, Taxonomy, GeneralTypes

include("Partition.jl")
export Subcommunities, Onecommunity

include("Metacommunity.jl")
export Metacommunity
export inddiv, subdiv, metadiv

include("EffectiveNumbers.jl")
export qD, qDZ
@compat public powermean

include("DiversityMeasure.jl")
export DiversityLevel
export individualDiversity, subcommunityDiversity, metacommunityDiversity
export DiversityMeasure, PowerMeanMeasure, RelativeEntropyMeasure
export RawAlpha, NormalisedAlpha
export RawBeta, NormalisedBeta, RawRho, NormalisedRho
export Gamma

"""
    Diversity.ShortNames submodule

We do not directly export `ᾱ`, `α`, `β̄`, `β`, `ρ̄`, `ρ`, `γ` as
they're too short. `γ` actually can't be exported like this -
it'll always just be `Shortnames.γ`, so we export `Γ` instead.

All of these can only be accessed via `Diversity.ShortNames`.
"""
module ShortNames
using Diversity

const α = RawAlpha
const ᾱ = NormalisedAlpha
const β = RawBeta
const β̄ = NormalisedBeta
const ρ = RawRho
const ρ̄ = NormalisedRho
const γ = Gamma

export α, ᾱ, β, β̄, ρ, ρ̄
const Γ = Gamma
export Γ

end

export getName, getASCIIName, getFullName

# From Phylo
"""
    AbstractPhyloTypes{Tree}

Abstract supertype for types whose similarity comes from a phylogeny `Tree`,
so that diversity is measured over evolutionary history rather than over
species treated as wholly distinct. Concrete subtypes are provided by the
`DiversityPhyloExt` extension, when `Phylo` is loaded.
"""
abstract type AbstractPhyloTypes{Tree} <:
              Diversity.API.AbstractTypes end

"""
    PhyloBranches{Tree} <: AbstractPhyloTypes{Tree}
    PhyloBranches(tree[, leaforder])

Abstract supertype for phylogenetic types that expand a tree into the ancestral
**branches** leading to each species, and measure diversity over those branches.
The concrete type is supplied by the `DiversityPhyloExt` extension, so the
constructor works once `Phylo` is loaded.

The species are the raw types and the branches the processed ones, grouped by
species. Row `i` of the abundances given to a [`Metacommunity`](@ref) over
`phy::PhyloBranches` is the species `gettypenames(phy, true)[i]`: the order of
`leaforder`, or by default the order in which a preorder traversal of `tree`
reaches its leaves.

- `tree`: a `Phylo` tree whose leaves are the species, or a `TreeSet` holding
  one such tree
- `leaforder`: the leaf names in the order the abundance rows give the species,
  naming every leaf of the tree exactly once
"""
abstract type PhyloBranches{Tree} <: Diversity.AbstractPhyloTypes{Tree} end

"""
    PhyloDistances{Tree} <: AbstractPhyloTypes{Tree}
    PhyloDistances(tree[, leaforder]; transform = :linear, k = 1,
                   normalise = true)

Phylogenetic types that keep the **species** (the leaves of the tree) as the
types, with a similarity derived from the patristic distance between them - the
length of the path joining them through the tree. Where
[`PhyloBranches`](@ref) measures diversity over the branches, this measures it
over species that are more or less similar, as `GeneralTypes` does for any
other similarity; it is the analogue of rdiversity's `phy2dist()` followed by
`dist2sim()`.

The distances d are converted as for the genetic types: divided by the largest
distance if `normalise` is true, then `max(1 - k * d, 0)` for
`transform = :linear` or `exp(-k * d)` for `transform = :exponential`. For an
ultrametric tree of height T whose root has two or more children, the default
gives 1 - d / 2T: the fraction of the root-to-tip path that two species share.
Every branch of the tree needs a length.

Row `i` of the abundances given to a [`Metacommunity`](@ref) over
`pd::PhyloDistances` is the species `gettypenames(pd)[i]`: the order of
`leaforder`, or by default the order in which a preorder traversal of `tree`
reaches its leaves - the same species order as [`PhyloBranches`](@ref) gives
for the same arguments.

- `tree`: a `Phylo` tree whose leaves are the species, or a `TreeSet` holding
  one such tree
- `leaforder`: the leaf names in the order the abundance rows give the species,
  naming every leaf of the tree exactly once
- `transform`, `k`, `normalise`: the conversion of distance to similarity

The concrete type is supplied by the `DiversityPhyloExt` extension, so
`PhyloDistances(tree)` works once `Phylo` is loaded.
"""
abstract type PhyloDistances{Tree} <: Diversity.AbstractPhyloTypes{Tree} end

export AbstractPhyloTypes, PhyloBranches, PhyloDistances

# From BioSequences / PopGen (genetic diversity extensions)
"""
    AbstractGenetic

Abstract supertype for genetic similarity types, whose similarity is
derived from pairwise genetic distances between sequences (FASTA) or
genotyped samples (VCF). Concrete subtypes are provided by the
`DiversityBioSequencesExt` extension (when `BioSequences` is loaded) and the
`DiversityPopGenExt` extension (when `PopGen` is loaded).
"""
abstract type AbstractGenetic <: Diversity.API.AbstractTypes end

"""
    GeneticType(dat; distance, transform, k, normalise)

Construct a genetic similarity type from genetic data `dat`. With `BioSequences`
loaded, `dat` may be a vector of `BioSequence`s (the sequence path); with `PopGen`
loaded, `dat` may be a `PopGen.PopData` object (the VCF path). `distance` selects
the pairwise distance method and `transform` (`:linear` or `:exponential`), `k`
and `normalise` control the distance-to-similarity conversion.
"""
function GeneticType end

"""
    vcf_dataframe(dat)

Convert genetic data `dat` (a `PopGen.PopData` object) into a `DataFrame` laid
out like the body of a VCF file (a `FORMAT` column followed by one genotype
column per sample). A method is provided by the `DiversityPopGenExt` extension.
This is the structure consumed by rdiversity's `gen2dist()`, so the same PopData
can drive both Julia and R genetic diversity calculations.
"""
function vcf_dataframe end

export AbstractGenetic, GeneticType, vcf_dataframe

# Shared genetic-diversity internals, used by both the DiversityBioSequencesExt
# and DiversityPopGenExt extensions. The concrete AbstractGenetic subtypes they
# define all carry `names`, `ntypes` and `Zmatrix` fields.

# Convert a distance matrix into a similarity matrix, matching rdiversity's
# dist2sim(): optionally normalise by the maximum distance, then apply a linear
# (max(1 - k*d, 0)) or exponential (exp(-k*d)) transform.
function _dist2sim(dist::AbstractMatrix; transform::Symbol, k::Real,
                   normalise::Bool, max_d::Real)
    sim = normalise && !iszero(max_d) ? dist ./ max_d : float.(dist)
    if transform === :linear
        sim = max.(1 .- k .* sim, 0)
    elseif transform === :exponential
        sim = exp.(-k .* sim)
    else
        throw(ArgumentError("transform must be :linear or :exponential, " *
                            "got :$transform"))
    end
    return Matrix{Float64}(sim)
end

import Diversity.API._counttypes
_counttypes(g::AbstractGenetic, ::Bool) = g.ntypes

import Diversity.API._gettypenames
_gettypenames(g::AbstractGenetic, ::Bool) = g.names

import Diversity.API._calcsimilarity
_calcsimilarity(g::AbstractGenetic, ::Real) = g.Zmatrix

import Diversity.API.floattypes
floattypes(::AbstractGenetic) = Set{Type}([Float64])

include("GeneralisedDiversities.jl")
export diversity
export norm_sub_alpha, raw_sub_alpha, norm_sub_beta, raw_sub_beta
export norm_sub_rho, raw_sub_rho, sub_gamma
export norm_meta_alpha, raw_meta_alpha, norm_meta_beta, raw_meta_beta
export norm_meta_rho, raw_meta_rho, meta_gamma

"""
    Diversity.Ecology submodule

The **Diversity.Ecology** module replicates old ecological
diversity measures and generalised versions of them that relate to our
general measures of alpha, beta and gamma diversity at subcommunity
and metacommunity levels. The generalisations of the richness, Shannon
and Simpson are the only standard measures we are aware of whose
subcommunity components sum directly to the corresponding ecosystem
measure (although note that Simpson's index decreases for increased
diversity, so small components are more diverse).
"""
module Ecology

include("Ecology.jl")
export generalisedrichness, richness
export generalisedshannon, shannon
export generalisedsimpson, simpson
export generalisedjaccard, jaccard
export pielou
export gower
export pairwisedissimilarity, PAIRWISE_FORMS
# Method-less here on purpose: `DiversityPhyloExt` supplies the only methods, since Faith's PD
# needs phylogenetic types. Exported anyway so it is one name whether or not `Phylo` is loaded.
export generalisedfaith_pd, faith_pd
end # sub-module Ecology

"""
    Diversity.Jost submodule

Lou Jost's
[diversity](http://dx.doi.org/10.1111/j.2006.0030-1299.14714.x)
[measures](http://www.esajournals.org/doi/abs/10.1890/06-1736.1) are
found in the **Diversity.Jost** module.
"""
module Jost

include("Jost.jl")
export jostbeta, jostalpha
@deprecate(jostα, jostalpha)
@deprecate(jostβ, jostbeta)

end # sub-module Jost

"""
    Diversity.Hill submodule

[Hill numbers](http://www.jstor.org/stable/1934352) are found in the
**Diversity.Hill** package.
"""
module Hill

include("Hill.jl")
export hillnumber

end # sub-module Hill

# Path into package
path(path...; dir::String = "test") = joinpath(@__DIR__, "..", dir, path...)

end # module
