# Reconstructed images as TomoImages: the space of MDF positions, grids from positions, and typed
# metadata of reconstructions.

export MPIScanner, MPICalibration, UnregisteredSpace, register_space!, space_from_name, spaceparams,
       AbstractRecoMetadata, MDFRecoMetadata

"""
    MPIScanner()

The coordinate space of a scanner: positions relative to the scanner center, in mm, the length unit
of TomoImages.jl (MDF stores meters). Reconstructions that combine patches by their focus field
positions lie in this space.
"""
struct MPIScanner <: AbstractSpace end

TomoImages.spacename(::MPIScanner) = "MPI scanner"

"""
    MPICalibration(id::UUID)

The coordinate space of one calibration: the positions of the delta sample while the system matrix
with the UUID `id` was measured, in mm. A reconstruction voxel stands for a column of the system
matrix, so a reconstruction with one patch lies in the space of its calibration, whatever fields
the measurement used. Two calibrations are two spaces. `transform_between(MPICalibration(id),
MPIScanner(), sf, meas)` relates a calibration to the scanner of a measurement where the fields
allow it.
"""
struct MPICalibration <: AbstractSpace
  id::UUID
end

TomoImages.spacename(::MPICalibration) = "MPI calibration"

"""
    UnregisteredSpace(name, params)

A space read from a file whose name no package registered (see [`register_space!`](@ref)): the
stored name and parameters. It equals only an `UnregisteredSpace` with the same name and parameters
and has no transforms to other spaces; loading the package that registers the name gives the space
itself instead.
"""
struct UnregisteredSpace <: AbstractSpace
  name::String
  params::Vector{String}
end

TomoImages.spacename(s::UnregisteredSpace) = s.name
Base.:(==)(a::UnregisteredSpace, b::UnregisteredSpace) = a.name == b.name && a.params == b.params
Base.hash(s::UnregisteredSpace, h::UInt) = hash(s.params, hash(s.name, hash(UnregisteredSpace, h)))

# the constructors of the spaces that files can name: spacename => params -> space
const SPACES = Dict{String,Any}()

"""
    register_space!(name, constructor)

Makes the space named `name` (its `TomoImages.spacename`) readable from files: `constructor(params)`
builds the space from the vector of strings that [`spaceparams`](@ref) stored. Packages that define
spaces register them in their `__init__`; a name stays the same once files use it. MPIFiles
registers [`MPIScanner`](@ref) and [`MPICalibration`](@ref).
"""
register_space!(name::AbstractString, constructor) = (SPACES[String(name)] = constructor; nothing)

"""
    space_from_name(name, params=String[])

The space a file names: built by the constructor registered under `name` (see
[`register_space!`](@ref)), or an [`UnregisteredSpace`](@ref) if there is none.
"""
space_from_name(name::AbstractString, params::AbstractVector=String[]) =
  haskey(SPACES, name) ? SPACES[name](String.(params)) : UnregisteredSpace(String(name), String.(params))

"""
    spaceparams(space)

The parameters that identify `space` among the spaces of its name, as strings to store in files:
empty for [`MPIScanner`](@ref), the UUID for [`MPICalibration`](@ref). Spaces with fields define a
method.
"""
spaceparams(::AbstractSpace) = String[]
spaceparams(s::MPICalibration) = [string(s.id)]
spaceparams(s::UnregisteredSpace) = s.params

register_space!("MPI scanner", params -> MPIScanner())
register_space!("MPI calibration", params -> MPICalibration(UUID(only(params))))

"""
    transform_between(::MPICalibration, ::MPIScanner, sf::MPIFile, meas::MPIFile)

The transform from the space of the calibration of the system matrix `sf` to the scanner of the
measurement `meas`, as the reconstruction algorithms place an image: positions are scaled by the
ratio of the selection field gradients (first entry of `acqGradient`) and shifted by the focus
field position of the measurement relative to the center of the calibration.

Throws an `ArgumentError` if `sf` is not the calibration of the space, if a file stores no or a zero
gradient (a scanner without selection field), or if the measurement has no single, finite focus
field position.
"""
function TomoImages.transform_between(c::MPICalibration, s::MPIScanner, sf::MPIFile, meas::MPIFile)
  uuid(sf) == c.id || throw(ArgumentError("the system matrix $(uuid(sf)) is not the calibration $(c.id)"))
  gsf, gmeas = acqGradient(sf), acqGradient(meas)
  for (g, which) in ((gsf, "system matrix"), (gmeas, "measurement"))
    (ismissing(g) || isnothing(g) || iszero(g[1])) &&
      throw(ArgumentError("the $which stores no selection field gradient, so its calibration cannot be placed in the scanner"))
  end
  ratio = Float64(gsf[1] / gmeas[1])
  shift = acqOffsetFieldShift(meas)
  pos = vec(shift)
  (length(pos) == 3 && all(isfinite, pos)) ||
    throw(ArgumentError("the measurement has no single, finite focus field position: $(shift)"))
  center = calibFovCenter(sf)
  AffineTransform(Matrix(ratio * I, 3, 3), 1000 .* ratio .* (Float64.(pos) .- Float64.(center)); source=c, target=s)
end

# lengths in mm: with a unit converted, without one taken as meters (the unit of MDF)
to_mm(x::Unitful.Length) = Float64(ustrip(u"mm", x))
to_mm(x::Real) = 1000 * x

"""
    GridGeometry(grid::RegularGridPositions; space=MPIScanner())

The grid of the positions `grid` as a `GridGeometry` of TomoImages.jl: the same voxel centers, in
mm. Lengths with a unit are converted; lengths without one are taken as meters. An axis with a
negative `sign` is a flipped direction column; an axis with one voxel and no extent keeps the
spacing 0 (see `TomoImages.voxelsize`).
"""
function TomoImages.GridGeometry(grid::RegularGridPositions; space=MPIScanner())
  sp = Tuple(to_mm.(spacing(grid)))
  center = Tuple(to_mm.(grid.center))
  # integer signs: the element type follows spacing and center
  GridGeometry(Tuple(grid.shape); spacing=sp, center, direction=Matrix(Diagonal(Vector(grid.sign))), space)
end

"""
    AbstractRecoMetadata

Supertype of the metadata of MPI reconstructions, the `meta` of the images that reconstructions
return. [`MDFRecoMetadata`](@ref) holds what MDF files store; packages with other sources of
metadata define their own subtypes.
"""
abstract type AbstractRecoMetadata end

"""
    MDFRecoMetadata(f::MPIFile; parameters=Dict{Symbol,Any}(), params=defaultParams)

The metadata of a reconstruction from the measurement `f` as MDF stores it: the groups root, study,
experiment, tracer, scanner and acquisition (with drive field and receiver) of the measurement, as
the typed groups of an in-memory MDF, and the reconstruction parameters. `params` selects the
fields read from `f` (see [`loadMetadata`](@ref)).
"""
struct MDFRecoMetadata <: AbstractRecoMetadata
  root::Union{MDFv2Root,Missing}
  study::Union{MDFv2Study,Missing}
  experiment::Union{MDFv2Experiment,Missing}
  tracer::Union{MDFv2Tracer,Nothing}
  scanner::Union{MDFv2Scanner,Missing}
  acquisition::Union{MDFv2Acquisition,Missing}
  parameters::Dict{Symbol,Any}
end

function MDFRecoMetadata(f::MPIFile; parameters=Dict{Symbol,Any}(), params=defaultParams)
  # only the fields with a setter; derived ones such as experimentIsCalibration have none
  settable(k, v) = isdefined(MPIFiles, k) && hasmethod(getfield(MPIFiles, k), Tuple{MDFv2InMemory,typeof(v)})
  # older formats (MDF v1, IMT) give the waveform as one string, MDF v2 as a D×F matrix
  waveform(k, v) = k == :dfWaveform && v isa AbstractString ? fill(String(v), 1, 1) : v
  metadata = Dict{Symbol,Any}(k => waveform(k, v) for (k, v) in loadMetadata(f, params))
  mdf = inMemoryMDFFromDict(Dict{Symbol,Any}(k => v for (k, v) in metadata if settable(get(aliases, k, k), v)))
  MDFRecoMetadata(mdf.root, mdf.study, mdf.experiment, mdf.tracer, mdf.scanner, mdf.acquisition,
                  isnothing(parameters) ? Dict{Symbol,Any}() : Dict{Symbol,Any}(parameters))
end

const RECO_METADATA_GROUPS = ("study", "experiment", "tracer", "scanner", "acquisition")

"""
    metadataDict(m::MDFRecoMetadata)

The metadata as a `Dict` with the keys of [`loadMetadata`](@ref), for `saveasMDF`.
"""
function metadataDict(m::MDFRecoMetadata)
  mdf = MDFv2InMemory(; root=m.root, study=m.study, experiment=m.experiment, tracer=m.tracer, scanner=m.scanner,
                      acquisition=m.acquisition)
  params = Dict{Symbol,Any}()
  for (sym, path) in specificationSymbols
    group = split(path, '/')[2]
    count('/', path) == 1 || group in RECO_METADATA_GROUPS || continue
    part = count('/', path) == 1 ? m.root : getfield(m, Symbol(group))
    (isnothing(part) || ismissing(part)) && continue
    value = getfield(MPIFiles, sym)(mdf)
    (isnothing(value) || ismissing(value)) && continue
    params[get(aliases, sym, sym)] = value
  end
  return params
end
