# MDF reconstruction data is loaded as TomoImages (TomoImages.jl) and stored from TomoImages or
# from ImageMeta objects (ImageMetadata.jl).

export converttometer, imcenter, loadRecoData, saveRecoData

converttometer(x) = ustrip.(uconvert.(u"m",x))
imcenter(img::AxisArray) = map(x->(0.5*(last(x)+first(x))), ImageAxes.filter_space_axes(AxisArrays.axes(img), axisvalues(img)))
imcenter(img::ImageMeta) = imcenter(arraydata(img))

function saveRecoData(filename, image::ImageMeta)
  C = colordim(image) == 0 ? 1 : size(image,colordim(image))
  L = timedim(image) == 0 ? 1 : size(image,timedim(image))

  if colordim(image) == 0
    grid = size(image)[1:3]
  else
    grid = size(image)[2:4]
  end
  N = div(length(arraydata(image)), L*C)
  c = reshape(convert(Array,image), C, N, L )

  params = properties(image)
  params[:recoData] = c
  params[:recoFov] = Float64.(collect(grid) .* collect(converttometer(pixelspacing(image))))
  params[:recoFovCenter] = Float64.(collect(converttometer(imcenter(image)))[1:3])
  params[:recoSize] = collect(grid)
  params[:recoOrder] = "xyz"
  if haskey(params,:recoParams)
    params[:recoParameters] = params[:recoParams]
  end

  h5open(filename, "w") do file
    saveasMDF(file, params)
  end
end

"""
    saveRecoData(filename, image::AbstractTomoImage)

Writes the reconstruction `image` with its metadata (an [`MDFRecoMetadata`](@ref)) to the MDF file
`filename`. The image has the dimensions (contrast, x, y, z, time) of a reconstruction, in this
order, on a grid in a registered space (see [`register_space!`](@ref)), such as
[`MPICalibration`](@ref) or [`MPIScanner`](@ref).

What the MDF specification has no field for goes into private fields of `/reconstruction` (prefix
`_`, which the specification reserves for such additions): the direction of the grid
(`_direction`, 3×3), the space (`_space`, its name, and `_spaceParams`, the parameters that
identify it, see [`spaceparams`](@ref)), the voxel size where it differs from the spacing
(`_voxelSize`, in m) and the values and unit of the time axis (`_time`, `_timeUnit`).
`fieldOfView` is the spacing times the size of the grid along its own axes and
`fieldOfViewCenter` its center in the scanner; readers without the private fields therefore see
flipped or rotated grids unflipped and unrotated.

Throws an `ArgumentError` for anything it cannot store: spaces that no package registered (see
[`register_space!`](@ref)),
another order of the dimensions, or metadata other than an `MDFRecoMetadata`.
"""
function saveRecoData(filename, image::AbstractTomoImage)
  g = geometry(image)
  spacename = TomoImages.spacename(TomoImages.space(g))
  space = TomoImages.space(g)
  (haskey(SPACES, spacename) || space isa UnregisteredSpace) ||
    throw(ArgumentError("the space $spacename is not registered; register it with register_space! to store it"))
  spaceparameters = spaceparams(space)
  (ndims(image) == 5 && griddims(image) == (2, 3, 4)) ||
    throw(ArgumentError("MDF stores images with the dimensions (contrast, x, y, z, time)"))
  m = meta(image)
  m isa MDFRecoMetadata || throw(ArgumentError("MDF stores the metadata of an MDFRecoMetadata, got $(typeof(m))"))

  C, L = size(image, 1), size(image, 5)
  grid = size(g)
  params = metadataDict(m)
  params[:recoData] = reshape(Array(parent(image)), C, prod(grid), L)
  params[:recoFov] = Float64.(collect(spacing(g) .* grid) ./ 1000)
  params[:recoFovCenter] = Float64.(collect(fov_center(g)) ./ 1000)
  params[:recoSize] = collect(grid)
  params[:recoOrder] = "xyz"
  isempty(m.parameters) || (params[:recoParameters] = m.parameters)

  time = TomoImages.dims(image)[5]
  h5open(filename, "w") do file
    saveasMDF(file, params)
    # private fields (prefix _) for what the specification cannot describe yet
    write(file, "/reconstruction/_direction", Matrix{Float64}(TomoImages.direction(g)))
    write(file, "/reconstruction/_space", spacename)
    isempty(spaceparameters) || write(file, "/reconstruction/_spaceParams", spaceparameters)
    TomoImages.voxelsize(g) == spacing(g) ||
      write(file, "/reconstruction/_voxelSize", Float64.(collect(TomoImages.voxelsize(g)) ./ 1000))
    if time isa NumericAxis
      write(file, "/reconstruction/_time", Float64.(collect(time)))
      isnothing(time.unit) || write(file, "/reconstruction/_timeUnit", string(time.unit))
    end
  end
end

"""
    loadRecoData(filename)
    loadRecoData(f::MPIFile)

The reconstruction stored in an MDF file, as a `TomoImage` with the dimensions (contrast, x, y, z,
time) on a grid in mm and an [`MDFRecoMetadata`](@ref). The private fields that
[`saveRecoData`](@ref) writes give the direction, the space (through [`space_from_name`](@ref)) and
the time axis. Without them the grid runs along the axes of [`MPIScanner`](@ref), and the time axis
(in s) follows from the frame period of the acquisition and the number of averaged frames of the
reconstruction.
"""
function loadRecoData(filename::AbstractString)
  f = MPIFile(filename)
  image = loadRecoData(f)
  close(f)
  return image
end

function loadRecoData(f::MDFFile)
  meta = MDFRecoMetadata(f; parameters=recoParameters(f))

  private(name) = haskey(f.file, "/reconstruction/" * name) ? read(f.file, "/reconstruction/" * name) : nothing
  time = private("_time")
  if isnothing(time)
    # the time between frames
    periodTime = Float64(acqNumAverages(f) * acqFramePeriod(f))
    if haskey(f.file, "/reconstruction/_parameters/nAverages")
      periodTime *= read(f.file, "/reconstruction/_parameters/nAverages")
    else
      @warn "No reconstruction averaging number found. The time axis might be wrong."
    end
    time = periodTime
  else
    time = NumericAxis(time; unit=private("_timeUnit"))
  end
  spacename = private("_space")
  spaceparameters = something(private("_spaceParams"), String[])
  space = isnothing(spacename) ? MPIScanner() : space_from_name(spacename, spaceparameters)
  direction = private("_direction")
  voxelsize = private("_voxelSize")
  voxelsize = isnothing(voxelsize) ? nothing : Tuple(1000 .* voxelsize)

  return recoImage(f, time, meta; space, direction, voxelsize)
end

# the reconstruction of f as a TomoImage; time is the time axis or the time between frames (s)
function recoImage(f, time, meta; space=MPIScanner(), direction=nothing, voxelsize=nothing)
  rsize = Tuple(Int.(recoSize(f)))
  fov = recoFov(f)
  center = recoFovCenter(f)
  center = isnothing(center) ? zeros(3) : vec(center)
  g = GridGeometry(rsize; spacing=Tuple(1000 .* fov ./ rsize), center=Tuple(1000 .* center), direction, voxelsize,
                   space)

  c_::Array{Float32,3} = recoData(f)
  c = reshape(c_, size(c_, 1), rsize..., size(c_, 3))
  time isa Real && (time = NumericAxis(range(0.0, step=Float64(time), length=size(c, 5)); unit="s"))
  dims = (contrast=Base.OneTo(size(c, 1)), x=GridAxis(1), y=GridAxis(2), z=GridAxis(3), time)
  return TomoImage(c, g; dims, meta)
end

function loadRecoData(f::BrukerFile)
  return recoImage(f, 1.0, nothing)
end
