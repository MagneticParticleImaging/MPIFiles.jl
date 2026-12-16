# a space of another package, with a parameter, for the registry
struct TestBed <: Tomograms.AbstractSpace
  number::Int
end
Tomograms.spacename(::TestBed) = "test bed"
MPIFiles.spaceparams(s::TestBed) = [string(s.number)]

@testset "Reconstructions as Tomograms" begin
  # grids: the same voxel centers, in meters, with flipped axes as direction columns
  for grid in (RegularGridPositions([4, 3, 2], [0.04, 0.03, 0.002], [0.01, -0.005, 0.0], [1, -1, 1]),
               RegularGridPositions([4, 3, 1], [4.0, 3.0, 1.0]u"mm", [1.0, 0.0, 2.0]u"mm"))
    g = GridGeometry(grid)
    @test Tomograms.space(g) == MPIScanner() && size(g) == Tuple(shape(grid))
    for (k, i) in enumerate(CartesianIndices(Tuple(shape(grid))))
      @test index_to_world(g, Tuple(i)) ≈ MPIFiles.to_meters.(grid[k])
    end
  end
  @test MPIFiles.spacing === Tomograms.spacing
  # one voxel and no extent: spacing and voxel size 0, also along a flipped axis
  g0 = GridGeometry(RegularGridPositions([4, 3, 1], [0.004, 0.003, 0.0], [0.0, 0.0, 0.001], [1, 1, -1]))
  @test spacing(g0)[3] == 0 && voxelsize(g0)[3] == 0 && Tomograms.direction(g0)[3, 3] == -1
  @test index_to_world(g0, (1, 1, 1))[3] ≈ 0.001

  # typed metadata from a measurement, and back to the keys of loadMetadata
  mdf = MPIFile(joinpath(datadir, "mdf", "measurement_V1.mdf"))
  m = MDFRecoMetadata(mdf; parameters=Dict(:lambda => 0.1))
  @test m isa AbstractRecoMetadata && m.parameters[:lambda] == 0.1
  @test studyName(m.study) == studyName(mdf) && scannerName(m.scanner) == scannerName(mdf)
  @test dfBaseFrequency(m.acquisition.drivefield) == dfBaseFrequency(mdf)
  d = MPIFiles.metadataDict(m)
  full = loadMetadata(mdf)
  # every field but the derived experimentIsCalibration comes back
  @test setdiff(keys(full), keys(d)) == Set([:experimentIsCalibration])
  @test all(isequal(full[k], d[k]) for k in keys(d) if haskey(full, k) && k != :dfWaveform)
  # MDF v1 gives the waveform as one string, MDF v2 as a matrix
  @test d[:dfWaveform] == fill(full[:dfWaveform], 1, 1)

  # saving and loading a reconstruction keeps data, grid, time axis and metadata
  g = GridGeometry((4, 3, 2); spacing=(0.002, 0.002, 0.001), center=(0.001, -0.002, 0.0005), space=MPIScanner())
  data = rand(Float32, 2, 4, 3, 2, 5)
  ax = (contrast=Base.OneTo(2), x=GridAxis(1), y=GridAxis(2), z=GridAxis(3),
          time=NumericAxis(range(0.0, step=1.0, length=5); unit="s"))
  img = Tomogram(data, g; axes=ax, meta=m)
  filename = joinpath(mktempdir(), "reco.mdf")
  saveRecoData(filename, img)
  img2 = loadRecoData(filename)
  @test parent(img2) == data
  @test isapprox(geometry(img2), g)
  @test Tomograms.space(geometry(img2)) == MPIScanner()
  @test studyName(meta(img2).study) == studyName(mdf)
  @test meta(img2).parameters[:lambda] == 0.1

  @test Tomograms.axis(img2, :time) == Tomograms.axis(img, :time) && Tomograms.axis(img2, :time).unit == "s"

  # private fields (prefix _) keep the direction and any time axis
  flipped = GridGeometry((4, 3, 2); spacing=(0.002, 0.002, 0.001), center=(0.001, -0.002, 0.0005),
                         direction=[1 0 0; 0 -1 0; 0 0 1], space=MPIScanner())
  times = (; ax..., time=NumericAxis([0.0, 0.5, 2.0, 3.0, 7.5]; unit="ms"))
  saveRecoData(filename, Tomogram(data, flipped; axes=times, meta=m))
  img3 = loadRecoData(filename)
  @test isapprox(geometry(img3), flipped) && parent(img3) == data
  @test Tomograms.axis(img3, :time) == [0.0, 0.5, 2.0, 3.0, 7.5] && Tomograms.axis(img3, :time).unit == "ms"
  # the standard fields: the extent along the grid axes and the center in the scanner (m)
  h5open(filename) do file
    @test read(file, "/reconstruction/fieldOfView") ≈ [0.008, 0.006, 0.002]
    @test read(file, "/reconstruction/fieldOfViewCenter") ≈ [0.001, -0.002, 0.0005]
  end
  # without the private fields: along the scanner axes, time from the frame period
  h5open(filename, "r+") do file
    for name in ("_direction", "_space", "_time", "_timeUnit")
      HDF5.delete_object(file, "/reconstruction/" * name)
    end
  end
  img4 = @test_logs (:warn,) loadRecoData(filename)
  @test isapprox(geometry(img4), g) && Tomograms.space(geometry(img4)) == MPIScanner()
  @test length(Tomograms.axis(img4, :time)) == 5 && Tomograms.axis(img4, :time).unit == "s"

  # a slice of unknown thickness (spacing 0), one of a given thickness, and overlapping slices
  for (sz, sp, vs) in (((4, 3, 1), (0.002, 0.002, 0.0), nothing), ((4, 3, 1), (0.002, 0.002, 0.0), (0.002, 0.002, 0.003)),
                       ((4, 3, 2), (0.002, 0.002, 0.001), (0.002, 0.002, 0.003)))
    s = GridGeometry(sz; spacing=sp, voxelsize=vs, center=(0.001, -0.002, 0.0005), space=MPIScanner())
    saveRecoData(filename, Tomogram(data[:, :, :, 1:sz[3], :], s; axes=ax, meta=m))
    @test isapprox(geometry(loadRecoData(filename)), s) && voxelsize(geometry(loadRecoData(filename))) ≈ voxelsize(s)
    h5open(filename) do file
      # the private field only where the voxel size differs from the spacing
      @test haskey(file, "/reconstruction/_voxelSize") == !isnothing(vs)
      isnothing(vs) || @test read(file, "/reconstruction/_voxelSize") ≈ collect(vs)
      # a slice with spacing 0 has the field of view 0 along it, as MDF files without the field
      sz[3] == 1 && @test read(file, "/reconstruction/fieldOfView")[3] == 0
    end
  end

  # spaces with parameters: a calibration is stored by its name and UUID and read back as itself
  cal = MPICalibration(UUID("febc1de0-cc88-4e68-964e-6163d2bb7a90"))
  @test Tomograms.spacename(cal) == "MPI calibration" && spaceparams(cal) == ["febc1de0-cc88-4e68-964e-6163d2bb7a90"]
  gc = GridGeometry((4, 3, 2); spacing=(0.002, 0.002, 0.001), center=(0.001, -0.002, 0.0005), space=cal)
  saveRecoData(filename, Tomogram(data, gc; axes=ax, meta=m))
  h5open(filename) do file
    @test read(file, "/reconstruction/_space") == "MPI calibration"
    @test read(file, "/reconstruction/_spaceParams") == ["febc1de0-cc88-4e68-964e-6163d2bb7a90"]
  end
  @test Tomograms.space(geometry(loadRecoData(filename))) == cal
  @test space_from_name("MPI scanner") == MPIScanner()
  # a space of another package: refused until it is registered, then read back with its parameter
  gb = GridGeometry((4, 3, 2); space=TestBed(7))
  @test_throws ArgumentError saveRecoData(filename, Tomogram(data, gb; axes=ax, meta=m))
  register_space!("test bed", params -> TestBed(parse(Int, only(params))))
  saveRecoData(filename, Tomogram(data, gb; axes=ax, meta=m))
  @test Tomograms.space(geometry(loadRecoData(filename))) == TestBed(7)
  # a name nobody registered loads as an UnregisteredSpace, equal for equal names and parameters
  delete!(MPIFiles.SPACES, "test bed")
  u = Tomograms.space(geometry(loadRecoData(filename)))
  @test u isa UnregisteredSpace && u == UnregisteredSpace("test bed", ["7"]) && u != UnregisteredSpace("test bed", ["8"])
  @test Tomograms.spacename(u) == "test bed" && hash(u) == hash(UnregisteredSpace("test bed", ["7"]))
  # and is stored again as it was read
  img_u = loadRecoData(filename)
  saveRecoData(filename, img_u)
  @test Tomograms.space(geometry(loadRecoData(filename))) == u

  # the calibration in the scanner of a measurement: scaled by the gradient ratio, shifted by the
  # focus field position relative to the calibration center
  sfdata = MPIFile(joinpath(datadir, "mdf", "systemMatrix_V1.mdf"))
  t = transform_between(MPICalibration(uuid(sfdata)), MPIScanner(), sfdata, mdf)
  @test source(t) == MPICalibration(uuid(sfdata)) && target(t) == MPIScanner()
  ratio = acqGradient(sfdata)[1] / acqGradient(mdf)[1]
  @test t([0.001, 0.002, 0.003]) ≈ ratio .* ([0.001, 0.002, 0.003] .+ (vec(acqOffsetFieldShift(mdf)) .- calibFovCenter(sfdata)))
  @test_throws ArgumentError transform_between(MPICalibration(UUID(UInt128(1))), MPIScanner(), sfdata, mdf)

  # what MDF cannot store is refused
  @test_throws ArgumentError saveRecoData(filename, Tomogram(data, GridGeometry((4, 3, 2)); axes=ax, meta=m))
  @test_throws ArgumentError saveRecoData(filename, Tomogram(data, g; axes=ax, meta=nothing))
end
