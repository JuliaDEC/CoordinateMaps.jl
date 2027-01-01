- **Three reference maps.** `StraightCylinder`, `Cylindrical` and `GFrame` take two coordinates in a
  plane and an angle to Cartesian space. `GFrame` interpolates a closed curve and two vectors along it
  by trigonometric polynomials in the frame that turns with the field periods, and refuses data that
  are not periodic.
- **Position, tangents, Jacobian and metric.** `CoordinateMaps.to_cartesian`, `DF`, `J`, `g♭` and `g♯`
  take a point, or the data of `CoordinateMaps.at` for many points at one angle. `J` keeps its sign.
  The functions are public and not exported, so the package loads beside `ElectromagneticFields`.
- **An interface for the maps of other packages.** A subtype of `AbstractReferenceMap` defines `at`,
  `to_cartesian` and `DF`. With `ForwardDiff` loaded, `GeometricBase.interface_violations(map, points)`
  compares the tangents with the derivative of the position.
- **A manual and a mathematical description** of the maps, the field periods and the interpolation.
- **Julia 1.13 or newer is required.** The test suite runs unguarded zero-allocation tests under
  `Pkg.test()`, which inherits `--check-bounds=auto` from Julia 1.13 (Julia 1.12 forces
  `--check-bounds=yes`). `FunctionSpacesBase` comes from its repository through `[sources]` until it
  is registered.
