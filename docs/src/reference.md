# Reference

## Maps

These types are exported.

```@docs
AbstractReferenceMap
StraightCylinder
Cylindrical
GFrame
```

## Functions of a map

These functions are public and not exported. Import them, or write `CoordinateMaps.DF`.

```@docs
CoordinateMaps.at
CoordinateMaps.to_cartesian
CoordinateMaps.DF
CoordinateMaps.J
CoordinateMaps.g♭
CoordinateMaps.g♯
```

## Conformance test

`interface_violations` is a function of `GeometricBase`. This package adds a method for its maps, which
exists once `ForwardDiff` is loaded.

```@docs
GeometricBase.interface_violations(::AbstractReferenceMap, ::Any)
```
