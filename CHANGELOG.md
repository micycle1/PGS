# Changelog

All notable changes to PGS will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Dates are *YYYY-MM-DD*.

## **2.3** *(2026-xx-xx)*

### Added
* `fillPack()` to `PGS_CirclePacking`. Fills gaps in an existing circle packing using the Largest Empty Circle (LEC) algorithm, seeded with the existing circles as constraints.
* `noiseFieldDivision()` to `PGS_Tiling`. Divides the plane into organic, marbled regions by recursively splitting it along curves that follow a simplex-noise direction field.
* `gilbertTessellation()` to `PGS_Tiling`. Generates a Gilbert tessellation (random crack network), with options for crack arm count, growth speed variation and crack curvature.
* `substrateDivision()` to `PGS_Tiling`. Divides the plane into polygonal faces by growing cracks one at a time, each branching off an existing crack.
* `kerf()` to `PGS_Contour`. Generates interlocked spiral (meander) cut lines across a polygon mesh, used to make rigid sheet material flexible.
* `maximumInscribedEllipse()` to `PGS_Optimisation`. Finds the largest area ellipse, of any orientation and aspect ratio, contained within a polygon.
* `visibilityPoint()` to `PGS_Optimisation`. Finds an interior viewpoint from which approximately a given proportion of a shape is visible.
* `flowContours()` to `PGS_Contour`. Fills a shape with bendy, nested contour lines that follow its structural flow (medial axis), with control over line spacing, curviness, line orientation and flow direction.
* `spectralNoise()` to `PGS_PointSet`. Generates a tileable pattern of exactly `n` points having blue, pink or red noise characteristics.
* `reconstructShape()` to `PGS_Hull`. Reconstructs a shape from points that either trace its outline or fill its interior. Has no parameters to tune; the output may have holes and multiple parts.
* `createHobbyNetwork()` to `PGS_Construction`. Generalises Hobby curves from paths to trees (such as minimum spanning trees) and other networks, replacing each edge with a smooth curve.
* `venation()` to `PGS_Contour`. Fills a shape with branching, leaf-like veins that grow from given roots, or from the vertices of the shape.
* `hotFaces()` to `PGS_Meshing`. Generates well-shaped, mostly hexagonal polygon meshes from a shape, a point set or an existing triangulation, based on *Hodge-Optimized Triangulations*.
* `chladni()` to `PGS_Contour`. Generates Chladni figures (cymatic patterns), the nodal lines of a vibrating square plate, from two wave modes.

### Changes
* Many methods now accept broader parameter types, such as `Collection` in place of `List`, and `Graph` in place of `SimpleGraph`.
* Reimplemented `PGS_CirclePacking.frontChainPack()` to pack circles directly within the shape boundary, rather than packing the bounding envelope and filtering.
* Reimplemented `PGS_Voronoi.additivelyWeightedVoronoi()`. About 10x faster than before. The `forceConforming` argument has been removed, as it's no longer necessary.
* Reimplemented `PGS_Morphology.minkSum()` and `minkDifference()`. Both methods are 2–200x faster on concave inputs.
* Reimplemented `PGS_Optimisation.maximumInscribedRectangle()`. Now 5x+ faster.
* Improved the `PGS_Contour.centerLine()` path heuristic. Straightness is now measured as the ratio of a path's end-to-end distance to its length.
* Reimplemented `PGS_Polygonisation.minArea()` and `maxArea()`. 50x+ faster on large inputs, having identical output.

### Fixed
* `PGS_Morphology.smoothGaussian()` no longer throws an exception on closed lines that are not rings (such as closed contour or merged lines).
* `PGS_Contour.medialAxis()` no longer throws an exception on shapes like rectangles, and no longer returns an empty result for shapes with cocircular vertices (such as ellipses and densely sampled circles).
* `PGS_ShapeBoolean.overlapRegions()` no longer throws an exception when inputs share boundary runs or touch at points.
* `PGS_Contour.distanceTree()` no longer throws an exception on a disconnected mesh; vertices that cannot be reached from the source are omitted.
* `PGS_SegmentSet.getPolygonInteriorSegments()` no longer returns segments that cross a concavity, hole or gap in the shape.
* `PGS_Optimisation.maximumInscribedAARectangle()` no longer throws on shapes with negative coordinates.
* `PGS_Construction.createSuperShape()` now returns a closed polygon (previously an open path), and its outermost point now lies at exactly `radius`.
* `PGS_Morphology.interpolate()` now returns a polygon (previously a closed line). It also accepts closed lines as input.
* `PGS_Morphology.minkSum()` and `minkDifference()` now use the second shape as given. Previously they reflected it through the origin, and treated a concave second shape as its convex hull.
* `PGS_Morphology.fieldWarp()` now warps the last vertex of closed shapes (previously it snapped it onto the first vertex), so warped meshes keep shared vertices together.
* `PGS_PointSet.weightedMedian()` and `PGS_ShapePredicates.median()` now return the geometric median. Previously they returned the mean.
* `PGS_Processing.pointsOnExterior()` and `generateRandomGridPoints()` now return points having `z=0` (previously `NaN`, which broke `PVector.dist()` and `equals()`).
* `PGS_Conversion.fromPShape()` now converts `ARC` primitives to the correct region, and respects their arc mode (`PIE`, `CHORD`, `OPEN`).
* `PGS_Conversion.fromPShape()` now applies the affine transformations of nested groups (previously only those of the outermost group and the individual shapes).
* `PGS_Conversion.copy()` now works on primitive shapes, and on `POINTS`, `LINES` and other non-polygon shapes. It also now keeps affine transformations and the structure of nested groups.
* `PGS_Conversion.roundVertexCoords()`, and `PGS_Morphology.fieldWarp()` with `densify=false`, no longer discard a shape's affine transformations.
* `PGS_Optimisation.centroidSortFaces()` and `hilbertSortFaces()` no longer drop faces that share the same center.
* `PGS_CirclePacking.repulsionPack()` no longer returns an empty packing when the minimum and maximum radii are equal.
* `PGS_Optimisation.maximumInscribedAARectangle()` no longer returns an undersized rectangle for shapes with a vertical left edge (including most circles).
* `PGS_Processing.convexPartition()` no longer returns some non-convex pieces.
* `PGS_Optimisation.minimumBoundingEllipse()` now always encloses the shape (previously it sometimes returned a circle that missed part of it), and returns a closed polygon rather than an open path.
* `PGS_ShapeBoolean.simpleSubtract()` no longer subtracts the hole twice when given a single (non-GROUP) hole, which produced an invalid polygon.
* `PGS_Meshing.nodeNonMesh()` no longer throws an exception on non-GROUP shapes, and no longer ignores shapes within nested groups.
* `PGS_Meshing.simplifyMesh()`, `stochasticMerge()` and `areaMerge()` now preserve styling when the output is a single face.
* `PGS_Meshing.fixBreaks()` now returns identical output for identical input (previously the starting vertex of each face could vary between calls).
* Various mesh operations now return conforming meshes (previously, vertices shared by neighbouring faces could differ slightly).

## **2.2** *(2026-04-06)*

### Added
#### Classes
* **`PGS_Polygonisation`** — generates simple polygonisations of point sets.

#### Methods
* `fixBrokenFaces()` to `PGS_Meshing`. Repairs broken faces in near-coverage linework using endpoint-only snapping, then polygonises the result.
* `polygonize()` to `PGS_Processing`. Finds polygonal faces from the given shape's linework.
* `softCells()` to `PGS_Tiling`. Generates a softened (curved) version of a tiling using the SoftCells edge-bending algorithm.
* A new mesh-coloring algorithm: `DBLAC`, it's even better than RLF!
* `smoothGaussianNormalised()` to `PGS_Processing`. Applies normalised Gaussian smoothing to all geometries in a shape, intended to be more consistent across child shapes of different sizes.
* `normalisedErosion()` to `PGS_Morphology`. Erodes a shape by a normalised amount (scaled to shape size).
* `refine()` to `PGS_Triangulation`. Refines an existing triangulation using Ruppert's Delaunay refinement algorithm.
* `arapDeform()` to `PGS_Morphology`. Applies As-Rigid-As-Possible (ARAP) shape deformation using point handles.
* `regularise()` to `PGS_Morphology`. Straightens the contour of a shape by snapping edges toward a small set of principal directions.
* New method signature for `PGS_Conversion.toWKT()` that accepts a precision parameter to control the number of decimal places written.
* `smoothBezierFit()` to `PGS_Morphology`. Smoothes a shape by fitting Bezier curves to its vertices.
* `powerDiagram()` to `PGS_Voronoi`. Generates a Power Voronoi Diagram for a set of weighted sites.
* `manhattanVoronoi()` to `PGS_Voronoi`. Generates a Manhattan Voronoi Diagram for a set of sites and a bounding box.
* `intersectionPoints(shape)` to `PGS_Processing`. Computes all self-intersection points of the linework contained within a single shape.
* `intersections()` to `PGS_SegmentSet`. Computes all intersection points among the supplied edges.
* `squareGrid()` to `PGS_Tiling`. Divides the plane into a simple axis-aligned grid using square cells.
* `aztecDiamond()` to `PGS_Tiling`. Produces a random domino tiling of the Aztec diamond of a given order.
* `perpendicularPathSegments()` to `PGS_SegmentSet`. Extracts perpendicular segments along each linear component of shape, with each segment centered on the path/outline.
* `dilationMorph()` to `PGS_Morphology`. Morphs between two shapes using a Hausdorff-distance based method.
* `voronoiMorph()` to `PGS_Morphology`. Morphs between two shapes using a Voronoi-based method.
* `isolinesFromFunction()` to `PGS_Contour`. Extracts contour lines (isolines) from a user-defined 2D “height map” over a rectangular region.
* `kCenters()` to `PGS_PointSet`. Selects k points from the input to act as centers that are typically well distributed over the input space.
* `extractBoundary()` to `PGS_Processing`. Extracts the topological boundary of the given shape.
* `weaveSegments()` to `PGS_SegmentSet`. Creates a fabric-like layout of horizontal and vertical segments.
* `auxeticTiling()` to `PGS_Tiling`. Builds a tiling of **interlocking** cells that form an auxetic structure.
* `occlusionSubtract()` to `PGS_ShapeBoolean`. Computes the visible parts of overlapping shapes (hidden surface removal).
* `additivelyWeightedVoronoi()` to `PGS_Voronoi`. Generates an Additively Weighted Voronoi Diagram for a set of weighted sites and a bounding box.
* `toPolygonPShape()` to `PGS_Conversion`. Converts a polygonal (areal) PShape from a collection of PVector vertices.
* `toPathPShape()` to `PGS_Conversion`. Converts a path (lineal) PShape from a collection of PVector vertices.
* `unionCircles()` to `PGS_ShapeBoolean`. Efficiently unions circles defined as PVectors, using a specialised disk-union algorithm that is faster than general shape union for circular inputs.

### Changes
* `PGS_Conversion.fromPShape()` now disambiguates closed paths using the PShape’s `kind`: closed shapes with `kind == POLYGON` convert to JTS `Polygon`, while closed shapes with `kind == PATH` convert to a (closed) JTS `LineString` (previously closed paths were generally treated as polygonal).
* `PGS_Conversion.toPShape()` now encodes polygon-vs-line semantics by setting the output PShape’s `kind` appropriately (`POLYGON` for JTS polygonal geometries; `PATH` for JTS lineal geometries), so closed linework no longer becomes ambiguous on round-trip.
* These methods in `PGS_Meshing` are more performant and robust: `urquhartFaces()`, `gabrielFaces()`, `spannerFaces()`, `relativeNeighborFaces()`, `edgeCollapseQuadrangulation()`, `centroidQuadrangulation()`.
* Reimplemented `PGS_Processing.convexPartition()` using the optimal *Keil & Snoeyink* partitioning algorithm.
* Reimplemented `PGS_PointSet.findShortestTour()` TSP algorithm. Much faster (~50x) on larger inputs.
* `PGS_Meshing.fixBreaks()` now uses a JTS implementation under the hood. The method's prior `angleTolerance` arg has been removed as it's no longer necessary.
* A PShape's original `.name` is now included in the `PRESERVE_STYLE` routines.
* All methods in `PGS_Morphology` now support GROUP shapes (where it makes sense to).
* `PGS_Conversion.toWKT()` now writes coordinates in float precison by default (previously 2 decimal places).
* Reimplemented `PGS_Morphology.interpolate()` using a more advanced approach with better quality (though interpolations can still self-intersect).
* Renamed `shapeIntersection(a, b)` in `PGS_Processing` to `intersectionPoints()`.
* Reimplemented `PGS_Morphology.distanceField()` with a better quality approach, and added an additional method signature that accepts a 'pole' parameter to compute the distance field with respect to a specific point.
* `largestEmptyCircles()`, `maximumInscribedPack()` and `obstaclePack()` are slightly faster.
* Reimplemented `PGS_CirclePacking.stochasticPack()`. New approach is twice as fast.
* Reimplemented `PGS_Contour.straightSkeleton()` using kinetic triangulation approach. It's more robust and much faster on large inputs.

### Fixed
* `PGS_Optimisation.closestPoint()` now returns the nearest location on the shape's **boundary** for queries inside a polygonal shape (previously returned the query point itself).
* `GENETIC` mesh-coloring algorithm now always works (and has been improved too).
* `PGS_Morphology.reducePrecision()` now supports GROUP shapes without collapsing them.
* `PGS_Construction.createSuperRandomPolygon()` no longer produces holes when `holes` is set to `false`.
* `PGS_Contour.chordalAxis()` can no longer return polygonal output.
* `PGS_Voronoi.compoundVoronoi()` now uses the given bounds (previously ignored).
* `PGS_Processing.generateRandomPoints()` can no longer produce different outputs for the same seed on polygons with holes.
* The `toGraph()` and `fromGraph()` methods in `PGS_Conversion` now correctly handle shapes with holes.

### Removed
* `polygonizeLines()` from `PGS_Processing`, in favour of `polygonize(PShape)`.
* `unionMeshWithoutHoles()` from `PGS_ShapeBoolean`. Previously deprecated in favour of the more general `unionMesh()`.
* `fromGeoJSON()` and `toGeoJSON()` from `PGS_Conversion`.
* The `COARSE` mesh coloring algorithm, since it can color adjacent faces the same colour.
* `lineSegmentsIntersection()` from `PGS_ShapeBoolean` in favour of `intersectionPoints(PShape)`.
* `removeHiddenLines()` from `PGS_Processing`. This functionality has been superseded by `occlusionSubtract()` in `PGS_ShapeBoolean` (which handles generic shapes, not just lines).

## **2.1** *(2025-10-04)*

### Added
* `smoothLaneRiesenfeld` to `PGS_Morphology`. Smooths a shape using Lane-Riesenfeld curve subdivision with 4-point refinement to reduce contraction.
* New method signature for `PGS_Conversion.roundVertexCoords()` that accepts a number of decimal places.
* `interiorAngles()` to `PGS_ShapePredicates`. Calculates all interior angles of a polygon.
* `forEachShape()` and `forEachShapeWithIndex()`* to `PGS_Processing`. Applies a specified transformation function of a desired type `T` to each child of the given PShape, returning a list of  `T` (*additionally with child's index).
* `maximumInscribedTriangle()` to `PGS_Optimisation`. Finds an approximate largest area triangle (of arbitrary orientation) contained within a polygon.
* `closestPoint()` to `PGS_Optimisation`. Finds the closest point in a collection of points to a specified point.
* `distanceTree()` to `PGS_Contour`. Generates a tree structure representing the shortest paths from a start point to all other vertices in a mesh.
* `vertexCount()` to `PGS_ShapePredicates`. Returns the total number of vertices that make up a shape.
* `matchingQuadrangulation()` to `PGS_Meshing`. Converts a triangulation into a quadrangulation, by pairing up triangles and merging them into high-quality quads.
* `filterNear()` to `PGS_SegmentSet`. Removes segments that are near others.
* `spiralSortFaces()` to `PGS_Optimisation`. Reorders the faces of a mesh into an anti-clockwise “spiral” (breadth-first rings) starting from a given face.
* `centroidSortFaces()` to `PGS_Optimisation`. Reorders the faces of a mesh by the x and then y coordinates of their centroids.
* `radialSortFaces()` to `PGS_Optimisation`. Sorts the faces of a mesh radially around a given centre.
* `unionLines()` to `PGS_ShapeBoolean`. Unions the linework of two shapes, creating polygonal faces from their intersecting lines.
* `closestVertex()` and `farthestVertex()` to `PGS_Optimisation`. Returns the closest/farthest vertex of a shape to a query point.
* `farthestPoint()` to `PGS_Optimsation`. Finds the farthest point in the collection from a specified point.
* `annularBricks()` to `PGS_Tiling`. Generates a geometric arrangement composed of annular-sector bricks arranged in concentric circular rings.
* `overlapRegions()` to `PGS_ShapeBoolean`. Finds the regions where at least two shapes overlap.
* `normalise()` to `PGS_Processing`. Normalises a shape by standardising its vertex ordering and orientation.
* `boundingBox()` to `PGS_Hull`. Calculates the axis-aligned bounding box (replaces `envelope()` in `PGS_Optimisation`.)
* `farthestPointVoronoi()` to `PGS_Voronoi`. Generates a farthest-point Voronoi diagram for a given set of sites and a bounding box.
* `intersections()` to `PGS_SegmentSet`. Computes all intersection points between two collections of line segments.
* `minimumWidthAnnulus()` to `PGS_Optimisation`. Computes the minimum-width annulus (ring) that encloses the vertices of a shape.
* Overloads of `minimumBoundingCircle()` and `maximumInscribedCircle()` that accept a PVector to output the circle center and radius.
* `createRect()` to  `PGS_Construction`. Creates a rectangle with uniformly rounded corners
* New method signature for `PGS_Meshing.areaMerge()` that allows merging faces until the mesh contains exactly a user-specified number of faces.
* `minimumInteriorAngle()` to `PGS_ShapePredicates`. Computes the minimum interior angle of a shape.
* New method signature for `isolines()` having an intervals parameter that specifies the number of contour levels to generate.
* New method signature for `straightSkeleton()` that accepts an integer to control the number of nearest neighboring edges considered during collision detection.
* `contrastField()` to `PGS_Contour`. Generates vector contour lines representing a "contrast field" of a shape with respect to a given reference point.
* `arcDivision` to `PGS_Tiling`. Creates a cellular partition of the plane using arcs formed by circles seeded along its boundary.
* `sliceDivision` to `PGS_Tiling`. Divides the plane into randomly “sliced” polygonal regions.
* New method signature for `pointsOnExterior()` having a starting point offset parameter that specifies the distance along the perimeter to start sampling points.
* `centroidSplit()` to `PGS_Processing`. Splits the input shape into n wedge-shaped regions by connecting the centroid to points along the perimeter.
* `createHobbyCurve()` to `PGS_Construction`. Creates a Hobby curve from a set of control points.
* `pruneRandomRemoveN()` to `PGS_PointSet`. Randomly removes exactly N points from a list of points.
* `pruneRandomToN()` to `PGS_PointSet`. Randomly prunes a list of points to exactly N points.
* `convexMaximumInscribedCircle()` to `PGS_Optimisation`. Computes the largest inscribed circle of a convex polygon (faster and exact).
* `dissolve()` to `PGS_Processing`. Dissolves the linear components of a shape into a set of unique maximal-length lines

### Changes
* Optimised `PGS_CirclePacking.tangencyPack()`. It's now around 1.5-2x faster and has higher precision.
* `PGS_Conversion.roundVertexCoords()` now returns a rounded copy of the input (rather than mutating the input).
* Outputs from `PGS_Conversion.toDualGraph()` will now always iterate deterministically on inputs with the same geometry but having a different structure.
* `PGS_Contour.straightSkeleton()` now always uses a more robust approach (which has been sped up considerably too).
* Optimised `ColoringAlgorithm.RLF` (the speed increase grows with input size).
* Improved `PGS_PointSet.findShortestTour()` TSP algorithm. It now uses a more effective heuristic that finds shorter tours in less time.
* `PGS_Meshing.extractInnerEdges()` no longer dissolves edges in the output.
* `PGS_Morphology.simplifyHobby()` is much faster, particularly on shapes with many vertices.
* Optimised `PGS_Processing.maximumPerimeterSquare()`. It's about 2x faster.
* Varying `sigma` in `PGS_smoothGaussian()` no longer causes "wobblyness" in the output.
* New method signature for `PGS_Morphology.buffer()` that accepts a cap style parameter.
* `PGS_PointSet.squareGrid()` now populates the grid with points upto and including `xMax` and `yMax` (inclusive).
* Improved `PGS_Transformation.touchScale()` algorithm. It's now more performant and robust.
* `PGS_Tiling.triangleSubdivision()` can now begin from both diagonal axes, not just the top-left to bottom-right diagonal.
* `PGS_Processing.pointsOnExterior()` methods now return points on all elements of a shape, not just the perimeter of the first polygon.
* `PGS_Processing.segmentsOnExterior()` now return segments on all elements of a shape, not just the perimeter of the first polygon.
* These methods in `PGS_Morphology` now process any and all polygon/line elements in a shape: `chaikinCut()`, `smoothGaussian()`, `simplifyDCE()`, `simplifyHobby()`, `smoothEllipticFourier()`, `round()`.

### Fixed
* `PGS_Morphology.rounding()` no longer gives invalid results.
* `PGS_ShapePredicates.elongation()` now correctly measures shape elongation (previously inverted, now returns 1 for highly elongated shapes).
* `PGS_Conversion.toGraph()` now processes `LINES` shapes correctly.
* `PGS_Meshing.urquhartFaces()` no longer errors on triangulation inputs with no constraints.
* `PGS_Tiling.triangleSubdivision()` subdivision is now deterministic across `maxDepth` for a given seed.
* `PGS_Tiling.rectSubdivision()` subdivision is now deterministic across `maxDepth` for a given seed.
* `PGS_Morphology.pinchWarp()` now preserves closed polygon inputs.

### Removed

## **2.0** *(2025-01-11)*

**NOTE: Beginning at v2.0, PGS is built with Java 17.**

### Added
* `findShortestTour()` to `PGS_PointSet`. Computes an <i>approximate</i> Traveling Salesman path for a set of points.
* `pruneSparsePoints()` to  `PGS_PointSet`. Prunes a list of points by removing points that are considered not sufficiently dense (far away from their nearest neighbours); a counterpart to `prunePointsWithinDistance()`.
* Additional method signature for `PGS_Morphology.variableBuffer()` that accepts a callback function to define the buffer value at each vertex.
* `boundsCenter()` to `PGS_Transformation`. Computes the center of the bounding box of a shape.
* Additional method signature for `delaunayTriangulation(points)` that supports a boundary constraint.
* `fix()` to `PGS_Processing`. Attempts to fix shapes with invalid geometry.
* Additional method signature for `frontChainPack()` that accepts a random seed.
* `isClockwise()` to `PGS_ShapePredicates`. Determines if the vertices of the specified shape form a clockwise loop.
* `extractInnerVertices()` to `PGS_Meshing`. Extracts all inner vertices from a mesh.
* `thomasClusters()` to `PGS_PointSet`. Generates random points having clustered properties using the Thomas Point Process.
* `transform()` and `transformWithIndex()`* to `PGS_Processing`. Applies a specified transformation function to each child of the given PShape and returns a new PShape containing the transformed children (*additionally with child's index).
* `apply()` and `applyWithIndex()`* to `PGS_Processing`. Applies a specified function to each child of the given PShape (*additionally with child's index).
* `toContours()` to `PGS_Conversion`. Extracts the contours from a POLYGON or PATH PShape, represented as lists of PVector points.
* `segmentsOnExterior()` to `PGS_Processing`. Extracts evenly spaced dashed line segments along the perimeter of a shape.
* `multiplicativelyWeightedVoronoi()` to `PGS_Voronoi `. Generates a Multiplicatively Weighted Voronoi Diagrams diagram for a set of weighted sites.
* `applyRandomWeights()` to `PGS_PointSet`. Applies random weights within a specified range to a list of points.
* `findContainingFace()` to `PGS_Meshing`. Finds the single face from the mesh that contains the query point.
* `findBreaks()` to `PGS_Meshing`. Returns the locations of invalid mesh face boundary segments if found.
* `pinchWarp()` to `PGS_Morphology`. Applies a pinch warping effect to a shape, distorting vertices towards a specified point.

### Changes
* Packed circles from `PGS_CirclePacking.stochasticPack()` will now always lie within shape bounds.
* `PGS_Processing.pointsOnExterior()` methods now respect GROUP shapes and holes (inner rings) and will populate them with points.
* `PGS_Morphology.simplifyDCE()` now supports GROUP shapes and polygon holes.
* `PGS_Morphology.interpolate()` is much faster on shapes with many vertices.
* Removed superfluous `height` argument from `PGS.createSupercircle()` method signature.
* Renamed `fromPVector(shell, holes)` in `PGS_Conversion` to `fromContours(shell, holes)`.
* Moved `PGS_Processing.cleanCoverage()` to `PGS_Meshing` and renamed to `fixBreaks()`.

### Fixed
* `urquhartFaces()`, `relativeNeighborFaces()`, `gabrielFaces()` and `spannerFaces()` from `PGS_Meshing` now preserve holes from the input.
* The output of `PGS_Morphology.smoothGaussian()` is no longer (slightly) affected by the vertex ordering of the input.
* The `transform` and `reference` arguments for `PGS_Transformation.align()` were the wrong way round.

### Removed
* `simplifyDCE(shape, targetNumVertices)` and `simplifyDCE(shape, vertexRemovalFraction)` in favour a single method that accepts a user-defined termination callback that is supplied with the current vertex candidate's coordinate, relevance score, and the number of vertices remaining.


## **1.4.0** *(2023-07-29)*

### Added
*  `sobolLDS()` to `PGS_PointSet`. Generates a set of 2D deterministic stratified points from the Sobol low discrepancy sequence.
*  `cluster()` to `PGS_PointSet`. Clusters a collection points into N groups (using k-means).
* `double[][]` conversion methods to `PGS_Conversion`. Converts simple PShapes to and from their `double[p1, p2, ...][x, y]` representation.
* `weightedMedian()` to `PGS_PointSet`. Finds the geometric median point of a set of weighted sample points.
* `median()` to `PGS_ShapePredicates`. Computes the geometric median location of a shape's vertices.
* `isConformingMesh()` to `PGS_ShapePredicates`. Determines whether a GROUP shape forms a conforming mesh / valid coverage.
* `createRandomSFCurve()` to `PGS_Construction`. Creates a random space-filling curve.
* `createTaijitu()` to `PGS_Construction`. Creates a _Taijitu_ shape (a geometric representation of the Taoist symbol of yin and yang).
* `createArbelos()` to `PGS_Construction`.  Creates an _arbelos_ figure.
* `createTeardrop()` to `PGS_Construction`.  Creates a teardrop figure.
* `createGear()` to `PGS_Construction`.  Creates a gear figure.
* `createSponge()` to `PGS_Construction`. Creates a sponge-like porous structure.
* `createRandomBezierPolygon()` to `PGS_Construction`. Generates a smooth or spiky random polygon comprising Bezier curves.
* `createSuperRandomPolygon()` to `PGS_Construction`. Generates a highly customisable random polygon based on a square grid of cells.
* `maximumPerimeterSquare()` to `PGS_Optimisation`. Finds the largest square whose 4 vertices each lie on the perimeter of a shape.
* `rectPack()` to `PGS_Optimisation`. Packs a collection of rectangles into rectangular 2D bin(s).
* `reorderChildren()` to `PGS_Conversion`. Reorders the child shapes of a shape according to given comparator.
* `scaleAreaTo()` to `PGS_Transformation`. Scales a given shape to a target shape area.
* `scaleArea()` to `PGS_Transformation`. Scales the area of a given shape by a specified scale factor.
* `circleCoverage()` to `PGS_Optimisation`. Covers a polygon with n circles.
* Additional method signature for `PGS_Conversion.fromPVector()` that accepts a list of holes, each defined a list of by PVectors.
* `simpleSubtract()` to `PGS_ShapeBoolean`. Subtracts inner holes that lie within a given shell from the shell, without geometric processing.
* `fromQuadraticBezier()` and `fromCubicBezier()` to `PGS_Conversion`. Makes a PATH shape representing a bezier curve (having equidistant sampling) given by its parameters.
* `simplifyHobby()` to `PGS_Morphology`. Creates a smooth Hobby Curve from the vertices of a shape.
* `toPShape()` to `PGS_Triangulation`. Converts a triangulated mesh object to a PShape representing the triangulation -- helpful when working with the raw mesh.
* `extractHoles()` to `PGS_Processing`. Extracts all the holes from a shape.
* Additional method signature for `PGS_Processing.fromPVector()` that accepts a random seed.
* `visibilityPolygon()` to `PGS_Optimisation`. Computes the area visible from a given point in a space, considering occlusions caused by obstacles.
* Additional method signature for `PGS_CirclePacking.stochasticPack()` that accepts a random seed.
* `filterChildren()` to `PGS_Processing`. Filters the children of a shape object based on a given Predicate function.
* `fromGraph()` to `PGS_Conversion`. Converts a graph consisting of PVectors and PEdges into a PShape by polygonizing its edges.
* `smoothMesh()` to `PGS_Meshing`. Smoothes a mesh via iterative weighted Laplacian smoothing.
* `stochasticMerge()` to `PGS_Meshing`. Randomly merges together adjacent faces of a mesh.
* `areaMerge()` to `PGS_Meshing`. Merges/dissolves small faces of a mesh into their neighboring faces.
* `simplifyMesh()` to `PGS_Meshing`. Simplifies the boundaries of the faces in a mesh while preserving the original mesh topology.
* `nodeNonMesh()` to `PGS_Meshing`. Transforms a non-conforming mesh shape into a conforming mesh via "noding".
* `splitEdges()` to `PGS_Meshing`. Splits each edge of a given mesh shape into a specified number of equal parts.
* `subdivideMesh()` to `PGS_Meshing`. Subdivides the faces of a mesh using the simple Catmull-Clark split approach.
* `toCircles()` to `PGS_Conversion`. Creates a PShape having circle geometries representing a collection of circles.
* `fromPShape()` to `PGS_SegmentSet`. Extracts a list of unique PEdge segments representing the given shape.
* `stretch()` to `PGS_SegmentSet`. Stretches segments in a list by a specified factor.
* `nest()` to `PGS_Processing`. Creates a nested shape having n levels of inner polygons.
* `largestEmptyCircles()` to `PGS_Optimisation`. Finds the N largest empty circles amongst a set of obstacle geometries within a boundary.
* Additional method signature for `PGS_CirclePacking.maximumInscribedPack()` that accepts a minimum radius threshold.
* `getPolygonInteriorSegments()` to `PGS_SegmentSet`. Retains line segments from a set of line segments that are wholly contained within a given shape.
* `minimumAreaRectangle()` to `PGS_Optimisation`. Computes the minimum-area rectangle that encloses a shape.
* `binPack()` to `PGS_Optimisation`. Packs irregular polygonal shapes into rectangular containers (bins).
* `smoothEllipticFourier()` to `PGS_Morphology`. Smoothes a shape using its elliptic fourier descriptors.
* `efdSimilarity()` to `PGS_ShapePredicates`. Quantifies the similarity between two shapes, using elliptic fourier descriptors.
* `dissolve()` to `PGS_SegmentSet`. Dissolves a collection of edges into a set of maximal-length linestrings.
* `toCentroidDualGraph()` to `PGS_Conversion`. Converts a mesh-like PShape into its centroid-based undirected dual-graph.
* `isValid()` to `PGS_ShapePredicates`. Checks if a PShape is valid, and reports the validation error if it is invalid.
* `obstaclePack()` to `PGS_CirclePacking`. Packs circles of varying radii within a given shape, whilst respecting pointal obstacles.
* `align()` to `PGS_Transformation`. Aligns one polygon shape to another, by finding the optimal transformation.
* `extractInnerEdges()` to `PGS_Meshing`. Extracts all inner edges from a mesh.
* `centerLine()` to `PGS_Contour`. Determines the longest center line passing through a given shape.
* Additional signatures for `PGS_Conversion.toWKB()` and `.fromWKB()` that write/read the binary shape representation into a file.
* `pointOnExteriorByDistance()` to `PGS_Processing`. Extracts a point from the perimeter (exterior) of the given shape at some distance along its perimeter.
* A new mesh-coloring strategy: `RLF_BRUTE_FORCE_4COLOR`. Repeatedly calls (upto 250 times) the recursive largest-first (RLF) algorithm until a 4-coloring is found.

### Changed
* Reimplemented `PGS_Processing.equalParition()`. New algorithm is ~2x faster. Also removed `precise` parameter from method signature (no longer necessary).
* Reimplemented `PGS_Processing.simplifyDCE()`. New algorithm is much faster, particularly on large inputs.
* Reimplemented `PGS_Processing.cleanCoverage()`. New algorithm is much faster, particularly on large inputs.
* `toPVector()` now works on GROUP shapes (returning vertices from all child shapes). 
* Improved *Doyle Spiral* implementation. Outputs on some combinations of argument inputs should be better.
* `PGS_ShapePredicates.holes()` now supports GROUP shapes.
* `PGS_Morphology.smoothGaussian()` now supports GROUP shapes.
* Reimplemented `PGS_Hull.convexHull()`. New algorithm is faster, and particularly so on large input sizes.
* Added a `relaxations` parameter to `innerVoronoi()` methods in `PGS_Voronoi`. Performs Lloyd's relaxations leading to centroidal voronoi.
* Improved how shapes containing bezier vertices are sampled during conversion. Bezier elements are now sampled at exactly equidistant steps.
* Replaced all instances of `System.currentTimeMillis()` with `System.nanoTime()`. Helps the randomness of outputs when called quickly within a loop.
* Offset curve methods now handle (unclosed) path shapes.
* Improved robustness of `PGS_ShapePredicates.maximumInteriorAngle()`.
* The 4 simple `PGS_ShapeBoolean` methods now preserve the style of input shape `a` in their output.
* `PGS_createRandomPolygon` can now accept a random seed.
* Reimplemented `PGS_CirclePacking.maximumInscribedPack()`. New algorithm is faster, particularly so on higher circle counts.
* Renamed `miniumumBoundingRectangle()` to `minimumWidthRectangle()`.
* `intersectMesh()` and `subtractMesh()` now fully preserve the styling of original mesh faces.
* `PGS_Contour.medialAxis()` now returns dissolved maximal-length lines, rather than line segments only.
* `PGS_Processing.tangentAngle()` values correspond to the angle that the tangent line makes with the positive x-axis (east), orientated clockwise, regardless of polygon orientation.

### Fixed
* A slow collections size call included in `prunePointsWithinDistance()` was making it much slower than it should have been.
* Shape Y coordinates were being inverted during `fromJava2D()` conversion.
* The `from` and `to` arguments for `interpolate()` were the wrong way round.
* Hearts produced by `PGS_Construction.createHeart()` were slightly squished in the vertical direction.
* `PGS_ShapeBoolean.unionMesh()` now handles meshes with holes correctly (holes were filled in previously).
* `PGS_Processing.extractPerimeter()` now behaves as expected when perimeter location values are negative.
* Positive-valued offset arguments passed to `point[s]OnExterior()` methods could incorrectly produce offsets towards the interior of a shape. Such values will now always correspond to offset **away** from a shape's interior.
* `PGS_ShapePredicates.holes()` now identifies and counts gaps in meshes as holes.
* Quads made by `splitQuadrangulation` were unclosed and are now closed polygons.
* `PGS_Conversion.toGraph()` no longer adds a spurious closing edges on LINE shapes.

## **1.3.0** *(2022-10-20)*

### Added
#### Classes
* **`PGS_Hull`** — a dedicated class for convex and concave hulls of polygons and point sets.
* **`PGS_SegmentSet`** — a class that generates random sets of <i>non-intersecting</i> line segments.

#### Methods
* `equalPartition()` to `PGS_Processing`. Partitions a shape into N approximately equal area polygons.
* `trapezoidPartition()` to `PGS_Processing`. Partitions a shape into axis-aligned trazepoids.
* `fromChildren()` to `PGS_Conversion`. Creates a single GROUP parent shape from a list of child shapes.
* `WKT` and `WKB` conversion methods to `PGS_Conversion`. Converts PShapes to and from their *Well-Known Text* / *Well-Known Binary* representation.
* `Encoded Polyline` conversion methods to `PGS_Conversion`. Converts PShapes to and from a Google Encoded Polyline representation.
* `GeoJSON` conversion methods to `PGS_Conversion`. Converts PShapes to and from a GeoJSON representation.
* `toJava2D()` and `fromJava2D()` to `PGS_Conversion`. Converts PShapes to and from Java2D/java.awt shape objects.
* `originScale()` to `PGS_Transformation`. Scales a shape relative to the origin (0, 0).
* `resizeByWidth()` and `resizeByHeight()` to `PGS_Transformation`. Resizes a shape to a given width/height, whilst resizing the height/width to maintain the original aspect ratio.
* `resizeByMajorAxis()` to `PGS_Transformation`. Resizes a shape (based on the longest axis of its envelope) to a given size.
* `translateEnvelopeTo()` and `translateCornerTo()` to `PGS_Transformation`. These methods translate a shape based on its envelope.
* A new mesh-coloring algorithm: `GENETIC`, which finds a coloring via a genetic algorithm.
* `toGraph()` to `PGS_Conversion`. Converts a shape to a (jGraphT) graph, representing its dual-graph (this method was previously private).
* `fromGraph()` to `PGS_Conversion`. Converts a (jGraphT) graph to a shape, using a Force-Directed placement algorithm.
* `sphericity()`, `elongation()` and `maximumInteriorAngle()` to `PGS_ShapePredicates`.
* `findContainingShape()` to `PGS_ShapePredicates`. Finds the child shape in a GROUP shape that contains a query point.
* `overlap()` to `PGS_ShapePredicates`. Measures the degree of mutual overlap between two shapes.
* `equalsExact()`, `equalsNorm()` and `equalsTopo()` to `PGS_ShapePredicates`. These methods test for equality between two shapes according to different criteria.
* `createRectangularSpiral()` to `PGS_Construction`. Creates a rectangular-shaped spiral.
* `createBlobbie()` to `PGS_Construction`. Creates a "blob"-like shape.
* `largestEmptyCircle()` to `PGS_Optimisation`. Finds the largest empty circle in a set of obstacle geometries.
* `hilbertSort()` to `PGS_PointSet`. Sorts a list of points according to their location on a Hilbert curve.
* `tangentAngle()` to `PGS_Processing`. Finds the angle a the line tangent to a shape at a certain point on its perimeter.
* `variableBuffer()` to `PGS_Morphology`. Buffers a shape with a buffer whose distance varies along the shape's perimeter.
* `toGraph()` and `toDualGraph()` to `PGS_Triangulation`. Converts a triangulation mesh to a direct, or dual, (jGraphT) graph representation.
* `chordalAxis()` to `PGS_Contour`. Finds the chordal axis (a type of skeleton) of a shape.
* `tangencyPack()` to `PGS_CirclePacking`. Generates a circle packing having a pattern of tangencies specified by a triangulation.
* Added methods for Hilbert Curve, Sierpinski Carpet, Koch Snowflake and Sierpinski Tri-Curves to `PGS_Construction`.
* `poissonN()` to `PGS_PointSet`. Produces as Poisson distribution having exactly N points.
* `removeHiddenLines()` to `PGS_Processing`. Removes hidden lines from a set of overlapping/occluded polygons.
* `relativeNeighborFaces()` to `PGS_Meshing`. Finds the relative neighbour faces of a triangulation.
* `spannerFaces()` to `PGS_Meshing`. Finds the relative neighbour faces of a greedy sparse spanner of a triangulation.
* `minimumSpanningTree()` to `PGS_PointSet`. Finds the Euclidean minimum spanning tree of a set of points.
* `repulsionPack()` to `PGS_CirclePacking`. Generates a circle packing of a shape via iterative pair-repulsion.
* `simplifyDCE()` to `PGS_Morphology`. Simplifies a shape using *Discrete Curve Evolution*.
* `compoundVoronoi()` to `PGS_Voronoi`. Creates a Voronoi diagram for a set of disjoint shapes.
* Additional method signature for `buffer()` that accepts a buffer style parameter.
* Additional method signature for `offsetCurvesInward()` that accepts a curves number parameter.
* `intersectMesh()` and `subtractMesh()` to `PGS_ShapeBoolean`. Performs the associated boolean operations on mesh-like shapes, preserving individual faces during the operation (rather than dissolving remaining elements).
* `dilationErosion()` to `PGS_Morphology`. Applies a positive followed by a negative buffer (in a single operation).
* `eliminateSlivers()` to `PGS_Processing`. Removes narrow areas ("slivers") from a shape.
* `reducePrecision()` to `PGS_Morphology`. Reduces the precision of a shape, whilst ensuring the output shape is valid.
* `distanceField()` to `PGS_Contour`. Generates a contour map based on a distance field of a shape.
* `hatchSubdivision()` to `PGS_Tiling`. Randomly subdivides the plane into equal-width strips having varying lengths.
* `squareTriangleTiling()` to `PGS_Tiling`. Generates a non-periodic tiling, comprising squares and equilateral triangles.
* `cleanCoverage()` to `PGS_Processing`. Removes gaps and overlaps from meshes/polygon collections.
* `sineWarp()` to `PGS_Morphology`. Warps/perturbs a shape by displacing vertices according to a sine wave following the perimeter.
* `hilbertSortFaces()` to `PGS_Optimisation`. Sorts the faces of a GROUP shape according to hilbert curve index of each face's centroid coordinate.

### Changed
* **NOTE**: Moved all hull methods from `PGS_Processing` to `PGS_Hull`.
* Renamed `partition()` to `convexPartition()`.
* `PGS_Conversion.fromPShape()` (a major method used internally) now applies any shape affine transformations (such as `rotate()`, `scale()`, `translate()`) to the resulting geometry.
* `earCutTriangulation()` now uses JTS' implementation which supports inputs with holes.
* `PGS_Morphology.smoothGaussian()` now uses a higher default resolution.
* `PGS_Contour.straightSkeleton()` now supports multi-polygonal inputs and outputs faces (in addition to bones and branches, as before).
* `PGS_Contour.straightSkeleton()` uses a different implementation that is ~50x faster!
* Renamed `maximumInscribedRectangle()` to `maximumInscribedAARectangle()` ("axis-aligned").
* `PGS_Optimisation.maximumInscribedRectangle()` now finds the maximum-area inscribed rectangle of arbitrary orientation.
* `PGS_Transformation.touchScale()` now scales shapes that are contained within a larger shape.
* Reimplemented `PGS_CirclePacking.maximumInstribedPack()`. New algorithm is perfectly accurate and is ~10x faster!
* `PGS_Conversion.fromPVector()` now outputs an unclosed path shape if the input vertices are unclosed (rather than always treating the input as a closed polygon).
* `PGS_Transformation.resize()` now resizes a shape with respect to its center.
* `PGS_Morphology.smoothGaussian()` now supports polygons with holes.
* Reimplemented `PGS_PointSet.poisson()`. New algorithm is faster and produces better quality point set outputs.
* Styling methods in `PGS_Conversion()` (such as `setAllFillColor()`) now return the (mutated) input (rather than being `public void`), to help method chaining.
* GROUP PShapes having different child types (paths and polygons for instance) are now fully preserved during PShape<->Geometry conversion.
* `snapHull()` now uses a JTS-based implementation which improves the range of output and meaningfulness of the snap parameter (now 0...1).
* All methods in `PGS_ShapePredicates()` now output `double`.

### Fixed
* NPE when shapes created with `createShape()` in the P2D renderer were passed to `fromPShape()` (#55).
* `slice()` would sometimes fail to return some rectangular slices on a concave input (and it's more robust too now).
* Error if a GROUP shape was passed to `point(s)OnExterior()` methods.
* Triangulation methods now respect holes on shapes whose vertices wind opposite to convention (such as letter shapes created from `PFonts`).
* `fromPShape()` now properly converts singular shapes consisting of multiple contours that in turn represent multiple polygons (#67). (Note boolean flag `HANDLE_MULTICONTOUR` should be toggled to enabled this feature).
* Conversion error with shapes created via `createShape(TRIANGLE)`.
* `edgeCollapse` and `centroid` quadrangulation methods now respect shape/triangulation holes.

### Removed
* `earCutTriangulation(List<PVector> points)` from `PGS_Triangulation`.
* `isolinesFromGrid()` from `PGS_Contour` (dependency too large).
* `voronoiCirclesDiagram()` from `PGS_Voronoi` (achieved by `compoundVoronoi()`).
* `voronoiCells()` from `PGS_Voronoi` (replaced by `innerVoronoi()`).
* `voronoiDiagram(IncrementalTin tin)` from `PGS_Voronoi`.

## **1.2.0** *(2021-12-15)*

### Added
#### Classes
* **`PGS_PointSet`** — a class that generates sets of 2D points having a variety of different distributions and constraints.
* **`PGS_Coloring`** — a class for intelligent coloring of meshes (or mesh-like shapes) such that no two adjacent faces have the same color, while minimising the number of colors used.
* **`PGS_Tiling`** — a class for tiling, tessellation and subdivision of the plane using periodic or non-periodic geometric shapes.
* **`PGS_Meshing`** - a class to host mesh generation methods (excluding triangulation).

#### Methods
* `toPointsPShape()` to `PGS_Conversion`. Generates a `POINTS` type PShape from a list of PVector points.
* 3 additional method signatures (one  for each return type) for `delaunayTriangulation()` that accept a PShape only, returning a constrained triangulation.
* `minimumBoundingTriangle()` to `PGS_Optimisation`. Computes the minimum-area bounding triangle that encloses a shape or point set.
* `unionMesh()` to `PGS_ShapeBoolean`. Quickly and efficiently unions/merges the faces of a mesh-like shape together.
* `setAllStrokeToFillColor()` to `PGS_Conversion`. Sets the stroke color to the fill color for a PShape and all its descendants (separately).
* `copy()` to `PGS_Conversion`. Deep copies / clones a PShape.
* A number of new primitives to `PGS_Construction`: *serpinskiCurve*, *linearSpiral*, *fermatSpiral*.
* `extractPerimeter()` to `PGS_Processing`. Extracts a portion/subline of the perimeter of a shape between two locations.
* `interpolate()` to `PGS_Morphology`. Generates an intermediate shape between two shapes by interpolating/morphing between them.

### Changed
* `PGS_Construction` now preserves a PShape's *fillColor*, *strokeColor* and *strokeWeight* throughout forward-backward conversion. This behaviour can be toggle using the class's `PRESERVE_STYLE` flag (default = true). Note that PGS' methods will generally not preserve the style of the original PShape because JTS does not preserve geometry user data during its operations.
* `fieldWarp()` now supports `POINTS` and `GROUP` PShapes.
* `removeSmallHoles()`, `round()` and `chaikinCut()` now support `GROUP` PShape inputs.
* `partition()`, `split()` and `slice()` (from `PGS_Processing`) now output a single `GROUP` PShape (rather than a list of PShapes).
* During conversion, JTS MultiGeometries that contain a single geometry only will be converted to a first-class PShape (rather than a GROUP PShape containing one child).
* Output PShapes are now always created with a shape family of `PATH` (rather than `GEOMETRY`) to maximise compatibility with the `P2D` renderer.
* `PGS_Contour.isolines()` now accepts a contour smoothing parameter.
* `PGS_Processing.polygonizeLines()` is now more robust and faster.
* Moved `urquhartFaces()` and `gabrielFaces()` from `PGS_Triangulation` to `PGS_Meshing`.
* Renamed `micycle.pgs.utility` package to `micycle.pgs.commons`.

### Fixed
* Occasional out of bounds error with Poisson Distribution.
* Error when constrained voronoiDiagram called with `GROUP` PShape input.
* Removing duplicate vertices during PShape->Geometry conversion would remove every vertex (not just the duplicated ones).

### Removed
- `PGS_Contour.straightSkeletonSolub()` (didn't meet robustness standards).

## **1.1.3** *(2021-09-01)*
### Added
- `diameter()` to `PGS_ShapePredicates`. Computes the diameter of a shape.
- `width()` and `height()` to `PGS_ShapePredicates`.
- `createRing()` to `PGS_Construction`. Generates ring-shaped PShapes.
- `roundVertexCoords()` to PGS_Conversion. Rounds the x and y coordinates of all vertices belonging to a shape.
### Changed 
- The approach used by `PGS_Triangulation.urquhartFaces()`. The new approach is typically ~3.5x faster!
- `polygonizeLines()` now returns a `GROUP` PShape (where each face is a child shape), rather than `List<PShape>`.
- Reduced buffer line simplification applied during `offsetCurvesOutwards()`  (outer-most lines are now noticeably more smooth).
- `offsetCurvesOutward()` now supports multi polygons (GROUP PShapes).
- Algorithm used by `PGS_PointSet.poisson()`; poisson point outputs are now more densely packed and more regularly spaced.
- Triangulation methods now output `GROUP` PShapes, so individual triangles are more easily accessible.

### Fixed
- `PGS_Triangulation.gabrielFaces()` no longer retains some edges that should have been removed according to the Gabriel graph condition.
- Error that occurred during PShape conversion from very small `ELLIPSE` primitives. 
- Conversion now supports `GROUP` PShapes containing multiple shape types (such as line and polygon).
- `offsetCurvesInward()` applied to `GROUP` PShapes no longer has a line joining shape islands.

## **1.1.2** *(2021-08-10)*
### Added
- `polygonizeLines()` to `PGS_Processing`. Computes the polygonal faces formed by a set of intersecting line segments.
- Additional method signature for `PGS_Processing.generateRandomGridPoints()` that accepts a random seed.
- `fieldWarp()` to `PGS_Morphology`. Warps a shape by displacing vertices according to a 2D noise vector field.
- `radialWarp()` to `PGS_Morphology`. Warps a shape by displacing vertices along a line between each vertex and the shape centroid.
- Expand PGS_Conversion to support conversion between:
  - `TRIANGLES` PShape➜JTS `MultiPolygon`
  - `QUADS` PShape➜JTS `MultiPolygon`

### Fixed
- Issue with negative rotation values in `PGS_Transformation.rotateAroundCenter()`.

## **1.1.1** *(2021-07-28)*
### Added
- `voronoiCells()` to `PGS_Voronoi`. Generates Voronoi diagrams from shapes or point sets, outputting the diagram as polygonal cells (rather than lines only, as before).
- Additional method signature for `voronoiDiagram()` that accepts a list of points (rather than PShapes only, as before).
- `findContainedPoints()` to `PGS_ShapePredicates`. Tests each point in a given point set whether it is contained in a shape, returning only those points that are contained.

### Changed 
- Constrained Voronoi diagrams are now constrained to envelope of input shape, rather than a arbitrarily large area.
- Refactored `List<PVector>` method arguments to `Collection<PVector>` where possible.

### Fixed
- `generateRandomPoints()` no longer skips over small subsections of shapes when generating random points.

## **1.1.0** *(2021-06-13)*

### Added
#### Classes
- **`PGS_CirclePacking`** — a class for circle packings of shapes, subject to varying constraints and patterns of tangencies

#### Methods
- `closestPointPair()` to `PGS_Optimisation`. Efficiently computes the **closest** pair of points in a set of points.
- `farthestPointPair()` to `PGS_Optimisation`. Efficiently computes the **farthest** pair of points in a set of points.
- `chaikinCut()` to `PGS_Morphology`. Smoothes shapes via iterated corner cuts.
- `createHeart()` to `PGS_Construction`. Generates heart-shaped PShapes.
- `urquhartFaces()` to `PGS_Triangulation`. Tessellates a triangulation into polygons corresponding to the faces of an _Urquhart graph_.
- `gabrielFaces()` to `PGS_Triangulation`. Tessellates a triangulation into polygons corresponding to the faces of an _Gabriel graph_. 
- Additional method signature for `earCutTriangulation()` accepts a PShape argument (previously it accepted a list of points only).
- Additional method signature for `generateRandomPoints()` that accepts a random seed.
- Additional method signature for each of the existing 3 *Delaunay Triangulation* methods, accepting a collection of points only.
- Expand `PGS_Conversion` to support conversion between:
  - `PATH` PShape⟷JTS `LineString`
  - `POINTS` PShape⟷JTS `MultiPoint`
  - `LINES` PShape⟷JTS `MultiLineString`

### Changed 
- Split `PGS_Processing.concaveHull()` into `concaveHullDFS()` and `concaveHullBFS()` (the method previously used the BFS approach only).
- Compute (rather than ignore) circle sites of radius 0 (these are effectively points) in `PGS_Voronoi.voronoiCirclesDiagram()`.
- Replaced the algorithm used by `PGS_Processing.generateRandomPoints()` with a triangulation-based approach. The new approach is ~10x faster!
- Renamed `delaunayTriangulationTin()` to `delaunayTriangulationMesh()`.
- Renamed `poissonTriangulation()` to `poissonTriangulationPoints()` (the method of the same original name now outputs a PShape). 

### Fixed
- Error when `concaveHull2()` was called with alpha > 1.
- Concave hull methods no longer mutate the input point set.
- PShapes marked as closed and having less than 3 vertices could cause an error during conversion ([#22](https://github.com/micycle1/PGS/issues/22)).
- `PGS_Conversion.toPVector()` now handles [primitive](https://processing.org/examples/shapeprimitives.html) PShapes.
- Constrained Delaunay triangulations now respect shape holes.

### Removed
- `PGS_Processing.concaveHull()` (see *Changed*)

## **1.0.0** *(2021-05-06)*
