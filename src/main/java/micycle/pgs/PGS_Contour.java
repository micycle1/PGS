package micycle.pgs;

import static micycle.pgs.PGS.GEOM_FACTORY;
import static micycle.pgs.PGS_Conversion.fromPShape;
import static micycle.pgs.PGS_Conversion.toPShape;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.function.DoubleBinaryOperator;
import java.util.stream.Collectors;

import org.jgrapht.alg.interfaces.ShortestPathAlgorithm;
import org.jgrapht.alg.shortestpath.BFSShortestPath;
import org.jgrapht.graph.DefaultEdge;
import org.jgrapht.graph.SimpleGraph;
import org.locationtech.jts.algorithm.Angle;
import org.locationtech.jts.dissolve.LineDissolver;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateArrays;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.MultiLineString;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.geom.util.GeometryExtracter;
import org.locationtech.jts.operation.buffer.BufferOp;
import org.locationtech.jts.operation.buffer.BufferParameters;
import org.locationtech.jts.operation.buffer.OffsetCurve;
import org.locationtech.jts.operation.distance.DistanceOp;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.simplify.DouglasPeuckerSimplifier;
import org.locationtech.jts.simplify.TopologyPreservingSimplifier;
import org.tinfour.common.IIncrementalTin;
import org.tinfour.common.IQuadEdge;
import org.tinfour.common.SimpleTriangle;
import org.tinfour.common.Vertex;
import org.tinfour.contour.Contour;
import org.tinfour.contour.ContourBuilderForTin;
import org.tinfour.standard.IncrementalTin;
import org.tinfour.utils.HilbertSort;
import org.tinfour.utils.SmoothingFilter;

import com.github.micycle1.geoblitz.SegmentVoronoiIndex;
import com.github.micycle1.geoblitz.YStripesPointInAreaLocator;
import com.github.micycle1.grassfire4j.Grassfire;
import com.github.micycle1.grassfire4j.model.Model.Skeleton;

import micycle.medialAxis.MedialAxis;
import micycle.medialAxis.MedialAxis.MedialDisk;
import micycle.pgs.PGS.LinearRingIterator;
import micycle.pgs.color.ColorUtils;
import micycle.pgs.color.Colors;
import micycle.pgs.commons.FlowContours;
import micycle.pgs.commons.MarchingSquares;
import micycle.pgs.commons.MeanderKerf;
import micycle.pgs.commons.PEdge;
import micycle.pgs.commons.Venation;
import net.jafama.FastMath;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * Methods for producing interior contour structures from shapes.
 *
 * <p>
 * The algorithms in this class extract <em>derived linework</em>—such as
 * medial/chordal axes, straight skeletons, isolines, and field-derived
 * curves—computed from within the interior of a polygonal {@link PShape}. These
 * results describe the shape’s internal topology or scalar fields (e.g.,
 * distance-to-boundary), rather than directly editing the original boundary.
 *
 * <p>
 * <b>Note:</b> Outputs are typically vector linework (polylines) and may be
 * returned as GROUP {@code PShape}s. Depending on geometry complexity, some
 * methods may produce branching networks, multiple disjoint components, or
 * degenerate segments.
 *
 * @author Michael Carleton
 */
public final class PGS_Contour {

	/*
	 * TODO implement 'Base Point Split Algorithm for Generating Polygon Skeleton
	 * Lines'
	 */

	private PGS_Contour() {
	}

	/**
	 * Computes the medial axis of the given shape, providing a characterization of
	 * the skeleton of a shape.
	 * <p>
	 * The method employs three parameters to prune (simplify) the resulting medial
	 * axis according to distinct features.
	 * <p>
	 * The medial axis is computed from the vertices of the shape alone, so shapes
	 * with sparse vertices (such as rectangles) should be densified beforehand (see
	 * {@link PGS_Processing#densify(PShape, double) densify()}). Otherwise the
	 * result may be empty, or lie partly outside the shape.
	 *
	 * @param shape             The PShape to calculate the medial axis for.
	 * @param axialThreshold    A value in the range of 0 to 1 that determines the
	 *                          level of pruning based on the axial gradient. The
	 *                          axial gradient evaluates the variation in the
	 *                          shape's width per unit length along the axis,
	 *                          measured per edge segment. A value of 0 results in
	 *                          no pruning, while a value of 1 leads to the maximum
	 *                          possible pruning.
	 * @param distanceThreshold A value between 0 and 1 that determines the level of
	 *                          pruning based on the spatial distance from the root
	 *                          of the medial axis to the tail coordinate of each
	 *                          edge. A value of 0 results in no pruning, while a
	 *                          value of 1 results in maximum possible pruning.
	 * @param areaThreshold     A value between 0 and 1 that determines the level of
	 *                          pruning based on the aggregate feature area of each
	 *                          edge and its descendants in the medial axis. A value
	 *                          of 0 results in no pruning, while a value of 1
	 *                          results in the maximum possible pruning.
	 * @return A GROUP PShape containing maximal-length lines representing the
	 *         pruned edges of the medial axis.
	 */
	public static PShape medialAxis(PShape shape, double axialThreshold, double distanceThreshold, double areaThreshold) {
		final Geometry g = fromPShape(shape);
		final MedialAxis m = new MedialAxis(g);
		var medialSegments = prunedMedialSegments(m, axialThreshold, distanceThreshold, areaThreshold);
		return PGS_SegmentSet.dissolve(medialSegments);
	}

	/**
	 * Prunes a medial axis tree, as {@code MedialAxis.getPrunedEdges()} does, and
	 * returns the surviving edges as non-degenerate segments.
	 * <p>
	 * This tolerates degenerate trees that make the library method fail: adjacent
	 * disks sharing a centre (cocircular vertices, common on circles, ellipses and
	 * other regular shapes) have a 0/0 = NaN axial gradient, which would otherwise
	 * make the whole axis be pruned; and trees whose disks all share the root's
	 * centre (e.g. a rectangle) have no furthest node, which would otherwise throw
	 * a NullPointerException.
	 */
	private static List<PEdge> prunedMedialSegments(MedialAxis m, double axialThreshold, double distanceThreshold, double areaThreshold) {
		final MedialDisk root = m.getRoot();
		if (root == null) {
			return List.of();
		}

		// Gather the statistics used to map the thresholds, ignoring NaN gradients.
		double minAxial = Double.POSITIVE_INFINITY;
		double maxAxial = Double.NEGATIVE_INFINITY;
		double maxDistance = 0;
		final java.util.ArrayDeque<MedialDisk> stack = new java.util.ArrayDeque<>();
		stack.add(root);
		while (!stack.isEmpty()) {
			final MedialDisk d = stack.pop();
			for (MedialDisk c : d.children) {
				if (Double.isFinite(c.axialGradient)) {
					minAxial = Math.min(minAxial, c.axialGradient);
					maxAxial = Math.max(maxAxial, c.axialGradient);
				}
				maxDistance = Math.max(maxDistance, c.distance);
				stack.add(c);
			}
		}
		if (minAxial > maxAxial) { // no finite gradients
			minAxial = 0;
			maxAxial = 0;
		}

		double a = Math.min(1, Math.max(0, axialThreshold));
		a = a * a * a; // make 0...1 more linear
		final double mappedAxial = minAxial + (maxAxial - minAxial) * a;

		final double mappedDistance = maxDistance * (1 - Math.min(1, Math.max(0, distanceThreshold)));

		m.calcFeatureArea();
		double ar = Math.min(1, Math.max(0, areaThreshold));
		ar = ar * ar * ar; // make 0...1 more linear
		final double mappedArea = ar * root.featureArea;

		final List<PEdge> out = new ArrayList<>();
		stack.add(root);
		while (!stack.isEmpty()) {
			final MedialDisk live = stack.pop();
			for (MedialDisk child : live.children) {
				// a NaN gradient (zero-length edge) never prunes on its own
				final boolean axialOk = !(child.axialGradient < mappedAxial);
				if (axialOk && child.distance <= mappedDistance && child.featureArea >= mappedArea) {
					stack.add(child);
					final var head = live.position;
					final var tail = child.position;
					if (!head.equals2D(tail)) {
						out.add(new PEdge(head.x, head.y, tail.x, tail.y));
					}
				}
			}
		}
		return out;
	}

	/**
	 * Computes the chordal axis of a shape, which provides a characterization of
	 * the skeleton of a shape.
	 * <p>
	 * In its primitive form, the chordal axis is constructed by joining the
	 * midpoints of the chords and the centroids of junction and terminal triangles
	 * of the delaunay triangulation of a shape.
	 * <p>
	 * It can be considered a more useful alternative to the medial axis for
	 * obtaining skeletons of discrete shapes.
	 * 
	 * @param shape polygonal shape
	 * @return a GROUP PShape, where each group is a single maximum-length line
	 *         segment (possibly >2 vertices)
	 * @since 1.3.0
	 */
	public static PShape chordalAxis(PShape shape) {
		/*-
		 * See 'Rectification of the Chordal Axis Transform and a New Criterion for
		 * Shape Decomposition' for CAT extension.
		 * See 'Morphological Analysis of Shapes' for CAT pruning techniques.
		 * See 'Shape Matching By Part Alignment Using Extended Chordal Axis Transform'.
		 */
		final IIncrementalTin triangulation = PGS_Triangulation.delaunayTriangulationMesh(shape);
		final SimpleGraph<SimpleTriangle, DefaultEdge> graph = PGS_Triangulation.toDualGraph(triangulation);

		final List<PEdge> edges = new ArrayList<>(graph.vertexSet().size());

		for (SimpleTriangle t : graph.vertexSet()) {
			/*
			 * For each triangle, determine how many edges it has in common with the shape
			 * boundary, and use this number [1,2,3] to classify it. Below, triangles are
			 * classified based on the number of neighbor triangles.
			 */
			switch (graph.outDegreeOf(t)) {
				case 1 : // Terminal triangle (2 edges in perimeter)
					final IQuadEdge interiorEdge; // one edge is interior
					if (t.getEdgeA().isConstraintRegionBorder()) {
						if (t.getEdgeB().isConstraintRegionBorder()) {
							interiorEdge = t.getEdgeC();
						} else {
							interiorEdge = t.getEdgeB();
						}
					} else {
						interiorEdge = t.getEdgeA();
					}
					PVector centroid = centroid(t);
					edges.add(new PEdge(centroid.x, centroid.y, midpoint(interiorEdge).x, midpoint(interiorEdge).y));
					break;
				case 2 : // Sleeve triangle (one edge in perimeter)
					final IQuadEdge interiorEdgeA; // 2 edges are interior
					final IQuadEdge interiorEdgeB;
					if (t.getEdgeA().isConstraintRegionBorder()) {
						interiorEdgeA = t.getEdgeB();
						interiorEdgeB = t.getEdgeC();
					} else if (t.getEdgeB().isConstraintRegionBorder()) {
						interiorEdgeA = t.getEdgeA();
						interiorEdgeB = t.getEdgeC();
					} else {
						interiorEdgeA = t.getEdgeA();
						interiorEdgeB = t.getEdgeB();
					}
					PVector midpoint1 = midpoint(interiorEdgeA);
					PVector midpoint2 = midpoint(interiorEdgeB);
					edges.add(new PEdge(midpoint1.x, midpoint1.y, midpoint2.x, midpoint2.y));
					break;
				case 3 : // Junction triangle (no edge in perimeter)
					/*
					 * Connect the midpoints of the two shortest sides to the midpoint of the
					 * longest side.
					 */
					double maxLength = t.getEdgeA().getLength();
					IQuadEdge longest = t.getEdgeA();
					IQuadEdge shortA = t.getEdgeB(), shortB = t.getEdgeC();
					if (t.getEdgeB().getLength() > maxLength) {
						maxLength = t.getEdgeB().getLength();
						shortA = t.getEdgeA();
						shortB = t.getEdgeC();
						longest = t.getEdgeB();
					}
					if (t.getEdgeC().getLength() > maxLength) {
						shortA = t.getEdgeA();
						shortB = t.getEdgeB();
						longest = t.getEdgeC();
					}
					final PVector midpointL = midpoint(longest);
					final PVector midpointA = midpoint(shortA);
					final PVector midpointB = midpoint(shortB);
					edges.add(new PEdge(midpointA.x, midpointA.y, midpointL.x, midpointL.y)); // A<->L
					edges.add(new PEdge(midpointB.x, midpointB.y, midpointL.x, midpointL.y)); // B<->L
					break;
				default :
					break;
			}
		}

		return PGS_SegmentSet.dissolve(edges);
	}

	/**
	 * Computes the straight skeleton for a shape.
	 * <p>
	 * A straight skeleton is a skeletal structure similar to the medial axis,
	 * consisting of straight-line segments only. Roughly, it is the geometric graph
	 * whose edges are the traces of vertices of shrinking mitered offset curves of
	 * the polygon.
	 * <p>
	 * For a single polygon, this method returns a GROUP PShape containing three
	 * children:
	 * <ul>
	 * <li>Child 0: GROUP PShape consisting of skeleton faces.</li>
	 * <li>Child 1: LINES PShape representing branches, which are lines connecting
	 * the skeleton to the polygon's edge.</li>
	 * <li>Child 2: LINES PShape composed of bones, depicting the pure straight
	 * skeleton of the polygon.</li>
	 * </ul>
	 * <p>
	 * For multi-polygons, the method returns a master GROUP PShape. This master
	 * shape includes multiple skeleton GROUP shapes, each corresponding to a single
	 * polygon and structured as described above.
	 * 
	 * @param shape a single polygon (that can contain holes), or a multi polygon
	 *              (whose polygons can contain holes)
	 * 
	 * @return PShape based on the input polygon structure, either as a single or
	 *         multi-polygon skeleton representation.
	 */
	@SuppressWarnings("unchecked")
	public static PShape straightSkeleton(PShape shape) {
		final Geometry g = fromPShape(shape);
		var skeletons = GeometryExtracter.extract(g, Geometry.TYPENAME_POLYGON).parallelStream().map(p -> straightSkeleton((Polygon) p)).toList();
		return PGS_Conversion.flatten(skeletons);
	}

	private static PShape straightSkeleton(Polygon polygon) {
		Skeleton skeleton = null;
		try {
			skeleton = Grassfire.computeSkeleton(polygon);
		} catch (Exception e) {
			e.printStackTrace();
			return null; // filtered by caller flatten()
		}

		final PShape out = new PShape(PConstants.GROUP);
		var faces = skeleton.asPolygonFaces();
		var branches = PGS.prepareLinesPShape(ColorUtils.composeColor(40, 235, 180), null, null);
		var bones = PGS.prepareLinesPShape(null, null, null);

		skeleton.segments().forEach(segment -> {
			if (segment.info1() != null || segment.info2() != null) {
				branches.vertex((float) segment.p1().x, (float) segment.p1().y);
				branches.vertex((float) segment.p2().x, (float) segment.p2().y);
			} else {
				bones.vertex((float) segment.p1().x, (float) segment.p1().y);
				bones.vertex((float) segment.p2().x, (float) segment.p2().y);
			}
		});
		branches.endShape();
		bones.endShape();

		var facesShape = toPShape(faces);
		facesShape = PGS_Conversion.setAllStrokeColor(facesShape, Colors.PINK, 1);
		out.addChild(facesShape);
		out.addChild(branches);
		out.addChild(bones);

		return out;
	}

	/**
	 * Generates a topographic-like isoline contour map from the shape's vertices
	 * and a given "high point". Isolines represent the "elevation", or euclidean
	 * distance, between a location in the shape and the "high point".
	 * <p>
	 * Assigns each vertex a number equal to the distance between it and
	 * <code>highPoint</code>.
	 *
	 * @param shape           the bounds in which to draw isolines
	 * @param highPoint       position of "high" point within the shape
	 * @param intervalSpacing distance between successive isolines
	 * @return PShape containing isolines linework
	 */
	public static PShape isolines(PShape shape, PVector highPoint, double intervalSpacing) {
		/*
		 * Also See:
		 * https://github.com/hageldave/JPlotter/blob/master/jplotter/src/main/java/
		 * hageldave/jplotter/misc/Contours.java
		 * https://blog.bruce-hill.com/meandering-triangles
		 * http://indiemaps.com/blog/2008/06/isolining-package-for-actionscript-3/
		 */

		Geometry g = fromPShape(shape);
		if (g.getCoordinates().length > 2000) {
			g = DouglasPeuckerSimplifier.simplify(g, 1);
		}
		final int buffer = (int) Math.max(10, Math.ceil(intervalSpacing));
		YStripesPointInAreaLocator cache = new YStripesPointInAreaLocator(g.buffer(buffer));

		Coordinate[] e = g.getEnvelope().getCoordinates(); // envelope/bounding box of shape
		List<PVector> randomPoints = generateGrid(e[0].x - buffer, e[0].y - buffer, e[3].x + buffer, e[1].y + buffer, intervalSpacing / 3, intervalSpacing / 3);

		final List<Vertex> tinVertices = new ArrayList<>(randomPoints.size());
		double maxDist = 0;

		for (PVector v : randomPoints) {
			/*
			 * Major bottleneck of method is isoline computation so reduce points to only
			 * those needed.
			 */
			if (cache.locate(PGS.coordFromPVector(v)) != Location.EXTERIOR) {
				double d = Math.sqrt(PGS.distanceSq(highPoint, v));
				maxDist = Math.max(d, maxDist);
				tinVertices.add(new Vertex(v.x, v.y, d));
			}
		}

		final IncrementalTin tin = new IncrementalTin(intervalSpacing / 2);
		tin.add(tinVertices, null); // insert point set; points are triangulated upon insertion

		double[] intervals = generateDoubleSequence(0, maxDist, intervalSpacing);

		/*
		 * "A null valuator tells the builder to just use the z values from the vertices
		 * rather than applying any adjustments to their values."
		 */
		final ContourBuilderForTin builder = new ContourBuilderForTin(tin, null, intervals, false);

		List<Contour> contours = builder.getContours();

		var contourGeom = GEOM_FACTORY.createMultiLineString(contours.stream().map(c -> contourToLineString(c)).toArray(LineString[]::new));

		PShape out = toPShape(DouglasPeuckerSimplifier.simplify(contourGeom, 0.25).intersection(g));
		PGS_Conversion.disableAllFill(out);
		PGS_Conversion.setAllStrokeColor(out, Colors.PINK, 4, PConstants.SQUARE);

		return out;
	}

	/**
	 * Generates a topographic-like isoline contour map from the given points. This
	 * method uses the Z value of each PVector point as the "elevation" of that
	 * location in the map, and uses a specified number of contour intervals.
	 * 
	 * The function finds the minimum and maximum Z values in the given points,
	 * divides the Z range into the specified number of intervals, and generates
	 * isolines or contour curves at corresponding heights. Smoothing can be applied
	 * to the isolines for better visual results.
	 *
	 * @param points    Collection of PVectors representing sample locations. The
	 *                  <code>z</code> coordinate of each PVector defines the
	 *                  elevation at that point.
	 * @param intervals The number of contour levels to generate. Levels are equally
	 *                  spaced starting at (and including) the minimum Z value, but
	 *                  excluding the maximum. The level at the minimum itself is
	 *                  usually degenerate, so there is generally one fewer visible
	 *                  level than this. Must be greater than zero.
	 * @param smoothing The amount of smoothing to apply to the generated isolines.
	 *                  The smoothing algorithm and valid range depend on
	 *                  implementation.
	 * @return A Map where the keys are <code>PShape</code> objects representing the
	 *         isolines, and the values are <code>Float</code> numbers giving the Z
	 *         value (height) for each isoline.
	 *
	 * @since 2.1
	 * 
	 * @see #isolines(Collection, double, double, double, int)
	 */
	public static Map<PShape, Float> isolines(Collection<PVector> points, int intervals, int smoothing) {
		double minZ = Double.MAX_VALUE;
		double maxZ = Double.MIN_VALUE;

		for (PVector point : points) {
			if (point.z < minZ) {
				minZ = point.z;
			}
			if (point.z > maxZ) {
				maxZ = point.z;
			}
		}

		// Step 2: Compute interval spacing
		double diff = maxZ - minZ;
		double intervalSpacing = diff / intervals;
		return isolines(points, intervalSpacing, minZ, maxZ, smoothing);
	}

	/**
	 * Generates a topographic-like isoline contour map from the given points. This
	 * method uses the Z value of each PVector point as the "elevation" of that
	 * location in the map.
	 *
	 * @param points               List of PVectors: the z coordinate for each
	 *                             PVector defines the contour height at that
	 *                             location
	 * @param intervalValueSpacing contour height distance represented by successive
	 *                             isolines (e.g. a value of 1 will generate
	 *                             isolines at each 1 unit of height)
	 * @param isolineMin           minimum value represented by isolines
	 * @param isolineMax           upper limit of values represented by isolines
	 *                             (exclusive; no isoline is generated at this value
	 *                             itself)
	 * @return a map of {isoline -> height of the isoline}
	 */
	public static Map<PShape, Float> isolines(Collection<PVector> points, double intervalValueSpacing, double isolineMin, double isolineMax) {
		return isolines(points, intervalValueSpacing, isolineMin, isolineMax, 0);
	}

	/**
	 * Generates a topographic-like isoline contour map from the given points. This
	 * method uses the Z value of each PVector point as the "elevation" of that
	 * location in the map.
	 *
	 * @param points               List of PVectors: the z coordinate for each
	 *                             PVector defines the contour height at that
	 *                             location
	 * @param intervalValueSpacing contour height distance represented by successive
	 *                             isolines (e.g. a value of 1 will generate
	 *                             isolines at each 1 unit of height)
	 * @param isolineMin           minimum value represented by isolines
	 * @param isolineMax           upper limit of values represented by isolines
	 *                             (exclusive; no isoline is generated at this value
	 *                             itself)
	 * @param smoothing            Number of contour smoothing passes to perform.
	 *                             The best choice for this value depends on the
	 *                             requirements of the application. Values in the
	 *                             range 5 to 40 are good candidates for
	 *                             investigation.
	 * @return a map of {isoline (path) -> height of the isoline}
	 */
	public static Map<PShape, Float> isolines(Collection<PVector> points, double intervalValueSpacing, double isolineMin, double isolineMax, int smoothing) {
		final IncrementalTin tin = new IncrementalTin(intervalValueSpacing / 10);

		var vertices = points.stream().map(p -> new Vertex(p.x, p.y, p.z)).collect(Collectors.toList());
		HilbertSort hs = new HilbertSort();
		hs.sort(vertices); // prevent degenerate insertion
		tin.add(vertices, null);

		double[] intervals = generateDoubleSequence(isolineMin, isolineMax, intervalValueSpacing);

		SmoothingFilter filter = null;
		if (smoothing > 0) {
			filter = new SmoothingFilter(tin, smoothing);
		}
		final ContourBuilderForTin builder = new ContourBuilderForTin(tin, filter, intervals, false);
		List<Contour> contours = builder.getContours();

		Map<PShape, Float> isolines = new HashMap<>(contours.size());

		for (Contour contourLine : contours) {
			final double[] coords = contourLine.getXY(); // [x1, y1, x2, y2, ...]
			final PShape isoline = new PShape();
			isoline.setFamily(PShape.PATH);
			isoline.setStroke(true);
			isoline.setStrokeWeight(2);
			isoline.setStroke(Colors.PINK);

			PVector last = new PVector(Float.NaN, Float.NaN);
			isoline.beginShape(PConstants.PATH);
			for (int i = 0; i < coords.length; i += 2) {
				float vx = (float) coords[i];
				float vy = (float) coords[i + 1];
				PVector curr = new PVector(vx, vy);
				if (!last.equals(curr)) {
					isoline.vertex(vx, vy);
					last.set(curr);
				}
			}
			isoline.endShape();

			if (isoline.getVertexCount() > 1) {
				// skip pointal "contours"
				isolines.put(isoline, (float) contourLine.getZ());
			}
		}

		return isolines;
	}

	/**
	 * Extracts contour lines (isolines) from a user-defined 2D “height map” over a
	 * rectangular region.
	 * <p>
	 * You provide a function {@code f(x,y)} that returns a numeric value for every
	 * point. This method samples that function on a regular grid over
	 * {@code bounds}, then traces contour lines that connect points with the same
	 * value (like elevation contours on a map) using the Marching Squares
	 * algorithm.
	 * <p>
	 * This is a very versatile way to turn simple math functions into computational
	 * patterns—ripples, bands, interference fields, cellular textures, etc.—without
	 * manually constructing geometry. The contour value range is determined
	 * automatically from the sampled minimum/maximum values.
	 *
	 * @param bounds          Sampling bounds as {@code [xmin, ymin, xmax, ymax]}.
	 * @param sampleSpacing   Grid spacing in coordinate units (smaller yields finer
	 *                        detail but is slower). 5 is sufficient for very high
	 *                        quality.
	 * @param contourInterval The value step between successive contour lines.
	 * @param valueFunction   Function that returns the value at {@code (x,y)}.
	 * @return A GROUP PShape whose children are the isolines (PATH shapes, open or
	 *         closed), or the lone isoline PATH itself if only one is produced.
	 *         Isolines are styled with a pink stroke of weight 4. Contour values
	 *         are not attached to the output.
	 * @since 2.2
	 */
	public static PShape isolinesFromFunction(double[] bounds, double sampleSpacing, double contourInterval, DoubleBinaryOperator valueFunction) {
		return isolinesFromFunction(bounds, sampleSpacing, contourInterval, valueFunction, Double.NaN, Double.NaN);
	}

	/**
	 * Extracts contour lines (isolines) from a user-defined 2D “height map” over a
	 * rectangular region, within a specified value range.
	 * <p>
	 * You provide a function {@code f(x,y)} that returns a numeric value for every
	 * point. This method samples that function on a regular grid over
	 * {@code bounds}, then traces contour lines that connect points with the same
	 * value (like elevation contours on a map) using the Marching Squares
	 * algorithm.
	 * <p>
	 * This is a very versatile way to turn simple math functions into computational
	 * patterns. Only contour lines with values in {@code [isolineMin, isolineMax]}
	 * are produced.
	 *
	 * @param bounds          Sampling bounds as {@code [xmin, ymin, xmax, ymax]}.
	 * @param sampleSpacing   Grid spacing in coordinate units (smaller yields finer
	 *                        detail but is slower). 5 is sufficient for very high
	 *                        quality.
	 * @param contourInterval The value step between successive contour lines.
	 * @param valueFunction   Function that returns the value at {@code (x,y)}.
	 * @param isolineMin      Minimum contour value (inclusive).
	 * @param isolineMax      Maximum contour value (inclusive).
	 * @return A GROUP PShape whose children are the isolines (PATH shapes, open or
	 *         closed), or the lone isoline PATH itself if only one is produced.
	 *         Isolines are styled with a pink stroke of weight 4. Contour values
	 *         are not attached to the output.
	 * @since 2.2
	 */
	public static PShape isolinesFromFunction(double[] bounds, double sampleSpacing, double contourInterval, DoubleBinaryOperator valueFunction,
			double isolineMin, double isolineMax) {
		return styleIsolines(MarchingSquares.isolines(bounds, sampleSpacing, contourInterval, isolineMin, isolineMax, valueFunction).keySet());
	}

	/**
	 * Extracts the <em>zero</em> contour (the 0-level set) from a user-defined 2D
	 * “height map” over a rectangular region.
	 * <p>
	 * You provide a function {@code f(x,y)} that returns a numeric value for every
	 * point. This method samples that function on a regular grid over
	 * {@code bounds}, then traces the isoline where {@code f(x,y) = 0} using the
	 * Marching Squares algorithm.
	 * <p>
	 * The resulting contour follows the boundary between positive and negative
	 * values of {@code f} (i.e., where the function crosses zero). This is useful
	 * for extracting implicit curves such as circles, signed-distance fields, and
	 * other zero-crossing patterns.
	 *
	 * @param bounds        Sampling bounds as {@code [xmin, ymin, xmax, ymax]}.
	 * @param sampleSpacing Grid spacing in coordinate units (smaller yields finer
	 *                      detail but is slower). 5 is sufficient for very high
	 *                      quality.
	 * @param valueFunction Function that returns the value at {@code (x,y)}.
	 * @return A {@link PShape} containing all extracted zero-value isoline
	 *         polylines within {@code bounds}.
	 * @since 2.2
	 */
	public static PShape isolineZeroFromFunction(double[] bounds, double sampleSpacing, DoubleBinaryOperator valueFunction) {
		return styleIsolines(MarchingSquares.isolineZero(bounds, sampleSpacing, valueFunction).keySet());
	}

	private static PShape styleIsolines(Collection<PShape> isolines) {
		var out = PGS_Conversion.flatten(isolines);
		PGS_Conversion.setAllStrokeColor(out, Colors.PINK, 8, PConstants.SQUARE);

		return out;
	}

	/**
	 * Generates a Chladni figure (also known as a cymatic pattern) representing the
	 * nodal lines of a vibrating square plate.
	 * <p>
	 * The pattern is produced by the interference of two standing waves of
	 * different spatial frequencies. The resulting curves correspond to locations
	 * of zero displacement, where particles would accumulate on a vibrating plate.
	 * <p>
	 * Higher mode values generally produce finer, more intricate patterns.
	 * Non-integer modes are supported for additional geometric variation. Swapping
	 * {@code n} and {@code m} produces the same pattern.
	 *
	 * @param size width and height of the pattern
	 * @param n    first wave mode
	 * @param m    second wave mode
	 * @return a PShape containing the nodal curves
	 * @since 2.3
	 */
	public static PShape chladni(double size, double n, double m) {
		final double samples = Math.max(128, 16 * Math.max(Math.abs(n), Math.abs(m)));
		return chladni(size, n, m, size / samples);
	}

	/**
	 * Generates a Chladni figure using the specified spatial sampling interval.
	 *
	 * @param size          width and height of the pattern
	 * @param n             first wave mode
	 * @param m             second wave mode
	 * @param sampleSpacing maximum distance between samples (reduced slightly where
	 *                      needed to fit the size exactly); smaller values yield
	 *                      more accurate contours
	 * @since 2.3
	 * @return a PShape containing the nodal curves
	 */
	public static PShape chladni(double size, double n, double m, double sampleSpacing) {
		return chladni(size, n, m, -1, 0, 0, sampleSpacing);
	}

	/**
	 * Generates a generalised Chladni figure by combining two standing wave modes
	 * with configurable relative amplitude and phase offsets.
	 * <p>
	 * The displacement field is defined by:
	 * 
	 * <pre>
	 * f(x,y) = cos(nx + pN) cos(my + pM)
	 *        + a cos(mx + pM) cos(ny + pN)
	 * </pre>
	 * 
	 * where coordinates are centred and normalised relative to the plate size. The
	 * zero-level contours of this field form the resulting pattern.
	 * <p>
	 * An amplitude of -1 produces the conventional antisymmetric Chladni pattern; 1
	 * produces a symmetric combination; 0 produces a rectangular standing-wave
	 * grid. Phase offsets of PI/2 select sine rather than cosine basis functions,
	 * up to sign.
	 *
	 * @param size          width and height of the pattern
	 * @param n             first wave mode
	 * @param m             second wave mode
	 * @param amplitude     relative amplitude of the second wave
	 * @param phaseN        phase offset of the first mode, in radians
	 * @param phaseM        phase offset of the second mode, in radians
	 * @param sampleSpacing maximum distance between adjacent samples (reduced
	 *                      slightly where needed to fit the size exactly)
	 * @return a PShape containing the nodal curves
	 * @since 2.3
	 */
	public static PShape chladni(double size, double n, double m, double amplitude, double phaseN, double phaseM, double sampleSpacing) {
		if (!(size > 0) || !(sampleSpacing > 0) || !Double.isFinite(size) || !Double.isFinite(sampleSpacing)) {
			throw new IllegalArgumentException("Size and sample spacing must be finite and positive.");
		}

		if (!Double.isFinite(n) || !Double.isFinite(m) || !Double.isFinite(amplitude) || !Double.isFinite(phaseN) || !Double.isFinite(phaseM)) {
			throw new IllegalArgumentException("Wave parameters must be finite.");
		}

		if (n == m && phaseN == phaseM && amplitude == -1) {
			return new PShape();
//	        throw new IllegalArgumentException("Identical opposing wave modes produce a zero field.");
		}

		final double kN = n * Math.PI / size;
		final double kM = m * Math.PI / size;
		final double h = size * 0.5;

		// round up, so that samples span the plate exactly
		final int samples = Math.addExact((int) Math.ceil(size / sampleSpacing), 1);
		final float[] z = new float[Math.multiplyExact(samples, samples)];

		// the field is separable, so cosines are needed per row/column, not per sample
		final double[] cosN = new double[samples];
		final double[] cosM = new double[samples];
		final double spacing = size / (samples - 1);
		for (int i = 0; i < samples; i++) {
			final double p = i * spacing - h;
			cosN[i] = FastMath.cos(kN * p + phaseN);
			cosM[i] = FastMath.cos(kM * p + phaseM);
		}

		for (int iy = 0; iy < samples; iy++) {
			final double ny = cosN[iy];
			final double my = cosM[iy];
			final int row = iy * samples;
			for (int ix = 0; ix < samples; ix++) {
				z[row + ix] = (float) (cosN[ix] * my + amplitude * cosM[ix] * ny);
			}
		}

		return styleIsolines(MarchingSquares.isolineZero(z, samples, samples, new double[] { 0, 0, size, size }).keySet());
	}

	/**
	 * Generates interior contour lines (isolines) that radiate from a shape
	 * “center”.
	 * <p>
	 * The result resembles offset curves (inward parallels), but the underlying
	 * metric is not a pure boundary offset. Instead, contours are derived from a
	 * distance-like field that balances distance to the boundary with distance to
	 * an interior pole (chosen automatically), producing characteristic
	 * rings/levels emanating from the shape’s interior.
	 *
	 * @param shape   A polygonal {@link PShape} to generate contours for.
	 * @param spacing The contour interval between successive lines.
	 * @return A {@code GROUP} {@link PShape} whose children form the contour set
	 *         inside {@code shape}.
	 * @since 1.3.0
	 * @see #distanceField(PShape, double, PVector)
	 */
	public static PShape distanceField(PShape shape, double spacing) {
		PVector mic = new PVector();
		PGS_Optimisation.maximumInscribedCircle(shape, 1, mic);
		return distanceField(shape, spacing, mic);
	}

	/**
	 * Generates interior contour lines (isolines) that radiate from a specified
	 * pole point within a polygon.
	 * <p>
	 * The result is similar in spirit to inward offset curves, but governed by a
	 * distance-like field that blends proximity to the boundary with proximity to
	 * the given {@code pole}. This tends to produce characteristic “rings”/levels
	 * centred on {@code pole}, clipped to the shape interior.
	 *
	 * @param shape   A polygonal {@link PShape} to generate contours for.
	 * @param spacing The contour interval between successive lines.
	 * @param pole    The point that the contours are oriented around (need not lie
	 *                inside {@code shape}).
	 * @return A {@code GROUP} {@link PShape} whose children form the contour set
	 *         inside {@code shape}.
	 * @since 2.2
	 */
	public static PShape distanceField(PShape shape, double spacing, PVector pole) {
		final Geometry g = fromPShape(shape);
		final var svi = new SegmentVoronoiIndex((Polygon) g, Math.max(spacing / 5.0, 4));

		DoubleBinaryOperator fn = (x, y) -> {
			Coordinate c = new Coordinate(x, y);
			double dGeo = svi.distanceToNearestSegment(c);
			double dPoint = Math.sqrt((x - pole.x) * (x - pole.x) + (y - pole.y) * (y - pole.y));
			return dGeo - dPoint; // no abs() as abs produces cusp where dGeo==dPoint
		};

		var env = g.getEnvelopeInternal();
		env.expandBy(1);
		double[] bounds = { env.getMinX(), env.getMinY(), env.getMaxX(), env.getMaxY() };

		double sampleSpacing = Math.max(spacing / 10.0, 4); // heuristic
		var contourMap = isolinesFromFunction(bounds, sampleSpacing, spacing, fn);

		/*
		 * Experienced 'Overlay input is mixed-dimension' issue when intersecting
		 * geometry collection of isolines with g - so force to MultiLineString.
		 */

		var contours = PGS_Conversion.getChildren(contourMap).stream().map(c -> {
			var cg = fromPShape(c);
			return cg.getGeometryType().equals(Geometry.TYPENAME_POLYGON) ? cg.getBoundary() : cg;
		}).toArray(LineString[]::new);

		var contourStrings = PGS.GEOM_FACTORY.createMultiLineString(contours);
		var out = toPShape(OverlayNG.overlay(contourStrings, g, OverlayNG.INTERSECTION));

		PGS_Conversion.setAllStrokeColor(out, Colors.PINK, 4, PConstants.SQUARE);

		return out;
	}

	/**
	 * Generates “flow” contours that fill the interior of a shape with bendy,
	 * nested lines which follow the structural flow of the shape, connecting across
	 * its narrow parts (rather than being cut off by them).
	 * <p>
	 * The contours are level sets of the distance to the shape's (pruned, smoothed)
	 * medial axis — each line is equivalent to the outline of the union of
	 * equal-radius discs centred along the skeleton. Since the underlying field is
	 * a single distance function, contours emanating from different skeleton
	 * branches merge seamlessly at forks and junctions, and never overlap one
	 * another.
	 *
	 * @param shape     A polygonal shape (can contain holes).
	 * @param spacing   Distance between adjacent contour lines (i.e. line density).
	 *                  Should be ≥1.
	 * @param curviness A normalised value in [0...1] controlling how strongly the
	 *                  lines bow/bend as they cross the shape.
	 * @param angle     The orientation of the contour lines relative to the flow
	 *                  direction, in radians. 0 produces lines running parallel
	 *                  with the flow (concentric bands around the skeleton);
	 *                  {@code PI/2} produces lines running across the flow.
	 * @param flowAngle The direction the flow sweeps from, in radians. The sweep
	 *                  origin (“bullseye”) is placed on a circle just outside the
	 *                  shape's envelope at this angle (0 = due east/+x,
	 *                  {@code PI/2} = due south/+y in Processing's y-down
	 *                  coordinates), and the wavefront travels over the shape from
	 *                  there.
	 * @return A GROUP PShape whose children are the contour lines, clipped to the
	 *         shape interior.
	 * @since 2.3
	 * @see #distanceField(PShape, double)
	 * @see #offsetCurvesInward(PShape, OffsetStyle, double)
	 */
	public static PShape flowContours(PShape shape, double spacing, double curviness, double angle, double flowAngle) {
		final double s = Math.max(1, spacing);
		final Geometry g = fromPShape(shape);

		final List<Geometry> contours = FlowContours.flowContours(g, () -> {
			PShape skeleton = medialAxis(shape, 0, 0, 0);
			skeleton = PGS_Morphology.simplify(skeleton, s * 0.1);
			return fromPShape(skeleton);
		}, s, curviness, angle, flowAngle);

		final PShape out = toPShape(contours);

		PGS_Conversion.disableAllFill(out);
		PGS_Conversion.setAllStrokeColor(out, Colors.PINK, 3, PConstants.ROUND);

		return out;
	}

	/**
	 * Generates vector contour lines representing a "contrast field" of a shape
	 * with respect to a given reference point.
	 * <p>
	 * For each interior point of the shape, this field is defined as the absolute
	 * difference between (a) its shortest Euclidean distance to the shape's
	 * boundary, and (b) its distance to a specified reference point. Contour lines
	 * (isolines) are drawn at regular value intervals, connecting points where this
	 * difference is equal. This effectively visualises "ridges" and balance zones
	 * between the reference point and the shape boundary.
	 *
	 * @param shape     A polygonal shape for which to calculate the distance field
	 *                  contours.
	 * @param intervals The number of successive contour lines.
	 * @param reference The reference point used for distance comparison.
	 * @return A GROUP PShape where each child is a closed contour line or a contour
	 *         segment, together forming the contrast field visualisation as a
	 *         vector contour map.
	 * @since 2.1
	 */
	public static PShape contrastField(PShape shape, int intervals, PVector reference) {
		final double[] b = new double[4];
		PGS_Hull.boundingBox(shape, b); // write to bounding box
		final var g = fromPShape(shape);
		final var pointLocator = new YStripesPointInAreaLocator(g.buffer(10));
		final IndexedFacetDistance distIndex = new IndexedFacetDistance(g);
		double adjustedArea = g.getArea() / PGS_ShapePredicates.density(shape);

		var points = PGS_PointSet.poissonN(b[0], b[1], b[2], b[3], (int) Math.max(100, adjustedArea / 100), 1337);
		List<PVector> fieldPoints = points.parallelStream().map(p -> {
			var point = PGS.pointFromPVector(p);
			var c = point.getCoordinate();
			if (pointLocator.locate(c) == Location.EXTERIOR) {
				return null;
			}
			var dist = voidDistance(distIndex.distance(point), p, reference);
			return new PVector((float) c.x, (float) c.y, dist);
		}).filter(Objects::nonNull).toList();

		var isolines = isolines(fieldPoints, Math.max(1, intervals), 11);
		var lines = PGS_Conversion.flatten(isolines.keySet());

		PShape contours = PGS_ShapeBoolean.intersect(shape, lines);
		contours = PGS_Conversion.disableAllFill(contours); // since some shapes may be polygons
		PGS_Conversion.setAllStrokeColor(contours, Colors.PINK, 4, PConstants.SQUARE);

		return contours;
	}

	/**
	 * Generates a tree structure representing the shortest paths from a given start
	 * point to all other vertices in the provided mesh. The paths are computed
	 * using the existing connectivity of the mesh edges, ensuring that the
	 * shortest-path tree respects the original mesh structure. The tree is
	 * constructed using a Breadth-First Search (BFS) algorithm.
	 * <p>
	 * The shortest-path tree represents the minimal set of mesh edges required to
	 * connect the start point to all other vertices in the mesh, following the
	 * mesh's inherent connectivity. This ensures that the paths are constrained by
	 * the mesh's topology rather than creating arbitrary connections between
	 * vertices.
	 * <p>
	 * If the provided start point does not exactly match a vertex in the mesh, the
	 * closest vertex in the mesh to the start point is used as the actual starting
	 * point for the shortest-path computation.
	 *
	 * @param mesh    A GROUP shape representing a mesh from which the graph is
	 *                constructed. The mesh defines the connectivity between
	 *                vertices via its edges.
	 * @param source  The starting point from which the shortest paths are
	 *                calculated. If this point does not exactly match a vertex in
	 *                the mesh, the closest vertex in the mesh will be used as the
	 *                starting point.
	 * @param flatten Determines the format of the output shortest-path tree.
	 *                <p>
	 *                If {@code true}, the method returns a flattened representation
	 *                of the shortest-path tree as a single set of edges. This
	 *                removes duplicate edges and combines all paths into a single
	 *                structure.
	 *                <p>
	 *                If {@code false}, the method returns a GROUP shape of
	 *                individual paths, where each path is a separate line from the
	 *                start point to each vertex in the mesh. This representation
	 *                retains the structure of the shortest-path tree as a
	 *                collection of distinct paths.
	 *                <p>
	 * @return A PShape object representing the tree of shortest paths from the
	 *         start point to all other vertices in the mesh. The paths are
	 *         constrained by the mesh's edge connectivity. If the mesh is
	 *         disconnected, vertices that cannot be reached from the start point
	 *         are omitted.
	 * @since 2.1
	 */
	public static PShape distanceTree(PShape mesh, PVector source, boolean flatten) {
		var g = PGS_Conversion.toGraph(mesh);
		ShortestPathAlgorithm<PVector, PEdge> spa = new BFSShortestPath<>(g);

		final PVector sourceActual = PGS_Optimisation.closestPoint(g.vertexSet(), source);
		var paths = spa.getPaths(sourceActual);

		// vertices in other components of a disconnected mesh have no path (null)
		var reachablePaths = g.vertexSet().stream().filter(v -> !v.equals(sourceActual)) // Exclude the source vertex
				.map(paths::getPath).filter(Objects::nonNull).toList();

		PShape out;
		if (flatten) {
			var edges = reachablePaths.stream().flatMap(p -> p.getEdgeList().stream()) // Flatten the edge lists into a single stream
					.collect(Collectors.toSet()); // Collect the edges into a Set to remove duplicates
			out = PGS_SegmentSet.toPShape(edges);
		} else {
			var pathLines = reachablePaths.stream() //
					.map(p -> PGS_Conversion.fromPVector(p.getVertexList())).toList();
			out = PGS_Conversion.flatten(pathLines);
			PGS_Conversion.setAllStrokeColor(out, ColorUtils.setAlpha(Colors.PINK, 50), 4);
		}

		return out;
	}

	/**
	 * Creates a network of branching veins that fills a shape, like the veins of a
	 * leaf, using the vertices of the shape as the roots.
	 * <p>
	 * Veins grow inwards from the shape's vertices (including those of any holes),
	 * thickening towards them. They grow around holes and concavities, never
	 * crossing the shape's boundary.
	 *
	 * @param shape   polygonal shape to fill
	 * @param spacing approximate spacing between veins
	 * @param seed    random seed
	 * @return a GROUP PShape having one path per vein, where veins are split at each
	 *         junction. The stroke weight of each vein depends on the number of tips
	 *         it leads to, starting from 1 at the tips.
	 * @throws IllegalArgumentException if spacing is not positive
	 * @since 2.3
	 * @see #venation(PShape, Collection, double, long)
	 */
	public static PShape venation(PShape shape, double spacing, long seed) {
		final List<PVector> roots = PGS.extractPolygons(fromPShape(shape)).stream().flatMap(p -> Arrays.stream(p.getCoordinates())).distinct()
				.map(PGS::toPVector).toList();
		return venation(shape, roots, spacing, seed);
	}

	/**
	 * Creates a network of branching veins that fills a shape, like the veins of a
	 * leaf.
	 * <p>
	 * Veins grow outwards from the roots, thickening towards them. They grow around
	 * holes and concavities, never crossing the shape's boundary.
	 *
	 * @param shape   polygonal shape to fill
	 * @param roots   points from which veins grow. Those outside the shape are moved
	 *                to the closest point on its boundary. Parts of the shape that
	 *                are disconnected from every root are left empty.
	 * @param spacing approximate spacing between veins
	 * @param seed    random seed
	 * @return a GROUP PShape having one path per vein, where veins are split at each
	 *         junction. The stroke weight of each vein depends on the number of tips
	 *         it leads to, starting from 1 at the tips.
	 * @throws IllegalArgumentException if spacing is not positive
	 * @since 2.3
	 * @see #venation(PShape, double, long)
	 */
	public static PShape venation(PShape shape, Collection<PVector> roots, double spacing, long seed) {
		if (!(spacing > 0)) {
			throw new IllegalArgumentException("spacing must be greater than 0.");
		}
		final Envelope e = fromPShape(shape).getEnvelopeInternal();
		final List<PVector> attractors = PGS_PointSet.poisson(e.getMinX(), e.getMinY(), e.getMaxX(), e.getMaxY(), spacing, seed);
		return venation(shape, attractors, roots, spacing / 4, spacing / 2);
	}

	/**
	 * Creates a network of branching veins that grow through a shape towards the
	 * given points (<i>attractors</i>).
	 * <p>
	 * Veins grow outwards from the roots, thickening towards them. They grow around
	 * holes and concavities, never crossing the shape's boundary. The density of
	 * the veins follows that of the attractors.
	 *
	 * @param shape        polygonal shape to grow within
	 * @param attractors   points that veins grow towards. Those outside the shape
	 *                     are ignored.
	 * @param roots        points from which veins grow. Those outside the shape are
	 *                     moved to the closest point on its boundary.
	 * @param stepSize     distance that veins grow by at each step. Smaller values
	 *                     give smoother veins, but take longer.
	 * @param killDistance how close a vein must come to an attractor for the
	 *                     attractor to stop having an effect. Larger values give
	 *                     sparser veins. Must be at least <code>stepSize</code>.
	 * @return a GROUP PShape having one path per vein, where veins are split at each
	 *         junction. The stroke weight of each vein depends on the number of tips
	 *         it leads to, starting from 1 at the tips.
	 * @throws IllegalArgumentException if stepSize is not positive, or is larger
	 *                                  than killDistance
	 * @since 2.3
	 * @see #venation(PShape, Collection, double, long)
	 */
	static PShape venation(PShape shape, Collection<PVector> attractors, Collection<PVector> roots, double stepSize, double killDistance) {
		final Geometry g = PGS.GEOM_FACTORY.buildGeometry(PGS.extractPolygons(fromPShape(shape))); // ignore any lines or points
		if (g.isEmpty()) {
			return new PShape(PConstants.GROUP);
		}
		final PreparedGeometry prepared = PreparedGeometryFactory.prepare(g);
		final List<Coordinate> attractorCoords = attractors.stream().map(PGS::coordFromPVector).filter(c -> prepared.covers(g.getFactory().createPoint(c)))
				.toList();
		final List<Coordinate> rootCoords = roots.stream().map(PGS::coordFromPVector).map(c -> DistanceOp.nearestPoints(g, g.getFactory().createPoint(c))[0])
				.toList();

		final List<Venation.Vein> veins = new Venation(g, stepSize, killDistance).grow(attractorCoords, rootCoords);
		return PGS_Conversion.fromChildren(veins.stream().map(vein -> {
			final PShape path = toPShape(vein.line());
			path.setStrokeWeight((float) Math.cbrt(vein.tips())); // Murray's law
			return path;
		}).toList());
	}

	/**
	 * Calculates the longest center line passing through a given shape (using
	 * default straightness weighting and smoothing parameters).
	 * <p>
	 * The center line is determined based on the medial axis of the shape; it
	 * endpoints are always leaf vertices of the medial axis, and the line will pass
	 * through the center coordinate of the shape's largest inscribed circle.
	 * 
	 * @param shape The non-GROUP PShape representing the input shape for which the
	 *              longest center line is to be calculated.
	 * @return A new PShape representing the smoothed longest center line of the
	 *         input shape.
	 * @see #centerLine(PShape, double, double)
	 * @since 1.4.0
	 */
	public static PShape centerLine(PShape shape) {
		return centerLine(shape, 0.7, 50);
	}

	/**
	 * Calculates the longest center line passing through a given shape. Note that
	 * shapes with sparse vertices will need densified beforehand.
	 * <p>
	 * The center line is determined based on the medial axis of the shape; it
	 * endpoints are always leaf vertices of the medial axis, and the line will pass
	 * through the center coordinate of the shape's largest inscribed circle.
	 * <p>
	 * The method can promote paths that are straighter, even if they are somewhat
	 * shorter than the longest possible line, by weighting them according to
	 * <code>straightnessWeighting</code>.
	 * <p>
	 * This method can be used to find the placement position for overlayed curved
	 * text label.
	 * 
	 * @param shape                 The non-GROUP PShape representing the input
	 *                              shape for which the longest center line is to be
	 *                              calculated.
	 * @param straightnessWeighting A value in [0...1] to determine how straighter
	 *                              paths should be weighted (preferred over the
	 *                              longest possible center line). 0 is no
	 *                              additional weighting - the longest path is
	 *                              chosen despite how concave it is - and 1 is
	 *                              maximum weighting. A good starting value to use
	 *                              is ~0.7.
	 * @param smoothing             Gaussian smoothing parameter. A good starting
	 *                              value to use is ~50.
	 * @return A new PShape representing the smoothed longest center line of the
	 *         input shape.
	 * @since 1.4.0
	 */
	public static PShape centerLine(PShape shape, double straightnessWeighting, double smoothing) {
		if (!Double.isFinite(straightnessWeighting) || straightnessWeighting < 0 || straightnessWeighting > 1) {
			throw new IllegalArgumentException("straightnessWeighting must be in [0, 1]");
		}

		MedialAxis m = new MedialAxis(fromPShape(shape));
		MedialDisk root = m.getRoot();

		/*
		 * Collect leaf disks for each independent root subtree. Supports an arbitrary
		 * number of root children.
		 */
		List<List<MedialDisk>> subTrees = new ArrayList<>();

		for (MedialDisk child : root.children) {
			List<MedialDisk> leaves;
			if (child.degree == 0) {
				leaves = List.of(child);
			} else {
				leaves = m.getDescendants(child).stream().filter(d -> d.degree == 0).toList();
			}
			if (!leaves.isEmpty()) {
				subTrees.add(leaves);
			}
		}

		if (subTrees.size() < 2) {
			throw new IllegalArgumentException("Medial axis has insufficient independent branches");
		}

		MedialDisk bestD1 = null;
		MedialDisk bestD2 = null;

		double bestScore = Double.NEGATIVE_INFINITY;

		/*
		 * Compare leaf pairs from distinct subtrees without constructing or storing
		 * Cartesian products.
		 */
		for (int i = 0; i < subTrees.size(); i++) {
			List<MedialDisk> treeA = subTrees.get(i);
			for (int j = i + 1; j < subTrees.size(); j++) {
				List<MedialDisk> treeB = subTrees.get(j);
				for (MedialDisk d1 : treeA) {
					for (MedialDisk d2 : treeB) {
						double length = d1.distance + d2.distance;

						if (length <= 0) {
							continue;
						}

						/*
						 * The score can never exceed length. Avoid further calculations for candidates
						 * which cannot beat the current best.
						 */
						if (length <= bestScore) {
							continue;
						}

						double score = length;

						if (straightnessWeighting > 0) {
							double chord = d1.position.distance(d2.position);
							double straightness = Math.min(1.0, chord / length);
							score *= FastMath.pow(straightness, 2.0 * straightnessWeighting);
						}
						if (score > bestScore) {
							bestScore = score;
							bestD1 = d1;
							bestD2 = d2;
						}
					}
				}
			}
		}

		if (bestD1 == null) {
			throw new IllegalStateException("No valid medial-axis path found");
		}

		List<micycle.medialAxis.MedialAxis.Edge> longestPath = new ArrayList<>();

		longestPath.addAll(m.getEdgesToRoot(bestD1));
		longestPath.addAll(m.getEdgesToRoot(bestD2));

		List<LineString> strings = longestPath.stream().map(e -> e.lineString).toList();

		MultiLineString stringsGeometry = GEOM_FACTORY.createMultiLineString(GeometryFactory.toLineStringArray(strings));

		PShape centerLine = toPShape(LineDissolver.dissolve(stringsGeometry));

		centerLine = PGS_Morphology.simplify(centerLine, 1);

		return PGS_Morphology.smoothGaussian(centerLine, smoothing);
	}

	/**
	 * Specifies the join style for offset curves.
	 */
	public enum OffsetStyle {

		MITER(BufferParameters.JOIN_MITRE), //
		BEVEL(BufferParameters.JOIN_BEVEL), //
		ROUND(BufferParameters.JOIN_ROUND), //
		;

		final int style;

		private OffsetStyle(int style) {
			this.style = style;
		}
	}

	/**
	 * Generates inward-facing offset curves from a shape. Curves are generated
	 * until they collapse.
	 * 
	 * @param shape   a path, polygon or multipolygon (GROUP) shape
	 * @param style   the type of curve join (BEVEL, MITER, or ROUND)
	 * @param spacing the distance between each curve, must be >=1
	 * @return a GROUP PShape where each child is a single curve or a group of
	 *         curves created at the same step
	 * @see {@link #offsetCurvesOutward(PShape, OffsetStyle, double, int)
	 *      offsetCurvesOutward()} for outward-facing curves.
	 */
	public static PShape offsetCurvesInward(PShape shape, OffsetStyle style, double spacing) {
		return offsetCurves(shape, style, spacing, 0, false);
	}

	/**
	 * Generates N inward-facing offset curves from a shape.
	 * 
	 * @param shape   a path, polygon or multipolygon (GROUP) shape
	 * @param style   the type of curve join (BEVEL, MITER, or ROUND)
	 * @param spacing the distance between each curve, must be >=1
	 * @param curves  the number of curves to generate (including the original shape
	 *                outline)
	 * @return a GROUP PShape where each child is a single curve or a group of
	 *         curves created at the same step
	 * @see {@link #offsetCurvesOutward(PShape, OffsetStyle, double, int)
	 *      offsetCurvesOutward()} for outward-facing curves.
	 */
	public static PShape offsetCurvesInward(PShape shape, OffsetStyle style, double spacing, int curves) {
		return offsetCurves(shape, style, spacing, curves, false);
	}

	/**
	 * Generates N outward-facing offset curves from a shape.
	 *
	 * @param shape   a path, polygon or multipolygon (GROUP) shape
	 * @param style   the type of curve join (BEVEL, MITER, or ROUND)
	 * @param spacing the distance between each curve, must be >=1
	 * @param curves  the number of curves to generate (including the original shape
	 *                outline)
	 * @return a GROUP PShape where each child is a single curve or a group of
	 *         curves created at the same step
	 * @see #offsetCurvesInward(PShape, OffsetStyle, double)
	 */
	public static PShape offsetCurvesOutward(PShape shape, OffsetStyle style, double spacing, final int curves) {
		return offsetCurves(shape, style, spacing, curves, true);
	}

	/**
	 * Generates an interlocked-spiral meander pattern for kerfing or relief cuts.
	 * <p>
	 * Kerfing uses cut lines to make rigid sheet material flexible. This method
	 * implements the generalized 2D meander pattern of Zarrinmehr et al. (2017),
	 * extending Ivanišević's original square-grid {@code [4,2]} pattern to
	 * arbitrary polygonal meshes.
	 * </p>
	 * <p>
	 * Each face is subdivided into quadrilaterals by connecting its centroid to
	 * edge midpoints. Two interlocked, edge-parallel spiral branches are generated
	 * per quadrilateral: one rooted at the original vertex and one at the face
	 * centroid. Adjacent arms are separated by {@code spacing}; branches sharing a
	 * root form spiral trees across the mesh.
	 * </p>
	 * <p>
	 * Convex faces produce the intended result. Concave faces are supported via
	 * triangulation, but consider preprocessing with
	 * {@link PGS_Processing#convexPartition(PShape) convexPartition()}.
	 * </p>
	 *
	 * @param mesh    a polygonal PShape or GROUP whose children are mesh faces
	 * @param spacing perpendicular distance between adjacent cut lines; smaller
	 *                values produce denser, more flexible patterns
	 * @return a GROUP PShape of open PATH polylines, one per spiral branch. Each
	 *         child's {@link PShape#getName() name} is its root type: {@code "0"}
	 *         for a branch rooted at a face vertex, {@code "1"} for one rooted at a
	 *         face centroid.
	 * @since 2.3
	 */
	public static PShape kerf(final PShape mesh, final double spacing) {
		// keep polygonal faces only
		final List<Polygon> faces = PGS_Processing.forEachShape(mesh, face -> fromPShape(face) instanceof Polygon polygon ? polygon : null);

		final var cuts = MeanderKerf.kerf(faces, spacing);

		final PShape kerfs = PGS_Conversion.toPShape(cuts);
		return PGS_Processing.applyWithIndex(kerfs, (i, child) -> child.setName(String.valueOf(cuts.getGeometryN(i).getUserData())));
	}

	/**
	 * Generic method for producing offset curves from shapes.
	 */
	private static PShape offsetCurves(PShape shape, OffsetStyle style, double spacing, final int curves, boolean outwards) {
		Geometry g = fromPShape(shape);

		// handle non-polygonal / path shapes
		if (g.getGeometryType().equals(Geometry.TYPENAME_LINESTRING)) {
			List<Geometry> strings = new ArrayList<>(curves);
			for (int i = 0; i < curves; i++) {
				strings.add(OffsetCurve.getCurve(g, spacing * (outwards ? 1 : -1) * i, 8, style.style, BufferParameters.DEFAULT_MITRE_LIMIT));
			}
			return toPShape(strings);
		}

		if (g.getCoordinates().length > 2000) {
			g = TopologyPreservingSimplifier.simplify(g, 0.25);
		}

		final BufferParameters bufParams = new BufferParameters(8, BufferParameters.CAP_FLAT, style.style, BufferParameters.DEFAULT_MITRE_LIMIT);
		// bufParams.setSimplifyFactor(5); // can produce "poor" yet interesting results

		spacing = Math.max(1, Math.abs(spacing)); // ensure positive and >=1
		spacing = outwards ? spacing : -spacing;

		final PShape parent = new PShape(PConstants.GROUP);
		int currentCurves = 0;
		while ((outwards && currentCurves < curves) || (!outwards && !g.isEmpty() && curves == 0) || (!outwards && currentCurves < curves)) {
			LinearRing[] rings = new LinearRingIterator(g).getLinearRings();
			if (rings.length == 1) {
				PShape curve = toPShape(rings[0]);
				curve.setFill(false);
				curve.setStrokeWeight(2);
				parent.addChild(curve);
			} else if (rings.length > 1) { // curves created at the same step are grouped together
				PShape curveParent = new PShape(PConstants.GROUP);
				for (LinearRing ring : rings) {
					PShape curve = toPShape(ring);
					curve.setFill(false);
					curve.setStrokeWeight(2);
					curveParent.addChild(curve);
				}
				parent.addChild(curveParent);
			}

			BufferOp b = new BufferOp(g, bufParams);
			g = b.getResultGeometry(spacing);
			if (style != OffsetStyle.MITER) {
				// simplify because rounded buffers produce LOADS of dense vertices
				g = DouglasPeuckerSimplifier.simplify(g, 0.05);
			}
			currentCurves++;
		}

		return parent;
	}

	private static PVector midpoint(IQuadEdge e) {
		return new PVector((float) (e.getA().x + e.getB().x) / 2, (float) (e.getA().y + e.getB().y) / 2);
	}

	private static PVector centroid(final SimpleTriangle t) {
		final Vertex a = t.getVertexA();
		final Vertex b = t.getVertexB();
		final Vertex c = t.getVertexC();
		double x = a.x + b.x + c.x;
		x /= 3;
		double y = a.y + b.y + c.y;
		y /= 3;
		return new PVector((float) x, (float) y);
	}

	/**
	 * Start inclusive; end exclusive
	 */
	private static double[] generateDoubleSequence(double start, double end, double step) {
		double[] sequence = new double[(int) Math.ceil((end - start) / step)];
		for (int i = 0; i < sequence.length; i++) {
			sequence[i] = start + i * step;
		}
		return sequence;
	}

	/**
	 * Generates a grid of points.
	 *
	 * @param minX
	 * @param minY
	 * @param maxX
	 * @param maxY
	 * @param spacingX
	 * @param spacingY
	 * @return
	 */
	private static List<PVector> generateGrid(double minX, double minY, double maxX, double maxY, double spacingX, double spacingY) {
		List<PVector> grid = new ArrayList<>();
		double[] y = generateDoubleSequence(minY, maxY, spacingY);
		double[] x = generateDoubleSequence(minX, maxX, spacingX);

		for (double element : x) {
			for (double element2 : y) {
				grid.add(new PVector((float) element, (float) element2));
			}
		}
		return grid;
	}

	private static float voidDistance(double geomDist, PVector p, PVector x) {
		float edgeDist = (float) geomDist;
		float pointDist = p.dist(x);
		return Math.abs(edgeDist - pointDist); // Highlight where distances intersect
	}

	private static LineString contourToLineString(Contour contour) {
		// contours are x1,y1,x2,y2, etc.
		Coordinate[] coords = new Coordinate[contour.getCoordinates().length / 2];
		for (int i = 0; i < contour.getCoordinates().length; i += 2) {
			double vx = contour.getCoordinates()[i];
			double vy = contour.getCoordinates()[i + 1];
			coords[i / 2] = new Coordinate(vx, vy);
		}
		return GEOM_FACTORY.createLineString(coords);
	}

}
