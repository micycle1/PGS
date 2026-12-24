package micycle.pgs;

import static micycle.pgs.PGS_Construction.createCircle;
import static micycle.pgs.PGS_Conversion.fromPShape;
import static micycle.pgs.PGS_Conversion.toPShape;
import static processing.core.PConstants.GROUP;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import org.apache.commons.lang3.tuple.Triple;
import org.locationtech.jts.algorithm.MinimumAreaRectangle;
import org.locationtech.jts.algorithm.MinimumBoundingCircle;
import org.locationtech.jts.algorithm.MinimumBoundingTriangle;
import org.locationtech.jts.algorithm.MinimumDiameter;
import org.locationtech.jts.algorithm.construct.LargestEmptyCircle;
import org.locationtech.jts.algorithm.construct.MaximumInscribedCircle;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateList;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.Polygonal;
import org.locationtech.jts.operation.distance.DistanceOp;
import org.locationtech.jts.simplify.DouglasPeuckerSimplifier;
import org.locationtech.jts.util.GeometricShapeFactory;

import com.github.micycle1.geoblitz.YStripesPointInAreaLocator;

import almadina.rectpacking.RBPSolution;
import almadina.rectpacking.Rect;
import almadina.rectpacking.RectPacking.PackingHeuristic;
import micycle.pgs.color.Colors;
import micycle.pgs.commons.ClosestPointPair;
import micycle.pgs.commons.FarthestPointPair;
import micycle.pgs.commons.FastAtan2;
import micycle.pgs.commons.FastConvexMaximumInscribedCircle;
import micycle.pgs.commons.LargestEmptyCircles;
import micycle.pgs.commons.MaximumInscribedAARectangle;
import micycle.pgs.commons.MaximumInscribedEllipse;
import micycle.pgs.commons.MaximumInscribedRectangle;
import micycle.pgs.commons.MaximumInscribedTriangle;
import micycle.pgs.commons.MinimumBoundingEllipse;
import micycle.pgs.commons.Nullable;
import micycle.pgs.commons.PreparedVisibilityPolygon;
import micycle.pgs.commons.SpiralIterator;
import micycle.pgs.commons.VisibilityPolygon;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;
import whitegreen.dalsoo.DalsooPack;

/**
 * Solve geometric optimisation problems, such as bounding volumes, inscribed
 * areas, optimal distances, etc.
 * 
 * @author Michael Carleton
 *
 */
public final class PGS_Optimisation {

	private PGS_Optimisation() {
	}

	/**
	 * Computes the shape's envelope (bounding box). The vertices of the output
	 * PShape begin at the top-left corner of the envelope and are arranged
	 * counter-clockwise.
	 * 
	 * @param shape a rectangular shape that covers/bounds the input
	 * @return polygonal shape having 4 coordinates
	 * @deprecated since 2.1; use {@link micycle.pgs.PGS_Hull#boundingBox(PShape)
	 *             boundingBox(PShape)} instead.
	 */
	@Deprecated
	public static PShape envelope(PShape shape) {
		return toPShape(fromPShape(shape).getEnvelope());
	}

	/**
	 * Computes the maximum inscribed circle within a given shape.
	 * <p>
	 * The Maximum Inscribed Circle (MIC) is defined as the largest possible circle
	 * that can be completely contained within the area of the input shape. It is
	 * determined by locating a point inside the shape that has the greatest
	 * distance from the shape's boundary (i.e., the center of the MIC), and
	 * returning a circle centered at this point with a radius equal to that
	 * distance.
	 * </p>
	 * <p>
	 * This method automatically selects a reasonable tolerance value for computing
	 * the center point of the MIC, balancing precision and computational
	 * efficiency.
	 * </p>
	 *
	 * @param shape the {@link PShape} representing the area within which to compute
	 *              the MIC
	 * @return a {@link PShape} instance representing the maximum inscribed circle
	 * @since 2.1
	 */
	public static PShape maximumInscribedCircle(PShape shape) {
		MaximumInscribedCircle mic = new MaximumInscribedCircle(fromPShape(shape));
		final double r = mic.getRadiusLine().getLength();
		Polygon circle = createCircle(PGS.coordFromPoint(mic.getCenter()), r);
		return toPShape(circle);
	}

	/**
	 * Computes the maximum inscribed circle within a given shape, using a specified
	 * tolerance.
	 * <p>
	 * The Maximum Inscribed Circle (MIC) is the largest possible circle that can be
	 * fully contained within the area of the input shape. The center of the MIC is
	 * the point in the interior that is farthest from the shape's boundary, and the
	 * radius is the distance from this center point to the closest boundary point.
	 * </p>
	 *
	 * @param shape     the {@link PShape} representing the area within which to
	 *                  compute the maximum inscribed circle; typically a simple
	 *                  polygon or multipolygon
	 * @param tolerance the distance tolerance or resolution for approximation; must
	 *                  be non-negative. Lower values yield a more accurate result
	 *                  but increase computation time (e.g., 0.5 or 1 is common).
	 * @return a {@link PShape} representing the maximum inscribed circle within the
	 *         input shape
	 * @see #maximumInscribedCircle(PShape, double, PVector)
	 */
	public static PShape maximumInscribedCircle(PShape shape, double tolerance) {
		MaximumInscribedCircle mic = new MaximumInscribedCircle(fromPShape(shape), tolerance);
		final double r = mic.getRadiusLine().getLength();
		Polygon circle = createCircle(PGS.coordFromPoint(mic.getCenter()), r);
		return toPShape(circle);
	}

	/**
	 * Computes the <b>maximum inscribed circle</b> (MIC) within a given shape,
	 * using the specified accuracy, and optionally outputs the center and radius.
	 * <p>
	 * The maximum inscribed circle is the largest possible circle completely
	 * contained within the input shape. If a non-null {@code result} vector is
	 * provided, its <code>x</code> and <code>y</code> values will be set to the
	 * coordinates of the circle's center, and <code>z</code> will be set to its
	 * radius.
	 * <p>
	 * The returned {@link PShape} is a polygonal approximation of the inscribed
	 * circle.
	 *
	 * @param shape     the {@link PShape} to analyze
	 * @param tolerance the resolution (smaller values increase accuracy but reduce
	 *                  performance)
	 * @param result    if not {@code null}, will receive center (x, y) and radius
	 *                  (z) of the MIC
	 * @return a {@link PShape} representing the maximum inscribed circle within the
	 *         input shape
	 * @see #maximumInscribedCircle(PShape, double)
	 * @since 2.1
	 */
	public static PShape maximumInscribedCircle(PShape shape, double tolerance, @Nullable PVector result) {
		MaximumInscribedCircle mic = new MaximumInscribedCircle(fromPShape(shape), tolerance);
		final double r = mic.getRadiusLine().getLength();
		var c = mic.getCenter();
		Polygon circle = createCircle(PGS.coordFromPoint(c), r);
		if (result != null) {
			result.set((float) c.getX(), (float) c.getY(), (float) r);
		}
		return toPShape(circle);
	}

	/**
	 * Return the maximum circle (at a given centerpoint inside/outside the circle)
	 * 
	 * @param shape
	 * @param centerPoint
	 * @return A circular PShape
	 */
	public static PShape maximumInscribedCircle(PShape shape, PVector centerPoint) {
		Geometry g = fromPShape(shape);
		Point p = PGS.pointFromPVector(centerPoint);
		Coordinate closestEdgePoint = DistanceOp.nearestPoints(g.getBoundary(), p)[0];
		double radius = PGS.coordFromPVector(centerPoint).distance(closestEdgePoint);
		Polygon circle = createCircle(p.getCoordinate(), radius);
		return toPShape(circle);
	}

	/**
	 * Computes the exact largest inscribed circle for a convex polygonal shape.
	 * <p>
	 * This method is preferred and faster when the caller knows the shape is
	 * convex; use it instead of {@link #maximumInscribedCircle(PShape)
	 * maximumInscribedCircle()} for convex inputs.
	 * 
	 * @param shape a convex polygonal PShape (non-null)
	 * @return a PVector (x, y, r) where x,y is the circle center and z (r) is the
	 *         radius
	 * @since 2.1
	 */
	public static PVector convexMaximumInscribedCircle(PShape shape) {
		var c = FastConvexMaximumInscribedCircle.getCircle(fromPShape(shape));
		return new PVector((float) c.x, (float) c.y, (float) c.z);
	}

	/**
	 * Finds an approximate largest area rectangle (of arbitrary orientation)
	 * contained within a polygon.
	 * 
	 * @param shape a polygonal shape
	 * @return a rectangle shape
	 * @see #maximumInscribedAARectangle(PShape, boolean)
	 *      maximumInscribedAARectangle() - the largest axis-aligned rectangle
	 */
	public static PShape maximumInscribedRectangle(PShape shape) {
		Polygon polygon = (Polygon) fromPShape(shape);
		MaximumInscribedRectangle mir = new MaximumInscribedRectangle(polygon);
		return toPShape(mir.computeMIR());
	}

	/**
	 * Finds an approximate largest area triangle (of arbitrary orientation)
	 * contained within a polygon.
	 * 
	 * @param shape a polygonal shape
	 * @return a triangular shape
	 * @since 2.1
	 */
	public static PShape maximumInscribedTriangle(PShape shape) {
		Polygon polygon = (Polygon) fromPShape(shape);
		var mit = new MaximumInscribedTriangle(polygon);
		return toPShape(mit.computeMIT());
	}

	/**
	 * Finds the largest area ellipse (of arbitrary orientation and aspect ratio)
	 * contained within a polygon.
	 * <p>
	 * Works on convex and concave polygons, including those with holes. The search
	 * is globally convergent: the result's equivalent radius lies within
	 * <code>tolerance</code> of the optimum.
	 *
	 * @param shape     a polygonal shape
	 * @param tolerance absolute tolerance on the ellipse's equivalent radius, in
	 *                  shape units. Smaller values are more accurate but slower; a
	 *                  value of 0.5-1 is usually suitable
	 * @return an elliptical shape
	 * @since 2.3
	 * @see #maximumInscribedCircle(PShape, double)
	 */
	public static PShape maximumInscribedEllipse(PShape shape, double tolerance) {
		Polygon polygon = (Polygon) fromPShape(shape);
		var result = MaximumInscribedEllipse.solve(polygon, tolerance);
		return toPShape(result.toPolygon(PGS.GEOM_FACTORY, 0.5));
	}

	/**
	 * Finds the rectangle with a maximum area whose sides are parallel to the
	 * x-axis and y-axis ("axis-aligned"), contained/inscribed within a convex
	 * shape.
	 * <p>
	 * This method computes the MIR for convex shapes only; if a concave shape is
	 * passed in, the resulting rectangle will be computed based on its convex hull.
	 * <p>
	 * This method uses a brute force algorithm to perform an exhaustive search for
	 * a solution (therefore it is slow relative to other
	 * {@link micycle.pgs.PGS_Optimisation PGS_Optimisation} methods).
	 * 
	 * @param shape
	 * @param fast  whether to compute MIR based on a lower resolution input. When
	 *              true, processing is ~6 times faster but potentially a little
	 *              inaccurate
	 * @return a rectangle shape
	 * @since 1.3.0
	 * @see #maximumInscribedRectangle(PShape) maximumInscribedRectangle() -- the
	 *      largest rectangle of arbitrary orientation
	 */
	public static PShape maximumInscribedAARectangle(PShape shape, boolean fast) {
		double f = fast ? 5 : 2;
		Geometry g = fromPShape(shape);
		if (g.isEmpty()) {
			return new PShape(PShape.GEOMETRY);
		}
		/*
		 * The search works on a non-negative integer grid, so move the shape's envelope
		 * to start one grid cell from the origin and move the result back.
		 */
		final Envelope env = g.getEnvelopeInternal();
		final double ox = env.getMinX() - f;
		final double oy = env.getMinY() - f;
		g = AffineTransformation.translationInstance(-ox, -oy).transform(g);
		final MaximumInscribedAARectangle mir = new MaximumInscribedAARectangle(g, f);
		int[] r = mir.getInscribedRectangle();

		final GeometricShapeFactory shapeFactory = new GeometricShapeFactory();
		shapeFactory.setCentre(new Coordinate((r[0] + r[2] / 2d) * f + ox, (r[1] + r[3] / 2d) * f + oy));
		shapeFactory.setWidth(r[2] * f);
		shapeFactory.setHeight(r[3] * f);
		return toPShape(shapeFactory.createRectangle());
	}

	/**
	 * Finds the largest area <i>perimeter square</i> of the input. A <i>perimeter
	 * square</i> is a square whose 4 vertices each lie on the perimeter of the
	 * input shape (within the given tolerance).
	 * <p>
	 * If the input is convex, the output forms a fully inscribed square; if the
	 * input is concave the output is not necessarily inscribed.
	 * <p>
	 * The method does not respect holes (for now...).
	 * 
	 * @param shape     a polygonal shape
	 * @param tolerance a value of 2-5 is usually suitable
	 * @return shape representing the maximum square
	 * @since 1.4.0
	 */
	public static PShape maximumPerimeterSquare(PShape shape, double tolerance) {
		shape = PGS_Morphology.simplify(shape, tolerance * 0.5);
		Polygon p = (Polygon) PGS_Conversion.fromPShape(shape);
		Geometry buffer = p.getExteriorRing().buffer(tolerance * 0.5, 4);
		Envelope env = buffer.getEnvelopeInternal();
		buffer = DouglasPeuckerSimplifier.simplify(buffer, tolerance * 0.5);
		var index = new YStripesPointInAreaLocator(buffer);

		shape = PGS_Processing.densify(shape, Math.max(0.5, tolerance));
		List<PVector> points = PGS_Conversion.toPVector(shape);

		// copy into primitive arrays & compute point‐set AABB
		int n = points.size();
		double[] xs = new double[n], ys = new double[n];
		double ptsMinX = Double.POSITIVE_INFINITY, ptsMaxX = Double.NEGATIVE_INFINITY;
		double ptsMinY = Double.POSITIVE_INFINITY, ptsMaxY = Double.NEGATIVE_INFINITY;
		for (int i = 0; i < n; i++) {
			PVector v = points.get(i);
			xs[i] = v.x;
			ys[i] = v.y;
			if (v.x < ptsMinX) {
				ptsMinX = v.x;
			}
			if (v.x > ptsMaxX) {
				ptsMaxX = v.x;
			}
			if (v.y < ptsMinY) {
				ptsMinY = v.y;
			}
			if (v.y > ptsMaxY) {
				ptsMaxY = v.y;
			}
		}

		// 4) Prepare for the double loop
		double envMinX = env.getMinX(), envMaxX = env.getMaxX();
		double envMinY = env.getMinY(), envMaxY = env.getMaxY();

		double maxDiag = 0;
		int bestI = -1, bestJ = -1;
		double bestCx = 0, bestCy = 0, bestDx = 0, bestDy = 0;
		Coordinate cCoord = new Coordinate(), dCoord = new Coordinate();

		// 5) Search for the largest‐diagonal pair i,j
		for (int i = 0; i < n; i++) {
			double ax = xs[i], ay = ys[i];
			// quick global prune: maximum possible sq‐dist from this A to any point
			double dxA = Math.max(ax - ptsMinX, ptsMaxX - ax);
			double dyA = Math.max(ay - ptsMinY, ptsMaxY - ay);
			if ((dxA * dxA + dyA * dyA) <= maxDiag) {
				continue;
			}

			for (int j = i + 1; j < n; j++) {
				double bx = xs[j], by = ys[j];
				double dx = bx - ax, dy = by - ay;
				double dist = dx * dx + dy * dy;
				if (dist <= maxDiag) {
					continue;
				}

				// midpoint
				double mx = (ax + bx) * 0.5, my = (ay + by) * 0.5;
				// half‐perp vector
				double nx = dy * 0.5, ny = -dx * 0.5;
				// other two corners
				double cx = mx - nx, cy = my - ny;
				double dx2 = mx + nx, dy2 = my + ny;

				// envelope quick‐rejection
				if (cx < envMinX || cx > envMaxX || cy < envMinY || cy > envMaxY) {
					continue;
				}
				if (dx2 < envMinX || dx2 > envMaxX || dy2 < envMinY || dy2 > envMaxY) {
					continue;
				}

				// expensive point‐in‐area tests, reusing coords
				cCoord.x = cx;
				cCoord.y = cy;
				if (index.locate(cCoord) == Location.EXTERIOR) {
					continue;
				}
				dCoord.x = dx2;
				dCoord.y = dy2;
				if (index.locate(dCoord) == Location.EXTERIOR) {
					continue;
				}

				// success: record as new best
				maxDiag = dist;
				bestI = i;
				bestJ = j;
				bestCx = cx;
				bestCy = cy;
				bestDx = dx2;
				bestDy = dy2;
			}
		}

		// 6) If we found none, return an empty shape
		if (bestI < 0) {
			return PGS_Conversion.fromPVector(new PVector[0]);
		}

		// 7) Build the closed‐square ring A→C→B→D→A
		PVector A = new PVector((float) xs[bestI], (float) ys[bestI]);
		PVector B = new PVector((float) xs[bestJ], (float) ys[bestJ]);
		PVector C = new PVector((float) bestCx, (float) bestCy);
		PVector D = new PVector((float) bestDx, (float) bestDy);
		PVector[] ring = { A, C, B, D, A };

		// 8) Convert back to PShape, style, and return
		PShape out = PGS_Conversion.fromPVector(ring);
		out.setStroke(true);
		out.setStroke(micycle.pgs.color.Colors.PINK);
		out.setStrokeWeight(4);
		return out;
	}

	/**
	 * Computes the <b>minimum bounding circle</b> (MBC) that encloses all vertices
	 * of the provided shape.
	 * <p>
	 * The minimum bounding circle is the smallest circle that contains all vertices
	 * of the input shape.
	 *
	 * @param shape the input {@link PShape}; all its vertices will be considered
	 *              for the bounding circle computation
	 * @return a {@link PShape} object representing the minimum bounding circle that
	 *         encloses all vertices of the input shape
	 * @see #minimumBoundingCircle(PShape, PVector)
	 */
	public static PShape minimumBoundingCircle(PShape shape) {
		MinimumBoundingCircle mbc = new MinimumBoundingCircle(fromPShape(shape));
		final double r = mbc.getRadius();
		Polygon circle = createCircle(mbc.getCentre(), r);
		return toPShape(circle);
	}

	/**
	 * Computes the <b>minimum bounding circle</b> (MBC) for the given shape, and
	 * optionally returns the center and radius.
	 * <p>
	 * The minimum bounding circle is the smallest circle that contains all vertices
	 * of the input shape. If the provided {@code result} vector is non-null, its
	 * {@code x} and {@code y} fields will be set to the coordinates of the circle's
	 * center, and its {@code z} field will be set to the circle's radius.
	 * <p>
	 * This method returns a new {@link PShape} representing the computed circle.
	 *
	 * @param shape  the shape whose vertices will be used to compute the minimum
	 *               bounding circle
	 * @param result a {@link PVector}; if non-null, receives the center as (x, y)
	 *               and radius as (z)
	 * @return a {@link PShape} representing the minimum bounding circle enclosing
	 *         all vertices of the input shape
	 * @see #minimumBoundingCircle(PShape)
	 * @since 2.1
	 */
	public static PShape minimumBoundingCircle(PShape shape, @Nullable PVector result) {
		MinimumBoundingCircle mbc = new MinimumBoundingCircle(fromPShape(shape));
		final double r = mbc.getRadius();
		var c = mbc.getCentre();
		Polygon circle = createCircle(c, r);
		if (result != null) {
			result.set((float) c.getX(), (float) c.getY(), (float) r);
		}
		return toPShape(circle);
	}

	/**
	 * Computes the minimum-width bounding rectangle that encloses a shape. Unlike
	 * the envelope for a shape, the rectangle returned by this method can have any
	 * orientation (it's not axis-aligned).
	 * <p>
	 * The minimum-width enclosing rectangle does not necessarily have the minimum
	 * possible area. Use {@link #minimumAreaRectangle(PShape)
	 * minimumAreaRectangle()} to compute this.
	 * 
	 * @param shape The shape to compute the minimum bounding rectangle for.
	 * @return A PShape object representing the minimum bounding rectangle.
	 */
	public static PShape minimumWidthRectangle(PShape shape) {
		Geometry md = MinimumDiameter.getMinimumRectangle(fromPShape(shape));
		return toPShape(md);
	}

	/**
	 * Computes the minimum-area rectangle that encloses a shape.
	 * <p>
	 * The minimum-area enclosing rectangle does not necessarily have the minimum
	 * possible width. Use {@link #minimumWidthRectangle(PShape)
	 * minimumBoundingRectangle()} to compute this.
	 * 
	 * @param shape The shape to compute the minimum-area rectangle for.
	 * @return A PShape object representing the minimum-area rectangle.
	 * @since 1.4.0
	 */
	public static PShape minimumAreaRectangle(PShape shape) {
		return toPShape(MinimumAreaRectangle.getMinimumRectangle(fromPShape(shape)));
	}

	/**
	 * Computes the minimum bounding ellipse that encloses a shape.
	 * 
	 * @param shape
	 * @param errorTolerance Mean-squared error tolerance (this value does not
	 *                       correspond to a pixel distance). 0.001 to 0.01
	 *                       recommended. Higher values are a looser (yet quicker)
	 *                       fit.
	 * @throws IllegalArgumentException if the shape's vertices all lie on a line
	 */
	public static PShape minimumBoundingEllipse(PShape shape, double errorTolerance) {
		final Geometry hull = fromPShape(shape).convexHull();
		if (hull.getDimension() < 2) {
			throw new IllegalArgumentException("Shape has no area: its vertices all lie on a line.");
		}
		final Coordinate[] coords = hull.getCoordinates();

		double[][] points = new double[coords.length][2];
		for (int i = 0; i < points.length; i++) {
			points[i][0] = coords[i].x;
			points[i][1] = coords[i].y;
		}

		final MinimumBoundingEllipse e = new MinimumBoundingEllipse(points, Math.max(errorTolerance, 0.001));
		double[][] eEoords = e.getBoundingCoordinates(100);

		final PShape ellipse = new PShape(PShape.PATH);
		ellipse.setFill(true);
		ellipse.setFill(Colors.WHITE);
		ellipse.beginShape(PConstants.POLYGON);
		for (int i = 0; i < eEoords.length - 1; i++) { // last coordinate repeats the first
			ellipse.vertex((float) eEoords[i][0], (float) eEoords[i][1]);
		}
		ellipse.endShape(PConstants.CLOSE);

		return ellipse;
	}

	/**
	 * Computes the minimum-area bounding triangle that encloses a shape.
	 * 
	 * @param shape
	 */
	public static PShape minimumBoundingTriangle(PShape shape) {
		var mbt = new MinimumBoundingTriangle(fromPShape(shape));
		return toPShape(mbt.getTriangle());
	}

	/**
	 * Computes the minimum diameter of a shape.
	 * <p>
	 * The minimum diameter is defined to be the width of the smallest band that
	 * contains the shape, where a band is a strip of the plane defined by two
	 * parallel lines. This can be thought of as the smallest hole that the geometry
	 * can be moved through, with a single rotation.
	 * 
	 * @param shape
	 */
	public static PShape minimumDiameter(PShape shape) {
		LineString md = (LineString) MinimumDiameter.getMinimumDiameter(fromPShape(shape));
		return toPShape(md);
	}

	/**
	 * Computes the minimum-width annulus (the donut-like region between two
	 * concentric circles with minimal width that encloses the vertices of the given
	 * {@link PShape}).
	 * <p>
	 * The annulus is defined as the region between two concentric circles (with
	 * computed center and radii), such that all vertices of the input shape lie
	 * between the inner and outer circle, and the distance between these circles
	 * (the "width" of the annulus) is minimized.
	 * <p>
	 * The algorithm considers only the <b>vertices of the input shape</b> (not the
	 * filled area or edges) as points to be enclosed.
	 *
	 * @param shape the {@link PShape} whose <b>vertices</b> are to be enclosed by
	 *              the minimum-width annulus; must be non-null and contain at least
	 *              three points
	 * @return a {@link PShape} representing the minimum-width annulus (as a ring
	 *         shape)
	 * @since 2.1
	 */
	public static PShape minimumWidthAnnulus(PShape shape) {
		var points = PGS_Conversion.toPVector(shape);
		var d = PGS_ShapePredicates.diameter(shape);
		var convexHull = PGS_Conversion.toPVector(PGS_Hull.convexHull(points));
		var tree = PGS.makeKdtree(points);

		var bounds = new double[4];
		PGS_Hull.boundingBox(shape, bounds); // write to bounds
		bounds[0] -= d;
		bounds[1] -= d;
		bounds[2] += d;
		bounds[3] += d;

		var vd = PGS_Voronoi.innerVoronoi(points, bounds);
		var fpvd = PGS_Voronoi.farthestPointVoronoi(points);

		/*
		 * NOTE here we find inner edges/vertices in a generic way without geometric
		 * shortcuts given by VD/FPVD geometry (i.e. we know the circumcircle of each
		 * FPVD vertex -- its circumradius gives us outerR immediately).
		 */
		var a = PGS_Meshing.extractInnerEdgesAndVertices(vd);
		var b = PGS_Meshing.extractInnerEdgesAndVertices(fpvd);
		var vdVertices = a.getRight();
		var vdEdges = a.getLeft();
		var fpvdVertices = b.getRight();
		var fpvdEdges = b.getLeft();

		var overlayVerices = PGS_SegmentSet.intersections(vdEdges, fpvdEdges);

		/*
		 * Candidate centers for the smallest-width annulus have 3 sources. For each
		 * candidate we find the distance both to the closest and farthest vertex. The
		 * difference between these distances is the annulus width; we select the
		 * candidate having the smallest width.
		 */
		/*-
		 * The 3 centerpoint sources are:
		 * 		Vertices of the FPVD
		 * 		Vertices of the VD
		 * 		Vertices from the intersection between edges of VD and FPVD
		 */
		var candidates = new ArrayList<PVector>();
		candidates.addAll(vdVertices);
		candidates.addAll(fpvdVertices);
		candidates.addAll(overlayVerices);

		var result = candidates.parallelStream().map(v -> {
			// farthest point must lie on convex hull
			var far = PGS_Optimisation.farthestPoint(convexHull, v);
			var close = tree.query1nn(new double[] { v.x, v.y });
			double outerR = far.dist(v);
			double innerR = close.dist();
			return Triple.of(v, outerR, innerR);
		}).min(Comparator.comparingDouble(t -> t.getMiddle() - t.getRight())).get();

		return PGS_Construction.createRing(result.getLeft().x, result.getLeft().y, result.getMiddle(), result.getRight());
	}

	/**
	 * Computes the largest empty circle that does not intersect any obstacles (up
	 * to a specified tolerance).
	 * <p>
	 * Valid obstacles are point, line or polygonal shapes.
	 * <p>
	 * The circle center lies within the interior of the convex hull of the
	 * obstacles.
	 * 
	 * @param obstacles A PShape representing the obstacles.
	 * @param tolerance A double representing the tolerance for the circle
	 *                  computation.
	 * @return A PShape representing the largest empty circle that does not
	 *         intersect the obstacles and whose center lies within their convex
	 *         hull.
	 */
	public static PShape largestEmptyCircle(PShape obstacles, double tolerance) {
		return largestEmptyCircle(obstacles, null, tolerance);
	}

	/**
	 * Computes the largest empty circle that does not intersect any obstacles and
	 * whose center lies within the specified boundary (up to a specified
	 * tolerance).
	 * <p>
	 * Valid obstacles are point, line or polygonal shapes.
	 * <p>
	 * The circle center is the point in the interior of the boundary which has the
	 * farthest distance from the obstacles (up to the tolerance). Only the center
	 * is constrained, so the circle itself may extend beyond the boundary. In
	 * contrast, {@link #largestEmptyCircles(PShape, PShape, int, double)
	 * largestEmptyCircles()} keeps circles entirely within the boundary.
	 * 
	 * @param obstacles A PShape representing the obstacles.
	 * @param boundary  A PShape representing the polygonal boundary, or null if
	 *                  there is no boundary constraint.
	 * @param tolerance A double representing the tolerance for the circle
	 *                  computation.
	 * @return A PShape representing the largest empty circle that does not
	 *         intersect the obstacles and whose center lies within the specified
	 *         boundary.
	 */
	public static PShape largestEmptyCircle(PShape obstacles, @Nullable PShape boundary, double tolerance) {
		LargestEmptyCircle lec = new LargestEmptyCircle(fromPShape(obstacles), boundary == null ? null : fromPShape(boundary), Math.max(0.01, tolerance));
		double r = lec.getRadiusLine().getLength();
		Polygon circle = createCircle(PGS.coordFromPoint(lec.getCenter()), r);
		return toPShape(circle);
	}

	/**
	 * Computes the {@code n} largest empty circles that do not intersect any
	 * obstacles (nor each other) within an optional {@code boundary}.
	 * <p>
	 * The empty circles are found with a specified {@code tolerance} value, which
	 * limits the precision of the computation.
	 * <p>
	 * Valid obstacles are point, line or polygonal shapes.
	 *
	 * @param obstacles PShape containing the obstacles in the 2D space
	 * @param boundary  polygonal PShape defining the boundary of the space, or
	 *                  {@code null} if no boundary is defined (in which case the
	 *                  convex hull of obstacles is used as boundary).
	 * @param n         the number of largest empty circles to find
	 * @param tolerance the tolerance value for the computation
	 * @return a list of {@code PVector} objects representing the centers and radii
	 *         of the found largest empty circles as {@code PVector(x, y, r)}, where
	 *         {@code x} and {@code y} are the center coordinates, and {@code r} is
	 *         the radius
	 * @since 1.4.0
	 */
	public static List<PVector> largestEmptyCircles(PShape obstacles, @Nullable PShape boundary, int n, double tolerance) {
		tolerance = Math.max(0.01, tolerance);
		var boundaryG = boundary == null ? null : fromPShape(boundary);
		var obstaclesG = obstacles == null ? null : fromPShape(obstacles);
		var lecs = new LargestEmptyCircles(boundaryG, obstaclesG, tolerance);

		final List<PVector> out = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			double[] c = lecs.findNextLEC();
			out.add(new PVector((float) c[0], (float) c[1], (float) c[2]));
		}

		return out;
	}

	/**
	 * Covers a polygon with up to n circles. Circles will generally cover most of
	 * the shape and have some mutual overlap. Circle centers usually lie inside the
	 * polygon, but this is not guaranteed for concave shapes or those with holes.
	 * 
	 * @param shape shape to cover
	 * @param n     maximum number of circles to generate. Fewer (or none) may be
	 *              returned, particularly for small shapes.
	 * @return A list of PVectors, each representing one circle: (.x, .y) represent
	 *         the center point and .z represents radius.
	 * @see #circleCoverage(PShape, int, long)
	 * @since 1.4.0
	 */
	public static List<PVector> circleCoverage(PShape shape, int n) {
		return circleCoverage(shape, n, System.nanoTime());
	}

	/**
	 * Covers a polygon with up to n circles. Circles will generally cover most of
	 * the shape and have some mutual overlap. Circle centers usually lie inside the
	 * polygon, but this is not guaranteed for concave shapes or those with holes.
	 * 
	 * @param shape shape to cover
	 * @param n     maximum number of circles to generate. Fewer (or none) may be
	 *              returned, particularly for small shapes.
	 * @param seed  random seed
	 * @return A list of PVectors, each representing one circle: (.x, .y) represent
	 *         the center point and .z represents radius.
	 * @see #circleCoverage(PShape, int)
	 * @since 1.4.0
	 */
	public static List<PVector> circleCoverage(PShape shape, int n, long seed) {
		// same as 'Simple Methods to Represent Shapes with Sample Spheres'
		int nSeedPoints = (int) (PGS_ShapePredicates.area(shape) / 100); // ~one point every 10 units
		List<PVector> points = PGS_Processing.generateRandomGridPoints(shape, nSeedPoints, false, 0.5, seed);
		points.addAll(PGS_Conversion.toPVector(shape)); // incl. shape vertices

		List<PVector> circles = new ArrayList<>(n);
		PGS_PointSet.cluster(points, n, seed).forEach(group -> {
			if (group.size() < 2) { // unlikely
				return;
			}
			Geometry clusterPoints = PGS.GEOM_FACTORY.createMultiPointFromCoords(PGS.toCoords(group));
			MinimumBoundingCircle mbc = new MinimumBoundingCircle(clusterPoints);
			Coordinate mbcp = mbc.getCentre();
			circles.add(new PVector((float) mbcp.x, (float) mbcp.y, (float) mbc.getRadius()));
		});

		return circles;
	}

	/**
	 * Various packing heuristics for
	 * {@link micycle.pgs.PGS_Optimisation#rectPack(List, int, int, RectPackHeuristic)
	 * rectpack()}.
	 */
	public enum RectPackHeuristic {

		/**
		 * Packs rectangles such that the wasted/empty area within the bin is minimised.
		 * This heuristic tends to generate packings that are less dense but are better
		 * at covering the whole area (particularly if there is much spare area) than
		 * the other heuristics.
		 */
		BestAreaFit(PackingHeuristic.BestAreaFit),
		/**
		 * Packs rectangles such that the total touching perimeter length is maximised.
		 * In practice, rectangles are packed against the left-most and upper-most
		 * boundary of the bin first.
		 */
		TouchingPerimeter(PackingHeuristic.TouchingPerimeter),
		/**
		 * Packs rectangles such that the distance between the top-right corner of each
		 * rectangle and that of the bin is maximised.
		 */
		TopRightCornerDistance(PackingHeuristic.TopRightCornerDistance);

		private final PackingHeuristic h;

		private RectPackHeuristic(PackingHeuristic h) {
			this.h = h;
		}
	}

	/**
	 * Packs a collection of rectangles, according to the given packing heuristic,
	 * into rectangular 2D bin(s). Within each bin rectangles are packed flush with
	 * each other, having no overlap. Each rectangle is packed parallel to the edges
	 * of the plane.
	 * <p>
	 * When packed rectangles fill one bin, any remaining rectangles will be packed
	 * into additional bin(s).
	 * 
	 * @param rectangles a collection of rectangles (represented by PVectors),
	 *                   specifying their width (.x) and height (.y)
	 * @param binWidth   the width of each bin's area in which to pack the
	 *                   rectangles
	 * @param binHeight  the height of each bin's area in which to pack the
	 *                   rectangles
	 * @param heuristic  the packing heuristic to use. The heuristic determines
	 *                   rules for how every subsequent rectangle is placed
	 * @since 1.4.0
	 * @return a GROUP PShape, where each immediate child is a GROUP shape
	 *         corresponding to a bin; the child shapes of each bin are rectangles.
	 *         Bins are positioned at (0, 0).
	 */
	public static PShape rectPack(List<PVector> rectangles, int binWidth, int binHeight, RectPackHeuristic heuristic) {
		RBPSolution packer = new RBPSolution(binWidth, binHeight);
		List<Rect> rects = rectangles.stream().map(p -> Rect.of(Math.round(p.x), Math.round(p.y))).collect(Collectors.toList());

		packer.pack(rects, heuristic.h);

		PShape bins = new PShape(GROUP);
		packer.getBins().forEach(bin -> {
			PShape binGroup = new PShape(GROUP);
			bin.getPackedRects().forEach(r -> {
				binGroup.addChild(PGS.createRect(r.x, r.y, r.width, r.height));
			});
			bins.addChild(binGroup);
		});
		return bins;
	}

	/**
	 * Packs a list of irregular polygonal shapes into (potentially multiple)
	 * rectangular containers (bins), while attempting to minimise the occupied
	 * space of the packing.
	 * <p>
	 * Every bin has the dimensions given by the width and height parameters; when
	 * packed shapes fill/overflow one bin, any remaining shapes will be packed into
	 * additional bin(s). Multiple bins are arranged in a grid, having the maximum
	 * number of columns specified by the <code>binColumns</code> parameter.
	 * <p>
	 * Bins are packed top-to-bottom vertically.
	 * 
	 * @param shapes     a list of PShapes to be packed within a bin(s)
	 * @param binWidth   the width of each bin/container to pack the shapes into
	 * @param binHeight  the height of each bin/container to pack the shapes into
	 * @param binColumns the number of columns to arrange the bins into (>= 1, only
	 *                   applies when there are multiple bins).
	 * @param spacing    the amount of spacing between each packed shape (>= 0).
	 * @return a new GROUP PShape object containing the packed shapes arranged in
	 *         columns
	 * @since 1.4.0
	 */
	public static PShape binPack(List<PShape> shapes, double binWidth, double binHeight, int binColumns, double spacing) {
		if (shapes.isEmpty()) {
			return new PShape();
		}
		binColumns = Math.max(1, binColumns); // enforce >= 1
		double[][][] polys = new double[shapes.size()][0][0];
		for (int i = 0; i < polys.length; i++) {
			polys[i] = PGS_Conversion.toArray(shapes.get(i), false);
		}

		PShape packing = new PShape(GROUP);
		DalsooPack pack = new DalsooPack(polys, spacing, null, 1, binWidth, binHeight, 0); // pack vertically
		pack.packAll(true, false); // use abey pack -- most efficient method
		pack.getPackedPolys(binColumns).forEach(p -> packing.addChild(PGS_Conversion.fromArray(p, true)));
		PGS_Conversion.disableAllStroke(packing);

		return packing;
	}

	/**
	 * Returns the closest vertex of a shape to a query point. For GROUP shapes, any
	 * child geometry's vertex may be returned.
	 *
	 * @param shape      the PShape to search for the closest vertex
	 * @param queryPoint the query PVector
	 * @return a new PVector at the position of the closest vertex (not a reference
	 *         to existing shape data)
	 * @since 2.1
	 */
	public static PVector closestVertex(PShape shape, PVector queryPoint) {
		List<PVector> vertices = PGS_Conversion.toPVector(shape);
		if (vertices.isEmpty()) {
			return null;
		}
		double minDistSq = Double.POSITIVE_INFINITY;
		PVector closest = null;
		for (PVector v : vertices) {
			double distSq = PGS.distanceSq(v, queryPoint);
			if (distSq < minDistSq) {
				minDistSq = distSq;
				closest = v;
			}
		}
		return closest;
	}

	/**
	 * Returns the nearest point along the edges of the given shape to the specified
	 * query point.
	 * <p>
	 * This method computes the point on the perimeter (including all edges, not
	 * only the vertices) of the given shape that is closest to the given
	 * {@code point}. For composite shapes (such as GROUP shapes made of multiple
	 * child geometries), the single closest point across all children is returned.
	 * </p>
	 * <p>
	 * <strong>Note:</strong> The nearest location may be somewhere along an edge of
	 * the shape, not necessarily at one of the original shape's vertices.
	 * </p>
	 *
	 * @param shape the {@code PShape} to search for the closest boundary point.
	 * @param point the {@code PVector} point to which the nearest point is sought.
	 * @return a new {@code PVector} representing the exact coordinates of the
	 *         closest point on the shape's boundary or edge (not a reference to the
	 *         original coordinate).
	 * @see #closestPoints(PShape, PVector)
	 */
	public static PVector closestPoint(PShape shape, PVector point) {
		Geometry g = fromPShape(shape);
		if (g instanceof Polygonal) {
			g = g.getBoundary();
		}
		Coordinate coord = DistanceOp.nearestPoints(g, PGS.pointFromPVector(point))[0];
		return new PVector((float) coord.x, (float) coord.y);
	}

	/**
	 * Finds the closest point in the collection to a specified point.
	 *
	 * @param points the collection of points to search within
	 * @param point  the point to find the closest neighbor for
	 * @return the closest point from the collection to the specified point
	 * @since 2.1
	 */
	public static PVector closestPoint(Collection<PVector> points, PVector point) {
		if (points == null || points.isEmpty()) {
			return null; // Handle empty or null collection
		}

		PVector closest = null;
		float minDistanceSq = Float.MAX_VALUE;

		for (PVector p : points) {
			float dx = p.x - point.x;
			float dy = p.y - point.y;
			float distanceSq = dx * dx + dy * dy;
			if (distanceSq < minDistanceSq) {
				minDistanceSq = distanceSq;
				closest = p;
			}
		}

		return closest;
	}

	/**
	 * Returns the nearest point for each "island" / separate polygon in the GROUP
	 * input shape.
	 * 
	 * @param shape a GROUP shape
	 * @param point
	 * @return list of closest points for each child shape. Output is identical to
	 *         {@link #closestPoint(PShape, PVector)} if the input shape is a single
	 *         polygon
	 * @see #closestPoint(PShape, PVector)
	 */
	public static List<PVector> closestPoints(PShape shape, PVector point) {
		Geometry g = fromPShape(shape);
		List<PVector> points = new ArrayList<>();
		for (int i = 0; i < g.getNumGeometries(); i++) {
			final Coordinate coord = DistanceOp.nearestPoints(g.getGeometryN(i).getBoundary(), PGS.pointFromPVector(point))[0];
			points.add(PGS.toPVector(coord));
		}
		return points;
	}

	/**
	 * Computes the closest pair of points in a set of points. This method runs in
	 * O(n*log(n)), rather than the naive O(n*n) brute-force approach.
	 * 
	 * @param points a set of 2D points, represented by PVectors
	 * @return a List of PVectors containing exactly two elements which are the
	 *         closest pair of points among those in the set.
	 * @since 1.1.0
	 * @see #farthestPointPair(Collection)
	 */
	public static List<PVector> closestPointPair(Collection<PVector> points) {
		final ClosestPointPair closestPointPair = new ClosestPointPair(points);
		return closestPointPair.execute();
	}

	/**
	 * Returns the farthest vertex of a shape from a query point. For GROUP shapes,
	 * any child geometry's vertex may be returned.
	 *
	 * @param shape      the PShape to search for the farthest vertex
	 * @param queryPoint the query PVector
	 * @return a new PVector at the position of the farthest vertex (not a reference
	 *         to existing shape data)
	 * @since 2.1
	 */
	public static PVector farthestVertex(PShape shape, PVector queryPoint) {
		List<PVector> vertices = PGS_Conversion.toPVector(shape);
		if (vertices.isEmpty()) {
			return null;
		}
		float maxDistSq = Float.NEGATIVE_INFINITY;
		PVector farthest = null;
		for (PVector v : vertices) {
			float distSq = PVector.dist(v, queryPoint);
			if (distSq > maxDistSq) {
				maxDistSq = distSq;
				farthest = v;
			}
		}
		return farthest;
	}

	/**
	 * Finds the farthest point in the collection from a specified point.
	 *
	 * @param points the collection of points to search within
	 * @param point  the point from which the farthest neighbor is sought
	 * @return the farthest point from the collection to the specified point
	 * @since 2.1
	 */
	public static PVector farthestPoint(Collection<PVector> points, PVector point) {
		if (points == null || points.isEmpty()) {
			return null; // Handle empty or null collection
		}

		PVector farthest = null;
		float maxDistanceSq = Float.NEGATIVE_INFINITY;

		for (PVector p : points) {
			float dx = p.x - point.x;
			float dy = p.y - point.y;
			float distanceSq = dx * dx + dy * dy;
			if (distanceSq > maxDistanceSq) {
				maxDistanceSq = distanceSq;
				farthest = p;
			}
		}

		return farthest;
	}

	/**
	 * Computes the farthest pair of points (the "diametral pair") in a set of n
	 * points.
	 * <p>
	 * This method runs in O(n*log(n)), rather than the naive O(n*n) brute-force
	 * approach. However, it must first compute the convex hull of the point set, so
	 * there is more overhead; on small datasets, the brute-force approach is likely
	 * faster).
	 * 
	 * @param points a set of 2D points, represented by PVectors
	 * @return a List of PVectors containing exactly two elements which are the
	 *         farthest pair of points among those in the set.
	 * @since 1.1.0
	 * @see #closestPointPair(Collection)
	 * @see #closestPoints(PShape, PVector)
	 */
	public static List<PVector> farthestPointPair(Collection<PVector> points) {
		final FarthestPointPair fpp = new FarthestPointPair(points);
		final List<PVector> out = new ArrayList<>();
		out.add(fpp.either());
		out.add(fpp.other());
		return out;
	}

	/**
	 * Sorts the faces/child shapes of a GROUP shape according to hilbert curve
	 * index of each face's centroid coordinate. This ensures that nearby faces have
	 * a similar index in the list of children.
	 * 
	 * @param mesh group shape
	 * @return a copy of the input shape, having the same faces/child shapes in a
	 *         different order
	 * @since 1.3.0
	 */
	public static PShape hilbertSortFaces(PShape mesh) {
		// key by reference, since different faces can have equal centroids
		final Map<PVector, PShape> map = new IdentityHashMap<>(mesh.getChildCount());
		final List<PVector> points = new ArrayList<>(mesh.getChildCount());
		PGS_Conversion.getChildren(mesh).forEach(child -> {
			PVector centroid = PGS_ShapePredicates.centroid(child);
			points.add(centroid);
			map.put(centroid, child);
		});

		return PGS_Conversion.flatten(PGS_PointSet.hilbertSort(points).stream().map(map::get).collect(Collectors.toList()));
	}

	/**
	 * Reorders the faces of a mesh into an anti-clockwise “spiral” (breadth-first
	 * rings) starting from a given face, then returns a new, flattened PShape
	 * containing those faces in spiral order.
	 * 
	 * @param mesh      mesh-like GROUP PShape
	 * @param startFace One of the child‐faces of {@code mesh}. This face will
	 *                  appear first in the returned ordering; subsequent faces
	 *                  follow in concentric breadth‐first “rings” around it, sorted
	 *                  anti-clockwise.
	 * @return A new, flattened PShape containing the children of {@code mesh},
	 *         ordered in a spiral starting at {@code startFace}. Faces that are not
	 *         connected to {@code startFace} are omitted.
	 * @since 2.1
	 */
	public static PShape spiralSortFaces(PShape mesh, PShape startFace) {
		var faces = SpiralIterator.spiral(startFace, PGS_Conversion.getChildren(mesh));
		return PGS_Conversion.flatten(faces);
	}

	/**
	 * Returns a new, flattened PShape containing the child faces of {@code mesh}
	 * sorted by the x and then y coordinates of their centers (specifically, the
	 * center of each face's bounding box).
	 * <p>
	 * This is commonly used for ordering the faces of a mesh spatially in a
	 * grid-like manner, first by increasing x-coordinate of the face centers, and
	 * breaking ties using y-coordinate. Faces having the same center retain their
	 * relative order.
	 * </p>
	 *
	 * @param mesh a mesh-like GROUP {@link PShape} whose children (faces) will be
	 *             sorted by center
	 * @return a new, flattened {@code PShape} whose faces are sorted by the
	 *         centers’ x and y coordinates
	 * @since 2.1
	 */
	public static PShape centroidSortFaces(PShape mesh) {
		// key by face, since different faces can share the same center
		final Map<PShape, PVector> centers = new IdentityHashMap<>(mesh.getChildCount());
		final List<PShape> faces = new ArrayList<>(PGS_Conversion.getChildren(mesh));
		faces.forEach(face -> centers.put(face, PGS_ShapePredicates.boundsCenter(face)));

		faces.sort((a, b) -> {
			final PVector p1 = centers.get(a);
			final PVector p2 = centers.get(b);
			if (p1.x != p2.x) {
				return Float.compare(p1.x, p2.x);
			} else {
				return Float.compare(p1.y, p2.y);
			}
		});

		return PGS_Conversion.flatten(faces);
	}

	/**
	 * Sorts the faces (children) of a mesh radially around a given centre, then
	 * applies a circular rotation to the order based on the offset parameter.
	 *
	 * @param mesh   a PShape with polygonal children (the faces to order)
	 * @param centre the point around which radial sorting is performed (usually the
	 *               mesh centroid)
	 * @param offset a fractional value in [0, 1) that specifies where the ordering
	 *               starts around the centre, as a proportion of a full 360° turn:
	 *               <ul>
	 *               <li>offset = 0.0: face whose centroid points directly to the
	 *               right (positive X direction) comes first</li>
	 *               <li>offset = 0.25: ordering is rotated 90° clockwise; face
	 *               pointing “down” on screen (positive Y) comes first</li>
	 *               <li>offset = 0.5: ordering is rotated 180°; face pointing to
	 *               the left (-X) comes first</li>
	 *               <li>offset = 0.75: ordering is rotated 270°; face pointing “up”
	 *               on screen (-Y) comes first</li>
	 *               </ul>
	 *               Intermediate values smoothly rotate the sequence; outside [0,1)
	 *               values wrap around. In other words, this lets you “spin” the
	 *               order of faces by a fraction of a circle.
	 * @return a new PShape, with faces flattened into one shape, ordered so that
	 *         face[0] begins at offset·360° clockwise from the right and continues
	 *         clockwise (as seen on screen)
	 */
	public static PShape radialSortFaces(final PShape mesh, final PVector centre, final double offset) {
		record FaceInfo(PShape face, double angle, double dist2) {
		}
		List<PShape> faces = PGS_Conversion.getChildren(mesh);
		List<FaceInfo> infoList = new ArrayList<>(faces.size());

		double TWO_PI = Math.PI * 2;
		// force offset into [0,1)
		double off = ((offset % 1) + 1) % 1;
		double rot = off * TWO_PI; // convert to radians

		for (PShape f : faces) {
			// centroid of this face
			PVector c = PGS_ShapePredicates.centroid(f);
			double dx = c.x - centre.x;
			double dy = c.y - centre.y;

			// raw angle in [–π,+π]
			double a = FastAtan2.atan2(dy, dx);
			// remap to [0,2π)
			if (a < 0) {
				a += TWO_PI;
			}

			// now apply offset‐rotation and re‐wrap to [0,2π)
			a = a - rot;
			if (a < 0) {
				a += TWO_PI;
			}

			double d2 = dx * dx + dy * dy;
			infoList.add(new FaceInfo(f, a, d2));
		}

		// Sort by our shifted angle, then (optionally) by distance²
		infoList.sort(Comparator.comparingDouble((FaceInfo fi) -> fi.angle).thenComparingDouble(fi -> fi.dist2));

		List<PShape> sorted = infoList.stream().map(fi -> fi.face).toList();

		return PGS_Conversion.flatten(sorted);
	}

	/**
	 * Solves the Problem of Apollonius (finding a circle tangent to three other
	 * circles in the plane). Circles are represented by PVectors, where the z
	 * coordinate is interpreted as radius.
	 * <p>
	 * Each sign selects the kind of tangency with the corresponding circle:
	 * <ul>
	 * <li><code>+1</code>: internal tangency, where the solution encloses the
	 * circle (centre distance = r<sub>solution</sub> − r<sub>i</sub>);</li>
	 * <li><code>-1</code>: external tangency, where the circles touch from outside
	 * (centre distance = r<sub>solution</sub> + r<sub>i</sub>).</li>
	 * </ul>
	 * For example, <code>(+1, +1, +1)</code> gives the outer circle enclosing all
	 * three and <code>(-1, -1, -1)</code> gives the inner circle touching all three
	 * from outside. Calling with each of the 8 sign combinations finds every
	 * solution.
	 * <p>
	 * A sign combination can have up to two solutions; when both exist, the larger
	 * one is returned.
	 *
	 * @param c1 One of the circles in the problem
	 * @param c2 One of the circles in the problem
	 * @param c3 One of the circles in the problem
	 * @param s1 +1 for internal tangency to c1 (solution encloses c1), -1 for
	 *           external tangency
	 * @param s2 +1 for internal tangency to c2 (solution encloses c2), -1 for
	 *           external tangency
	 * @param s3 +1 for internal tangency to c3 (solution encloses c3), -1 for
	 *           external tangency
	 * @return The circle (as a PVector, z = radius) tangent to c1, c2 and c3 with
	 *         the requested tangency types; <code>null</code> if there is no such
	 *         circle or the circle centres are collinear.
	 */
	public static PVector solveApollonius(PVector c1, PVector c2, PVector c3, int s1, int s2, int s3) {
		// Based on
		// https://github.com/DIKU-Steiner/ProGAL/blob/master/src/ProGAL/geom2d/ApolloniusSolver.java
		// Solves |centre - c_i| = r - s_i * r_i for each circle i.
		final double x1 = c1.x, y1 = c1.y, r1 = c1.z;
		final double x2 = c2.x, y2 = c2.y, r2 = c2.z;
		final double x3 = c3.x, y3 = c3.y, r3 = c3.z;

		// Subtracting pairs of circle equations gives two equations that are linear
		// in (x, y, r): v_i1*x + v_i2*y = -v_i3 + v_i4*r
		final double v11 = 2 * (x2 - x1);
		final double v12 = 2 * (y2 - y1);
		final double v13 = x1 * x1 - x2 * x2 + y1 * y1 - y2 * y2 - r1 * r1 + r2 * r2;
		final double v14 = 2 * (s2 * r2 - s1 * r1);

		final double v21 = 2 * (x3 - x2);
		final double v22 = 2 * (y3 - y2);
		final double v23 = x2 * x2 - x3 * x3 + y2 * y2 - y3 * y3 - r2 * r2 + r3 * r3;
		final double v24 = 2 * (s3 * r3 - s2 * r2);

		// Solve the 2x2 system with Cramer's rule: x = M + N*r, y = P + Q*r.
		// Doesn't depend on the order of x or y coordinates.
		final double det = v11 * v22 - v12 * v21;
		final double detScale = Math.abs(v11 * v22) + Math.abs(v12 * v21);
		if (detScale == 0 || Math.abs(det) <= 1e-12 * detScale) {
			return null; // centres collinear (or coincident)
		}
		final double M = (-v13 * v22 + v23 * v12) / det;
		final double N = (v14 * v22 - v24 * v12) / det;
		final double P = (-v11 * v23 + v21 * v13) / det;
		final double Q = (v11 * v24 - v21 * v14) / det;

		// Substitute into the equation for c1: a*r^2 + b*r + c = 0
		final double dx = M - x1;
		final double dy = P - y1;
		final double a = N * N + Q * Q - 1;
		final double b = 2 * (N * dx + Q * dy + s1 * r1);
		final double c = dx * dx + dy * dy - r1 * r1;

		double r = Double.NaN;
		final double coeffScale = Math.max(1, Math.abs(b) + Math.abs(c));
		if (Math.abs(a) <= 1e-12 * coeffScale) {
			// degenerate (linear) case
			if (b != 0) {
				r = -c / b;
			}
		} else {
			double D = b * b - 4 * a * c;
			if (D < 0) {
				if (D < -1e-12 * b * b) {
					return null; // no real solution
				}
				D = 0; // tangent root; clamp rounding error
			}
			final double sqrtD = Math.sqrt(D);
			// numerically stable roots
			final double q = -0.5 * (b + Math.copySign(sqrtD, b));
			final double rA = q / a;
			final double rB = q != 0 ? c / q : rA;
			// a negative root is the solution for the opposite signs, so keep only
			// non-negative roots; if both qualify, take the larger
			r = Math.max(rA, rB);
		}
		if (!(r >= 0) || Double.isInfinite(r)) {
			return null;
		}
		return new PVector((float) (M + N * r), (float) (P + Q * r), (float) r);
	}

	/**
	 * Computes the visibility polygon (isovist): the region visible from a given
	 * viewpoint, with occlusions caused by the edges of the supplied shape.
	 * 
	 * @param obstacles a PShape whose edges serve as occluding obstacles; may
	 *                  contain polygons and/or lines.
	 * @param viewPoint the viewpoint from which visibility is computed. If the
	 *                  input if polygonal, the viewpoint may lie outside the
	 *                  polygon.
	 * @return a polygon representing the visible region from {@code viewPoint}
	 * @since 1.4.0
	 * @see #visibilityPolygon(PShape, Collection)
	 */
	public static PShape visibilityPolygon(PShape obstacles, PVector viewPoint) {
		var g = fromPShape(obstacles);
		var p = PGS.pointFromPVector(viewPoint);

		VisibilityPolygon vp = new VisibilityPolygon();
		vp.addGeometry(g);

		/*
		 * Skip adding envelope only when viewpoint is in a polygon.
		 */
		var isovist = vp.getIsovist(p.getCoordinate(), (g instanceof Polygonal) ? !g.contains(p) : true);
		return toPShape(isovist);
	}

	/**
	 * Computes a visibility polygon / isovist, the area visible from a set of given
	 * points in space, considering occlusions caused by obstacles. In this case,
	 * obstacles comprise the line segments of input shape.
	 * 
	 * @param obstacles  shape representing obstacles, which may have any manner of
	 *                   polygon and line geometries.
	 * @param viewPoints viewpoints from which to compute visibility. If the input
	 *                   if polygonal, viewpoints may lie outside the polygon.
	 * @return a polygonal shape representing the visibility polygon (possibly a
	 *         GROUP shape of disjoint visibility polygons).
	 * @since 1.4.0
	 * @see #visibilityPolygon(PShape, PVector)
	 */
	public static PShape visibilityPolygon(PShape obstacles, Collection<PVector> viewPoints) {
		VisibilityPolygon vp = new VisibilityPolygon();
		vp.addGeometry(fromPShape(obstacles));
		return toPShape(vp.getIsovist(new CoordinateList(PGS.toCoords(viewPoints)), true));
	}

	/**
	 * Computes an interior viewpoint from which approximately the specified
	 * proportion of a polygon is visible.
	 * <p>
	 * A ratio of {@code 0} seeks a minimum-visibility viewpoint; a ratio of
	 * {@code 1} seeks a maximum-visibility viewpoint. If the requested ratio is
	 * unattainable, the closest available visibility ratio is returned.
	 *
	 * @param shape       polygonal shape
	 * @param targetRatio desired visible-area ratio in {@code [0, 1]}
	 * @return a viewpoint approximating the requested visibility ratio
	 * @since 2.3
	 */
	public static PVector visibilityPoint(PShape shape, double targetRatio) {
		return visibilityPoint(shape, targetRatio, Double.NaN);
	}

	/**
	 * Computes an interior viewpoint from which approximately the specified
	 * proportion of a polygon is visible.
	 *
	 * @param shape       polygonal shape
	 * @param targetRatio desired visible-area ratio in {@code [0, 1]}
	 * @param tolerance   positive spatial search tolerance; use {@code NaN} for the
	 *                    default scale-dependent tolerance
	 * @return a viewpoint approximating the requested visibility ratio
	 * @since 2.3
	 * @see #visibilityPoint(PShape, double)
	 */
	public static PVector visibilityPoint(PShape shape, double targetRatio, double tolerance) {
		if (!(targetRatio >= 0 && targetRatio <= 1) || !Double.isFinite(targetRatio)) {
			throw new IllegalArgumentException("Target ratio must be in [0, 1].");
		}

		Geometry g = fromPShape(shape);

		if (!(g instanceof Polygonal) || g.isEmpty()) {
			throw new IllegalArgumentException("Expected a non-empty polygonal shape.");
		}
		if (!Double.isNaN(tolerance) && (!(tolerance > 0) || !Double.isFinite(tolerance))) {
			throw new IllegalArgumentException("Tolerance must be positive and finite.");
		}

		Coordinate bestPoint = null;
		double bestError = Double.POSITIVE_INFINITY;

		for (int i = 0; i < g.getNumGeometries(); i++) {
			Polygon polygon = (Polygon) g.getGeometryN(i);

			if (!(polygon.getArea() > 0)) {
				continue;
			}
			PreparedVisibilityPolygon visibility = new PreparedVisibilityPolygon(polygon);

			Coordinate point = Double.isNaN(tolerance) ? visibility.getVisibilityPoint(targetRatio) : visibility.getVisibilityPoint(targetRatio, tolerance);

			double ratio = visibility.getVisibilityRatio(point);
			double error = Math.abs(ratio - targetRatio);

			if (error < bestError) {
				bestError = error;
				bestPoint = point;
			}
		}

		if (bestPoint == null) {
			throw new IllegalArgumentException("No valid interior viewpoint found.");
		}

		return new PVector((float) bestPoint.x, (float) bestPoint.y);
	}

}
