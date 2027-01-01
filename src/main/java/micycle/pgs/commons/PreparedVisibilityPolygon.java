package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.SplittableRandom;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.LineSegment;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.triangulate.polygon.ConstrainedDelaunayTriangulator;

import com.github.micycle1.geoblitz.HPRtreeX;
import com.github.micycle1.geoblitz.HPRtreeX.ItemVisitor;

/**
 * Prepares a polygon for repeated visibility-area queries and viewpoint
 * optimisation.
 * <p>
 * Visibility is evaluated by triangular expansion over a constrained Delaunay
 * triangulation. Visible area is accumulated directly from visible boundary
 * segments without constructing visibility polygons or intersection
 * coordinates.
 * <p>
 * Supports concave polygons and polygons containing holes. The input polygon
 * must not be modified after preparation.
 * <p>
 * Instances are not thread-safe.
 *
 * @author Michael Carleton
 */
public final class PreparedVisibilityPolygon {

	private static final int SAMPLES = 64;
	private static final int STARTS = 4;
	private static final int MAX_ITERATIONS = 64;

	private static final double RATIO_EPSILON = 1e-9;

	private static final double D = Math.sqrt(0.5);

	private static final double[] DX = { 1, D, 0, -D, -1, -D, 0, D };
	private static final double[] DY = { 0, D, 1, D, 0, -D, -1, -D };

	private final Polygon polygon;
	private final double totalArea;
	private final double extent;
	private final boolean convex;

	private final HPRtreeX<Edge> index = new HPRtreeX<>();
	private final Envelope queryEnvelope = new Envelope();

	private final Edge[] triangles;

	/*
	 * Reusable triangular expansion stack.
	 */
	private final Edge[] edgeStack;
	private final Coordinate[] lowerStack;
	private final Coordinate[] upperStack;

	private int stackSize;

	/*
	 * Reusable query state.
	 */
	private final Coordinate p = new Coordinate();

	private Edge containingTriangle;
	private Edge containingEdge;

	private final ItemVisitor<Edge> visitor = this::locateTriangle;

	/*
	 * Lazily evaluated optimisation candidates, shared between minimum and maximum
	 * visibility searches.
	 */
	private List<Sample> samples;
	private Sample centroidSample;
	private Sample interiorSample;

	/**
	 * Prepares a polygon for repeated visibility queries.
	 *
	 * @param polygon a valid, non-empty polygon, possibly containing holes
	 */
	public PreparedVisibilityPolygon(Polygon polygon) {
		this.polygon = polygon;
		totalArea = polygon.getArea();

		if (!(totalArea > 0) || !Double.isFinite(totalArea)) {
			throw new IllegalArgumentException("Polygon must have positive, finite area.");
		}

		Envelope env = polygon.getEnvelopeInternal();
		extent = Math.max(env.getWidth(), env.getHeight());

		convex = polygon.getNumInteriorRing() == 0 && isConvex(polygon);

		Geometry mesh = ConstrainedDelaunayTriangulator.triangulate(polygon);

		int n = mesh.getNumGeometries();

		triangles = new Edge[n];

		edgeStack = new Edge[n + 4];
		lowerStack = new Coordinate[n + 4];
		upperStack = new Coordinate[n + 4];

		buildMesh(mesh);
	}

	/**
	 * Constructs a directed half-edge representation of the triangulation, with
	 * triangles oriented counter-clockwise.
	 */
	private void buildMesh(Geometry mesh) {
		Map<LineSegment, Edge> edges = new HashMap<>();

		for (int i = 0; i < triangles.length; i++) {
			Geometry triangle = mesh.getGeometryN(i);

			Coordinate[] coordinates = triangle.getCoordinates();

			Coordinate a = coordinates[0];
			Coordinate b = coordinates[1];
			Coordinate c = coordinates[2];

			if (Orientation.index(a, b, c) < 0) {
				Coordinate tmp = b;
				b = c;
				c = tmp;
			}

			Edge ab = new Edge(a, b);
			Edge bc = new Edge(b, c);
			Edge ca = new Edge(c, a);

			ab.next = bc;
			bc.next = ca;
			ca.next = ab;

			connect(ab, edges);
			connect(bc, edges);
			connect(ca, edges);

			triangles[i] = ab;

			index.insert(triangle.getEnvelopeInternal(), ab);
		}

		index.build();
	}

	/**
	 * Pairs the two directed edges of an internal triangulation edge. Boundary
	 * edges remain unpaired.
	 */
	private static void connect(Edge edge, Map<LineSegment, Edge> edges) {
		LineSegment key = new LineSegment(edge.a, edge.b);
		key.normalize();

		Edge twin = edges.remove(key);

		if (twin == null) {
			edges.put(key, edge);
		} else {
			edge.twin = twin;
			twin.twin = edge;
		}
	}

	// -------------------------------------------------------------------------
	// Visibility queries
	// -------------------------------------------------------------------------

	/**
	 * Computes the area visible from a given viewpoint.
	 *
	 * @param viewpoint interior viewpoint
	 * @return visible area, or NaN if the viewpoint is not strictly inside the
	 *         polygon
	 */
	public double getVisibilityArea(Coordinate viewpoint) {
		return getVisibilityArea(viewpoint.x, viewpoint.y);
	}

	/**
	 * Computes the area visible from a given viewpoint.
	 *
	 * @param x viewpoint x-coordinate
	 * @param y viewpoint y-coordinate
	 * @return visible area, or NaN if the viewpoint is not strictly inside the
	 *         polygon
	 */
	public double getVisibilityArea(double x, double y) {
		return getVisibilityArea(x, y, Double.POSITIVE_INFINITY);
	}

	/**
	 * Computes the proportion of the polygon visible from a given viewpoint.
	 *
	 * @param viewpoint interior viewpoint
	 * @return visibility ratio in [0,1], or NaN for an invalid viewpoint
	 */
	public double getVisibilityRatio(Coordinate viewpoint) {
		return getVisibilityRatio(viewpoint.x, viewpoint.y);
	}

	/**
	 * Computes the proportion of the polygon visible from a given viewpoint.
	 *
	 * @param x viewpoint x-coordinate
	 * @param y viewpoint y-coordinate
	 * @return visibility ratio in [0,1], or NaN for an invalid viewpoint
	 */
	public double getVisibilityRatio(double x, double y) {
		return getVisibilityArea(x, y) / totalArea;
	}

	/**
	 * Finds an interior viewpoint from which approximately the specified proportion
	 * of the polygon is visible.
	 * <p>
	 * If the requested visibility ratio is unattainable, the method seeks the
	 * closest achievable ratio.
	 * <p>
	 * A target ratio of 0 is equivalent to minimum visibility, whilst a target
	 * ratio of 1 is equivalent to maximum visibility.
	 *
	 * @param targetRatio desired proportion of the polygon visible, in [0,1]
	 * @return a viewpoint approximating the requested visibility ratio
	 * @see #getMinimumVisibilityPoint()
	 * @see #getMaximumVisibilityPoint()
	 * @see #getVisibilityRatio(Coordinate)
	 */
	public Coordinate getVisibilityPoint(double targetRatio) {
		return getVisibilityPoint(targetRatio, extent * 1e-4);
	}

	/**
	 * Finds an interior viewpoint from which approximately the specified proportion
	 * of the polygon is visible.
	 * <p>
	 * If the requested visibility ratio is unattainable, the method seeks the
	 * closest achievable ratio.
	 *
	 * @param targetRatio desired proportion of the polygon visible, in [0,1]
	 * @param tolerance   positive spatial search tolerance
	 * @return a viewpoint approximating the requested visibility ratio
	 * @see #getVisibilityPoint(double)
	 */
	public Coordinate getVisibilityPoint(double targetRatio, double tolerance) {
		return optimise(targetRatio, tolerance);
	}

	/**
	 * Computes visible area, optionally terminating expansion early when the
	 * accumulated area reaches the specified upper bound.
	 * <p>
	 * During minimisation, such a viewpoint cannot improve the current solution.
	 *
	 * @param limit exclusive upper bound on the required visible area
	 * @return visible area, or NaN if invalid or terminated early
	 */
	private double getVisibilityArea(double x, double y, double limit) {
		if (!Double.isFinite(x) || !Double.isFinite(y)) {
			return Double.NaN;
		}

		p.x = x;
		p.y = y;

		containingTriangle = null;
		containingEdge = null;

		queryEnvelope.init(x, x, y, y);
		index.query(queryEnvelope, visitor);

		if (containingTriangle == null) {
			return Double.NaN;
		}

		if (convex) {
			return totalArea < limit ? totalArea : Double.NaN;
		}

		stackSize = 0;

		if (containingEdge == null) {
			/*
			 * Viewpoint lies strictly inside a single triangle.
			 */
			Edge e = containingTriangle;

			push(e);
			push(e.next);
			push(e.next.next);
		} else {
			/*
			 * Viewpoint lies exactly on an internal diagonal. Start from both incident
			 * triangles, excluding their shared edge.
			 */
			Edge e = containingEdge;
			Edge t = e.twin;

			push(e.next);
			push(e.next.next);

			push(t.next);
			push(t.next.next);
		}

		double area2 = 0;
		double limit2 = 2 * limit;

		while (stackSize > 0) {
			int i = --stackSize;

			Edge edge = edgeStack[i];
			Coordinate lower = lowerStack[i];
			Coordinate upper = upperStack[i];

			if (edge.twin == null) {
				/*
				 * Polygon boundary reached.
				 */
				area2 += visibleArea2(edge, lower, upper);

				if (area2 >= limit2) {
					return Double.NaN;
				}

				continue;
			}

			/*
			 * Cross the portal into the adjacent triangle.
			 *
			 * c / \ / \ a-----b \ / \ / p
			 */
			Edge ac = edge.twin.next;
			Edge cb = ac.next;

			Coordinate c = ac.b;

			if (Orientation.index(p, lower, c) <= 0) {
				/*
				 * c lies clockwise of the visibility cone.
				 */
				push(cb, lower, upper);

			} else if (Orientation.index(p, c, upper) <= 0) {
				/*
				 * c lies counter-clockwise of the visibility cone.
				 */
				push(ac, lower, upper);

			} else {
				/*
				 * c splits the visibility cone.
				 */
				push(ac, lower, c);
				push(cb, c, upper);
			}
		}

		double area = area2 * 0.5;

		/*
		 * Reject numerical failures rather than allowing them to become attractive
		 * optimisation candidates.
		 */
		if (!(area > 0) || !Double.isFinite(area) || area > totalArea * (1 + 1e-9)) {
			return Double.NaN;
		}

		return Math.min(area, totalArea);
	}

	/**
	 * HPRtreeX visitor locating the triangle containing p.
	 *
	 * @return false once the containing triangle is found (terminating traversal);
	 *         true to continue searching
	 */
	private boolean locateTriangle(Edge triangle) {
		Edge e = triangle;
		Edge onEdge = null;

		for (int i = 0; i < 3; i++) {
			int side = Orientation.index(e.a, e.b, p);

			if (side < 0) {
				return true;
			}

			if (side == 0) {
				/*
				 * Reject polygon boundary points and vertices. Internal triangulation diagonals
				 * are permitted.
				 */
				if (e.twin == null || onEdge != null) {
					return true;
				}

				onEdge = e;
			}

			e = e.next;
		}

		containingTriangle = triangle;
		containingEdge = onEdge;

		return false;
	}

	private void push(Edge edge) {
		push(edge, edge.a, edge.b);
	}

	private void push(Edge edge, Coordinate lower, Coordinate upper) {
		edgeStack[stackSize] = edge;
		lowerStack[stackSize] = lower;
		upperStack[stackSize] = upper;

		stackSize++;
	}

	/**
	 * Returns twice the visible area contributed by a boundary edge, clipped to the
	 * current visibility cone.
	 */
	private double visibleArea2(Edge edge, Coordinate lower, Coordinate upper) {
		Coordinate a = edge.a;
		Coordinate b = edge.b;

		double cross = cross(a, b);

		if (cross <= 0) {
			return 0;
		}

		/*
		 * Entire edge is visible (common case).
		 */
		if (a.equals2D(lower) && b.equals2D(upper)) {
			return cross;
		}

		double t0 = a.equals2D(lower) ? 0 : intersectionFraction(a, b, lower);
		double t1 = b.equals2D(upper) ? 1 : intersectionFraction(a, b, upper);

		return cross * Math.max(0, t1 - t0);
	}

	/**
	 * Computes the parameter t at which the ray p -> direction intersects a +
	 * t(b-a). No intersection coordinate is constructed.
	 */
	private double intersectionFraction(Coordinate a, Coordinate b, Coordinate direction) {
		double u = cross(a, direction);
		double v = cross(direction, b);

		double denominator = u + v;

		if (!(denominator > 0)) {
			return Double.NaN;
		}

		double t = u / denominator;

		return Math.max(0, Math.min(1, t));
	}

	/**
	 * Cross product (a-p) x (b-p).
	 */
	private double cross(Coordinate a, Coordinate b) {
		return (a.x - p.x) * (b.y - p.y) - (a.y - p.y) * (b.x - p.x);
	}

	// -------------------------------------------------------------------------
	// Viewpoint optimisation
	// -------------------------------------------------------------------------

	/**
	 * Finds an interior viewpoint approximately maximising the visible area of the
	 * polygon.
	 *
	 * @return a viewpoint of approximately maximum visibility
	 */
	public Coordinate getMaximumVisibilityPoint() {
		return getMaximumVisibilityPoint(extent * 1e-4);
	}

	/**
	 * Finds an interior viewpoint approximately maximising the visible area of the
	 * polygon.
	 *
	 * @param tolerance positive spatial search tolerance
	 * @return a viewpoint of approximately maximum visibility
	 */
	public Coordinate getMaximumVisibilityPoint(double tolerance) {
		return optimise(1, tolerance);
	}

	/**
	 * Finds an interior viewpoint approximately minimising the visible area of the
	 * polygon.
	 *
	 * @return a viewpoint of approximately minimum visibility
	 */
	public Coordinate getMinimumVisibilityPoint() {
		return getMinimumVisibilityPoint(extent * 1e-4);
	}

	/**
	 * Finds an interior viewpoint approximately minimising the visible area of the
	 * polygon.
	 * <p>
	 * The infimum of the visible area may occur in the limit as the viewpoint
	 * approaches the polygon boundary.
	 *
	 * @param tolerance positive spatial search tolerance
	 * @return a viewpoint of approximately minimum visibility
	 */
	public Coordinate getMinimumVisibilityPoint(double tolerance) {
		return optimise(0, tolerance);
	}

	/**
	 * Shared multistart optimisation procedure. Minimises the absolute difference
	 * between visible area and the specified target area.
	 */
	private Coordinate optimise(double targetRatio, double tolerance) {
		if (!(targetRatio >= 0 && targetRatio <= 1)) {
			throw new IllegalArgumentException("Target ratio must be in [0,1].");
		}

		if (!(tolerance > 0) || !Double.isFinite(tolerance)) {
			throw new IllegalArgumentException("Tolerance must be positive and finite.");
		}

		/*
		 * Every interior point of a convex polygon has identical visibility.
		 */
		if (convex) {
			return polygon.getCentroid().getCoordinate();
		}

		double targetArea = targetRatio * totalArea;
		double epsilon = totalArea * RATIO_EPSILON;

		/*
		 * Try inexpensive, geometrically meaningful candidates before generating the
		 * complete sample set.
		 */
		if (centroidSample == null) {
			centroidSample = evaluate(polygon.getCentroid().getCoordinate());
		}

		if (Math.abs(centroidSample.area - targetArea) <= epsilon) {
			return centroidSample.coordinate();
		}

		if (interiorSample == null) {
			interiorSample = evaluate(polygon.getInteriorPoint().getCoordinate());
		}

		if (Math.abs(interiorSample.area - targetArea) <= epsilon) {
			return interiorSample.coordinate();
		}

		/*
		 * Initial samples are evaluated once and reused between searches.
		 */
		if (samples == null) {
			samples = generateSamples();
		}

		List<Sample> candidates = new ArrayList<>(samples);

		/*
		 * Restricted viewpoints frequently occur near corners and within narrow
		 * extremities. Include these for targets below full visibility.
		 */
		if (targetRatio < 1) {
			addBoundarySamples(candidates, tolerance);
		}

		if (candidates.isEmpty()) {
			throw new IllegalStateException("Could not find a valid interior viewpoint.");
		}

		/*
		 * Rank candidates by absolute deviation from the target area.
		 */
		candidates.sort(Comparator.comparingDouble(s -> Math.abs(s.area - targetArea)));

		Sample best = candidates.get(0);
		double bestError = Math.abs(best.area - targetArea);

		if (bestError <= epsilon) {
			return best.coordinate();
		}

		/*
		 * Select spatially distinct starting points to reduce repeated convergence to
		 * the same local extremum.
		 */
		List<Sample> starts = new ArrayList<>(STARTS);

		double separation = extent * 0.075;
		double separation2 = separation * separation;

		for (Sample candidate : candidates) {
			boolean distinct = true;

			for (Sample start : starts) {
				double dx = start.x - candidate.x;
				double dy = start.y - candidate.y;

				if (dx * dx + dy * dy < separation2) {
					distinct = false;
					break;
				}
			}

			if (distinct) {
				starts.add(candidate);
			}

			if (starts.size() == STARTS) {
				break;
			}
		}

		/*
		 * Refine each selected candidate.
		 */
		for (Sample start : starts) {
			Sample result = refine(start, tolerance, targetArea);

			double error = Math.abs(result.area - targetArea);

			if (error < bestError) {
				best = result;
				bestError = error;
			}

			if (bestError <= epsilon) {
				break;
			}
		}

		return best.coordinate();
	}

	/**
	 * Generates deterministic initial candidates shared by both optimisation
	 * objectives.
	 */
	private List<Sample> generateSamples() {
		List<Sample> candidates = new ArrayList<>(2 * SAMPLES + 2);

		if (centroidSample.area > 0) {
			candidates.add(centroidSample);
		}

		if (interiorSample.area > 0) {
			candidates.add(interiorSample);
		}

		/*
		 * Triangle centroids for small triangulations.
		 */
		if (triangles.length <= SAMPLES) {
			for (Edge e : triangles) {
				Coordinate a = e.a;
				Coordinate b = e.b;
				Coordinate c = e.next.b;

				addSample(candidates, (a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3);
			}
		}

		/*
		 * Stratified, area-weighted triangle sampling.
		 *
		 * Unlike envelope-based random sampling, this works efficiently for thin,
		 * concave and perforated polygons.
		 */
		SplittableRandom random = new SplittableRandom(0);

		double cumulativeArea = 0;
		double interval = totalArea / SAMPLES;

		int sampleIndex = 0;

		for (Edge e : triangles) {
			Coordinate a = e.a;
			Coordinate b = e.b;
			Coordinate c = e.next.b;

			cumulativeArea += triangleArea(a, b, c);

			while (sampleIndex < SAMPLES && (sampleIndex + 0.5) * interval < cumulativeArea) {
				double u = random.nextDouble();
				double v = random.nextDouble();

				/*
				 * Uniform barycentric sampling.
				 */
				if (u + v > 1) {
					u = 1 - u;
					v = 1 - v;
				}

				double x = a.x + u * (b.x - a.x) + v * (c.x - a.x);
				double y = a.y + u * (b.y - a.y) + v * (c.y - a.y);

				addSample(candidates, x, y);

				sampleIndex++;
			}
		}

		return candidates;
	}

	/**
	 * Generates additional candidates near polygon boundary vertices.
	 * <p>
	 * Each candidate is displaced towards the interior of an incident triangle,
	 * ensuring that the displacement is geometrically appropriate even at reflex
	 * vertices and hole boundaries.
	 */
	private void addBoundarySamples(List<Sample> candidates, double tolerance) {
		int n = polygon.getNumPoints() - polygon.getNumInteriorRing() - 1;

		/*
		 * Limit the number of additional visibility evaluations for complex polygons.
		 */
		double interval = Math.max(1.0, (double) n / SAMPLES);

		int boundaryIndex = 0;
		double nextSample = 0;

		for (Edge triangle : triangles) {
			Edge e = triangle;

			for (int i = 0; i < 3; i++) {
				if (e.twin == null && boundaryIndex++ >= nextSample) {
					Coordinate a = e.a;
					Coordinate b = e.b;
					Coordinate c = e.next.b;

					/*
					 * Direction from a towards the midpoint of the opposite triangle edge.
					 */
					double dx = ((b.x - a.x) + (c.x - a.x)) * 0.5;
					double dy = ((b.y - a.y) + (c.y - a.y)) * 0.5;

					double length = Math.sqrt(dx * dx + dy * dy);

					if (length > 0) {
						double t = Math.min(0.05, tolerance / length);

						addSample(candidates, a.x + t * dx, a.y + t * dy);
					}

					nextSample += interval;
				}

				e = e.next;
			}
		}
	}

	/**
	 * Eight-direction adaptive pattern search minimising the absolute deviation
	 * from the target visible area.
	 */
	private Sample refine(Sample start, double tolerance, double targetArea) {
		double x = start.x;
		double y = start.y;
		double area = start.area;

		double error = Math.abs(area - targetArea);
		double epsilon = totalArea * RATIO_EPSILON;

		double step = extent * 0.05;

		int direction = 0;

		for (int iteration = 0; iteration < MAX_ITERATIONS && step > tolerance; iteration++) {
			double bestX = x;
			double bestY = y;
			double bestArea = area;
			double bestError = error;

			int bestDirection = -1;

			for (int i = 0; i < 8; i++) {
				int d = (direction + i) & 7;

				double px = x + step * DX[d];
				double py = y + step * DY[d];

				/*
				 * Once the accumulated visible area exceeds the target area plus the current
				 * best error, the candidate cannot improve the solution.
				 */
				double limit = targetArea + bestError;

				double candidateArea = getVisibilityArea(px, py, limit);
				double candidateError = Math.abs(candidateArea - targetArea);

				/*
				 * NaN naturally fails the comparison, excluding invalid viewpoints and
				 * early-terminated evaluations.
				 */
				if (candidateError < bestError) {
					bestX = px;
					bestY = py;
					bestArea = candidateArea;
					bestError = candidateError;
					bestDirection = d;

					if (bestError <= epsilon) {
						return new Sample(bestX, bestY, bestArea);
					}
				}
			}

			if (bestDirection == -1) {
				step *= 0.5;
			} else {
				x = bestX;
				y = bestY;
				area = bestArea;
				error = bestError;

				direction = bestDirection;
			}
		}

		return new Sample(x, y, area);
	}

	private Sample evaluate(Coordinate point) {
		return new Sample(point.x, point.y, getVisibilityArea(point));
	}

	private void addSample(List<Sample> candidates, double x, double y) {
		double area = getVisibilityArea(x, y);

		if (area > 0) {
			candidates.add(new Sample(x, y, area));
		}
	}

	private static double triangleArea(Coordinate a, Coordinate b, Coordinate c) {
		return 0.5 * Math.abs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x));
	}

	/**
	 * Tests convexity in linear time.
	 */
	private static boolean isConvex(Polygon polygon) {
		Coordinate[] ring = polygon.getExteriorRing().getCoordinates();

		int n = ring.length - 1;
		int orientation = 0;

		Coordinate previous = ring[0];
		Coordinate current = null;
		Coordinate second = null;

		for (int i = 1; i <= n; i++) {
			Coordinate next = ring[i];

			if (current == null) {
				if (!next.equals2D(previous)) {
					current = next;
					second = next;
				}
				continue;
			}

			if (next.equals2D(current)) {
				continue;
			}

			int turn = Orientation.index(previous, current, next);

			if (turn != 0) {
				if (orientation != 0 && turn != orientation) {
					return false;
				}

				orientation = turn;
			}

			previous = current;
			current = next;
		}

		if (current == null || orientation == 0) {
			return false;
		}

		int turn = Orientation.index(previous, current, second);

		return turn == 0 || turn == orientation;
	}

	/**
	 * Directed triangulation half-edge.
	 */
	private static final class Edge {

		final Coordinate a;
		final Coordinate b;

		Edge next;
		Edge twin;

		Edge(Coordinate a, Coordinate b) {
			this.a = a;
			this.b = b;
		}
	}

	/**
	 * Evaluated optimisation candidate.
	 */
	private static final class Sample {

		final double x;
		final double y;
		final double area;

		Sample(double x, double y, double area) {
			this.x = x;
			this.y = y;
			this.area = area;
		}

		Coordinate coordinate() {
			return new Coordinate(x, y);
		}
	}
}