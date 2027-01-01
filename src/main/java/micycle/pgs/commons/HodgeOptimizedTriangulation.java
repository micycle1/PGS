package micycle.pgs.commons;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collection;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Consumer;
import java.util.stream.IntStream;
import java.util.stream.Stream;

import org.locationtech.jts.algorithm.ConvexHull;
import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.coverage.CoverageUnion;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateArrays;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.geom.util.PolygonExtracter;
import org.locationtech.jts.operation.valid.IsSimpleOp;
import org.tinfour.common.IConstraint;
import org.tinfour.common.IIncrementalTin;
import org.tinfour.common.PolygonConstraint;
import org.tinfour.common.Vertex;
import org.tinfour.standard.IncrementalTin;
import org.tinfour.utils.HilbertSort;
import org.tinfour.utils.TriangleCollector;

import micycle.pgs.PGS_Conversion;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * Generates polygonal meshes that are the orthogonal duals of optimised
 * triangulations.
 * <p>
 * Every vertex of a triangulation is given a scalar weight, so that its dual is
 * a power diagram, rather than a Voronoi diagram. Positions and weights are
 * then optimised to minimise a <b>pseudo-barrier</b> energy, under which each
 * triangulation edge and its (perpendicular) dual edge tend to cross near their
 * midpoints, and to have balanced lengths. This is a normalised variant of the
 * energy of <i>Hodge-Optimized Triangulations</i> (HOT) that, unlike the
 * original, cannot be lowered by collapsing edges or by extreme weights.
 * <p>
 * When the triangulation is to be preserved, only the weights are optimised,
 * and the original <b>&#8902;<sup>2</sup>-HOT<sub>2,2</sub></b> energy is used
 * instead. This draws dual vertices towards the centres of their triangles, and
 * is better at removing short dual edges here, since the pseudo-barrier is
 * dominated by obtuse triangles that weights alone cannot improve. Its weights
 * can't diverge, because the triangulation is kept regular.
 * <p>
 * All computation is done in normalised coordinates, in which the vertices have
 * a mean spacing of ~1. This gives positions (a length) and weights (a squared
 * length) comparable scales, so both are optimised together with L-BFGS.
 * <p>
 * Based on <i>HOT: Hodge-Optimized Triangulations</i>, Mullen et al. (2011),
 * and <i>Not So HOT Triangulations</i>, Mitchell et al.
 *
 * @author Michael Carleton
 */
public final class HodgeOptimizedTriangulation {

	/** Tolerance (normalised units) of the orientation and regularity tests. */
	private static final double EPS = 1e-10;
	/** Triangles smaller than this (normalised units) are treated as slivers. */
	private static final double MIN_AREA = 1e-6;
	/** Faces narrower than this (normalised units) are discarded. */
	private static final double MIN_WIDTH = 1e-6;
	/** Sites closer than this (normalised units) are merged. */
	private static final double MERGE_DISTANCE = 1e-3;
	/** Furthest that any vertex may move during one iteration. */
	private static final double MAX_MOVE = 0.25;
	/** Relaxations of generated vertices, which should be uniform. */
	private static final int SHAPE_RELAXATIONS = 100;
	/** Relaxations of given vertices, whose density should roughly persist. */
	private static final int POINT_RELAXATIONS = 20;
	/** Lengthens the steps of Lloyd's algorithm, so that it converges faster. */
	private static final double OVER_RELAXATION = 1.8;
	private static final int LBFGS_MEMORY = 7;
	private static final double CONVERGENCE = 1e-7;
	/**
	 * Softness of the pseudo-barrier, relative to edge length. Smaller values more
	 * strongly penalise circumcentres that are outside their triangle.
	 */
	private static final double SOFTNESS = 0.2;
	/**
	 * Limit on the difference between the weights of adjacent vertices, relative to
	 * their squared distance. The midpoint of an edge leaves it at 1.
	 */
	private static final double MAX_WEIGHT_DIFFERENCE = 0.95;
	/** Boundary vertices turning by more than this are preserved. */
	private static final double CORNER_ANGLE = Math.toRadians(35);

	/** Moves freely. */
	private static final byte FREE = 0;
	/** Moves along the domain boundary. */
	private static final byte SLIDING = 1;
	/** Does not move. */
	private static final byte FIXED = 2;

	private static final GeometryFactory FACTORY = new GeometryFactory(); // floating precision

	private final Geometry domain;
	private final IndexedPointInAreaLocator locator;
	private final double originX, originY, scale; // world = origin + scale * normalised
	/** Rings of the domain boundary, in normalised coordinates. */
	private final List<Path> paths = new ArrayList<>();

	private int n;
	private double[] x, y, w;
	private byte[] type;
	/** Boundary path of each sliding vertex, and its distance along that path. */
	private Path[] path;
	private double[] param;

	/**
	 * Half-edge mesh. Half-edge <code>e</code> runs from vertex <code>tri[e]</code>
	 * to <code>tri[next(e)]</code>, and <code>e/3</code> is its (CCW) triangle.
	 */
	private int[] tri;
	/** Opposite half-edges, or -1 for those on the mesh boundary. */
	private int[] twin;

	/**
	 * Whether vertex positions and connectivity are preserved, so that only weights
	 * are optimised (using the &#8902;<sup>2</sup>-HOT energy).
	 */
	private boolean weightsOnly = false;
	/**
	 * Whether the mesh is constrained to the outline formed by boundary vertices.
	 */
	private boolean constrained = false;
	/** Strength of the preference for edges of unit length. */
	private double sizing = 0;
	/**
	 * Triangles excluded from the energy, or null if there are none. Only used when
	 * connectivity is preserved.
	 */
	private boolean[] ignored;
	/**
	 * For each vertex, the edges whose constraints depend on its weight. Only used
	 * when connectivity is preserved; see {@link #projectWeights()}.
	 */
	private int[][] dependents;
	/** Energy gradient; 3 values per vertex, laid out like {@link #state()}. */
	private double[] gradient;

	private HodgeOptimizedTriangulation(Geometry domain, double spacing) {
		this.domain = FACTORY.createGeometry(domain);
		locator = new IndexedPointInAreaLocator(this.domain);
		final Coordinate centre = domain.getEnvelopeInternal().centre();
		originX = centre.x;
		originY = centre.y;
		scale = spacing;
		for (Object part : PolygonExtracter.getPolygons(this.domain)) {
			final Polygon polygon = (Polygon) part;
			addPath(polygon.getExteriorRing(), true);
			for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
				addPath(polygon.getInteriorRingN(i), false);
			}
		}
	}

	/** Orients shells CCW and holes CW, so that the domain is on the left. */
	private void addPath(LinearRing ring, boolean shell) {
		if (ring.getLength() > 0) {
			final Coordinate[] coords = ring.getCoordinates().clone();
			if (Orientation.isCCWArea(coords) != shell) {
				CoordinateArrays.reverse(coords);
			}
			paths.add(new Path(coords));
		}
	}

	/**
	 * Optimises the weights of an existing triangulation. Vertex positions and
	 * triangle connectivity are preserved, except that interior edges which do not
	 * satisfy the Delaunay criterion (such as line constraints) are first flipped.
	 *
	 * @param tin        triangulation; not modified
	 * @param iterations maximum number of optimisation iterations
	 * @return GROUP shape of dual faces, covering the domain of the triangulation
	 */
	public static PShape fromTin(IIncrementalTin tin, int iterations) {
		if (!tin.isBootstrapped()) {
			return new PShape(PConstants.GROUP);
		}
		final List<Vertex[]> triangles = new ArrayList<>();
		final Consumer<Vertex[]> collector = t -> {
			if (Math.abs(cross(t[0].x, t[0].y, t[1].x, t[1].y, t[2].x, t[2].y)) > 0) {
				triangles.add(t.clone());
			}
		};
		if (!tin.getConstraints().isEmpty()) {
			TriangleCollector.visitTrianglesConstrained(tin, collector);
		}
		if (triangles.isEmpty()) { // no constraints, or line constraints only
			TriangleCollector.visitTriangles(tin, collector);
		}
		if (triangles.isEmpty()) {
			return new PShape(PConstants.GROUP);
		}

		final Map<Vertex, Integer> indices = new HashMap<>();
		final int[] tri = new int[triangles.size() * 3];
		final Geometry[] polygons = new Geometry[triangles.size()];
		int e = 0;
		for (Vertex[] t : triangles) {
			final boolean ccw = cross(t[0].x, t[0].y, t[1].x, t[1].y, t[2].x, t[2].y) > 0;
			final Vertex[] ordered = ccw ? t : new Vertex[] { t[0], t[2], t[1] };
			final Coordinate[] ring = new Coordinate[4];
			for (int i = 0; i < 3; i++) {
				indices.putIfAbsent(ordered[i], indices.size());
				tri[e + i] = indices.get(ordered[i]);
				ring[i] = new Coordinate(ordered[i].x, ordered[i].y);
			}
			ring[3] = ring[0].copy();
			polygons[e / 3] = FACTORY.createPolygon(ring);
			e += 3;
		}

		final Geometry domain = CoverageUnion.union(polygons);
		final HodgeOptimizedTriangulation hot = new HodgeOptimizedTriangulation(domain, spacing(domain.getArea(), 0, indices.size()));
		final double[] x = new double[indices.size()];
		final double[] y = new double[indices.size()];
		indices.forEach((v, i) -> {
			x[i] = (v.x - hot.originX) / hot.scale;
			y[i] = (v.y - hot.originY) / hot.scale;
		});
		hot.setVertices(x, y);
		hot.setTriangles(tri);
		hot.weightsOnly = true;
		hot.optimise(iterations);
		return hot.dualFaces();
	}

	/**
	 * Optimises both the positions and weights of a set of points. Points on the
	 * convex hull stay on it, and those at its sharp corners do not move.
	 *
	 * @param points     initial vertices
	 * @param iterations maximum number of optimisation iterations
	 * @return GROUP shape of dual faces, covering the convex hull of the points
	 */
	public static PShape fromPoints(Collection<PVector> points, int iterations) {
		final Coordinate[] coords = points.stream().map(p -> new Coordinate(p.x, p.y)).toArray(Coordinate[]::new);
		final Geometry hull = new ConvexHull(coords, FACTORY).getConvexHull();
		if (!(hull.getArea() > 0)) {
			return new PShape(PConstants.GROUP);
		}
		final HodgeOptimizedTriangulation hot = new HodgeOptimizedTriangulation(hull, spacing(hull.getArea(), hull.getLength(), coords.length));
		final Path boundary = hot.paths.get(0);

		final Sites sites = hot.new Sites();
		for (double t : boundary.corners()) {
			sites.add(boundary.x(t), boundary.y(t), FIXED, null, 0);
		}
		for (Coordinate c : coords) {
			final double px = (c.x - hot.originX) / hot.scale;
			final double py = (c.y - hot.originY) / hot.scale;
			if (sites.isClear(px, py, MERGE_DISTANCE)) {
				final double t = boundary.project(px, py);
				if (length(boundary.x(t) - px, boundary.y(t) - py) < MERGE_DISTANCE) {
					sites.add(boundary.x(t), boundary.y(t), SLIDING, boundary, t);
				} else {
					sites.add(px, py, FREE, null, 0);
				}
			}
		}
		sites.apply();
		hot.relax(POINT_RELAXATIONS);
		hot.optimise(iterations);
		return hot.dualFaces();
	}

	/**
	 * Fills a polygonal shape with vertices, and optimises both their positions and
	 * weights.
	 *
	 * @param shape      polygonal shape; may have holes and/or multiple parts
	 * @param nPoints    approximate number of vertices
	 * @param iterations maximum number of optimisation iterations
	 * @param seed       random seed
	 * @return GROUP shape of dual faces, covering the shape
	 */
	public static PShape fromPolygon(PShape shape, int nPoints, int iterations, long seed) {
		final Geometry domain = PGS_Conversion.fromPShape(shape);
		if (!(domain.getArea() > 0)) {
			return new PShape(PConstants.GROUP);
		}
		final int target = Math.max(nPoints, 1);
		final HodgeOptimizedTriangulation hot = new HodgeOptimizedTriangulation(domain, spacing(domain.getArea(), domain.getLength(), target));

		final Sites sites = hot.new Sites();
		hot.paths.forEach(p -> p.sample(sites));

		// Dart throwing, with a minimum separation that shrinks as space runs out.
		final ShapeRandomPointSampler sampler = new ShapeRandomPointSampler(shape, seed);
		double separation = 0.8;
		int misses = 0;
		while (sites.size() < target) {
			final PVector p = sampler.getRandomPoint();
			final double px = (p.x - hot.originX) / hot.scale;
			final double py = (p.y - hot.originY) / hot.scale;
			if (sites.isClear(px, py, separation)) {
				sites.add(px, py, FREE, null, 0);
				misses = 0;
			} else if (++misses > 200) {
				separation *= 0.95;
				misses = 0;
				if (separation < MERGE_DISTANCE) {
					break;
				}
			}
		}
		sites.apply();
		hot.constrained = true;
		hot.relax(SHAPE_RELAXATIONS);
		hot.sizing = 1;
		hot.optimise(iterations);
		return hot.dualFaces();
	}

	/**
	 * Spacing at which n vertices fill a domain as a triangular lattice. Boundary
	 * vertices have half-cells, so are counted separately from interior ones:
	 * <code>n = area / (s&sup2;&radic;3/2) + perimeter / 2s</code>.
	 */
	private static double spacing(double area, double perimeter, int n) {
		final double k = Math.sqrt(3) / 2;
		final double b = perimeter * k / 2;
		final double s = (b + Math.sqrt(b * b + 4 * n * k * area)) / (2 * n * k);
		// limit the share of vertices spent on the boundary of a thin shape
		return Math.max(s, perimeter / (0.9 * n));
	}

	// ---------------------------------------------------------------- vertices

	private void setVertices(double[] x, double[] y) {
		n = x.length;
		this.x = x;
		this.y = y;
		w = new double[n];
		type = new byte[n];
		path = new Path[n];
		param = new double[n];
		gradient = new double[3 * n];
	}

	/** Accumulates the initial vertices, hashed by position. */
	private class Sites {
		private final List<double[]> positions = new ArrayList<>();
		private final List<Byte> types = new ArrayList<>();
		private final List<Path> paths = new ArrayList<>();
		private final Map<Long, List<double[]>> grid = new HashMap<>();

		int size() {
			return positions.size();
		}

		void add(double px, double py, byte type, Path path, double t) {
			final double[] p = { px, py, t };
			positions.add(p);
			types.add(type);
			paths.add(path);
			grid.computeIfAbsent(key((long) Math.floor(px), (long) Math.floor(py)), k -> new ArrayList<>()).add(p);
		}

		boolean isClear(double px, double py, double distance) {
			final long maxX = (long) Math.floor(px + distance);
			final long maxY = (long) Math.floor(py + distance);
			for (long i = (long) Math.floor(px - distance); i <= maxX; i++) {
				for (long j = (long) Math.floor(py - distance); j <= maxY; j++) {
					for (double[] p : grid.getOrDefault(key(i, j), List.of())) {
						if (length(p[0] - px, p[1] - py) < distance) {
							return false;
						}
					}
				}
			}
			return true;
		}

		void apply() {
			final List<Vertex> vertices = new ArrayList<>();
			for (double[] p : positions) {
				vertices.add(new Vertex(p[0], p[1], 0, vertices.size()));
			}
			new HilbertSort().sort(vertices); // consecutive vertices are close, so are faster to triangulate
			setVertices(vertices.stream().mapToDouble(v -> v.x).toArray(), vertices.stream().mapToDouble(v -> v.y).toArray());
			for (int i = 0; i < n; i++) {
				final int site = vertices.get(i).getIndex();
				type[i] = types.get(site);
				path[i] = paths.get(site);
				param[i] = positions.get(site)[2];
			}
		}
	}

	/**
	 * Packs a pair of 32-bit integers. The (invertible) multiplication spreads the
	 * bits, since <code>Long.hashCode()</code> would otherwise be just
	 * <code>a ^ b</code>, which collides heavily for neighbouring cells.
	 */
	private static long key(long a, long b) {
		return (a << 32 ^ (b & 0xffffffffL)) * 0x9e3779b97f4a7c15L;
	}

	/** A closed boundary ring, parameterised by distance. */
	private class Path {
		final double[] x, y;
		final double[] distance;
		final double length;

		Path(Coordinate[] ring) {
			final int m = ring.length;
			x = new double[m];
			y = new double[m];
			distance = new double[m];
			for (int i = 0; i < m; i++) {
				x[i] = (ring[i].x - originX) / scale;
				y[i] = (ring[i].y - originY) / scale;
				if (i > 0) {
					distance[i] = distance[i - 1] + length(x[i] - x[i - 1], y[i] - y[i - 1]);
				}
			}
			length = distance[m - 1];
		}

		/** Signed area enclosed by the path; positive if CCW. */
		double area() {
			double sum = 0;
			for (int i = 0; i < x.length - 1; i++) {
				sum += cross(x[0], y[0], x[i], y[i], x[i + 1], y[i + 1]);
			}
			return sum / 2;
		}

		private double wrap(double t) {
			t %= length;
			return t < 0 ? t + length : t;
		}

		/** Index of the segment that contains the given distance. */
		private int segment(double t) {
			final int i = Arrays.binarySearch(distance, t);
			return Math.min(i >= 0 ? i : -i - 2, x.length - 2);
		}

		private double interpolate(double[] v, double t) {
			t = wrap(t);
			final int i = segment(t);
			final double d = distance[i + 1] - distance[i];
			return d > 0 ? v[i] + (v[i + 1] - v[i]) * (t - distance[i]) / d : v[i];
		}

		double x(double t) {
			return interpolate(x, t);
		}

		double y(double t) {
			return interpolate(y, t);
		}

		/** Component of a vector along the path. */
		double tangential(double t, double vx, double vy) {
			final int i = segment(wrap(t));
			final double d = distance[i + 1] - distance[i];
			return d > 0 ? (vx * (x[i + 1] - x[i]) + vy * (y[i + 1] - y[i])) / d : 0;
		}

		/** Distance along the path of its closest point to p. */
		double project(double px, double py) {
			double best = Double.POSITIVE_INFINITY;
			double t = 0;
			for (int i = 0; i < x.length - 1; i++) {
				final double dx = x[i + 1] - x[i];
				final double dy = y[i + 1] - y[i];
				final double d2 = dx * dx + dy * dy;
				final double r = d2 > 0 ? Math.max(0, Math.min(1, ((px - x[i]) * dx + (py - y[i]) * dy) / d2)) : 0;
				final double d = length(x[i] + r * dx - px, y[i] + r * dy - py);
				if (d < best) {
					best = d;
					t = distance[i] + r * Math.sqrt(d2);
				}
			}
			return t;
		}

		/**
		 * Angle by which the path turns at a vertex, measured over a window, so that
		 * features smaller than the vertex spacing are ignored.
		 */
		private double turn(double t) {
			final double window = Math.min(0.5, length / 8);
			final double ax = x(t) - x(t - window);
			final double ay = y(t) - y(t - window);
			final double bx = x(t + window) - x(t);
			final double by = y(t + window) - y(t);
			return Math.abs(Math.atan2(ax * by - ay * bx, ax * bx + ay * by));
		}

		/** Sharpest vertices of the path that aren't too close together. */
		private double[] corners() {
			final double[] turns = IntStream.range(0, x.length - 1).mapToDouble(i -> turn(distance[i])).toArray();
			final List<Double> corners = new ArrayList<>();
			IntStream.range(0, turns.length).filter(i -> turns[i] > CORNER_ANGLE).boxed().sorted((a, b) -> Double.compare(turns[b], turns[a])).forEach(i -> {
				final boolean clear = corners.stream().allMatch(c -> {
					final double d = Math.abs(c - distance[i]);
					return Math.min(d, length - d) > 0.5;
				});
				if (clear) {
					corners.add(distance[i]);
				}
			});
			return corners.stream().mapToDouble(Double::doubleValue).sorted().toArray();
		}

		/** Samples the corners of the path, and evenly between them. */
		void sample(Sites sites) {
			final double[] corners = corners();
			final int spans = Math.max(corners.length, 1);
			final int minimum = (int) Math.ceil(3d / spans); // at least 3 vertices per ring
			for (int i = 0; i < spans; i++) {
				final double start = corners.length == 0 ? 0 : corners[i];
				final double end = i < spans - 1 ? corners[i + 1] : start + length - (corners.length == 0 ? 0 : corners[spans - 1] - corners[0]);
				final int m = Math.max(minimum, (int) Math.round(end - start));
				for (int j = 0; j < m; j++) {
					final double t = start + (end - start) * j / m;
					final byte type = j == 0 && corners.length > 0 ? FIXED : SLIDING;
					if (sites.isClear(x(t), y(t), MERGE_DISTANCE)) {
						sites.add(x(t), y(t), type, this, t);
					}
				}
			}
		}
	}

	/**
	 * Moves vertices that are close to an edge of the mesh boundary, and whose dual
	 * cells extend beyond it, onto the boundary. Otherwise they would form slivers.
	 * When constrained, also moves those left between the mesh and the domain
	 * boundary.
	 *
	 * @return true if any vertices were moved
	 */
	private boolean attachToBoundary() {
		boolean moved = false;
		final boolean[] used = new boolean[n];
		for (int e = 0; e < tri.length; e++) {
			used[tri[e]] = true;
			if (twin[e] >= 0) {
				continue;
			}
			final int a = tri[e], b = tri[next(e)], k = tri[prev(e)];
			final boolean obtuse = (x[a] - x[k]) * (x[b] - x[k]) + (y[a] - y[k]) * (y[b] - y[k]) < 0;
			if (type[k] == FREE && obtuse) {
				moved |= attach(k, 0.4);
			}
		}
		for (int k = 0; k < n && constrained; k++) {
			if (!used[k] && type[k] == FREE) {
				moved |= attach(k, 1);
			}
		}
		return moved;
	}

	/** Moves a vertex onto the domain boundary, if it is close enough. */
	private boolean attach(int k, double nearest) {
		for (Path p : paths) {
			final double t = p.project(x[k], y[k]);
			final double d = length(p.x(t) - x[k], p.y(t) - y[k]);
			if (d < nearest) {
				nearest = d;
				type[k] = SLIDING;
				path[k] = p;
				param[k] = t;
			}
		}
		if (type[k] != SLIDING) {
			return false;
		}
		x[k] = path[k].x(param[k]);
		y[k] = path[k].y(param[k]);
		return true;
	}

	/**
	 * Triangulates the vertices, and makes them more uniform (Lloyd's algorithm).
	 */
	private void relax(int iterations) {
		triangulateAttached();
		for (int iteration = 0; iteration < iterations; iteration++) {
			final double[] area = new double[n];
			final double[] mx = new double[n];
			final double[] my = new double[n];
			final double[] c = new double[2];
			for (int e = 0; e < tri.length; e++) {
				// split the dual cells into right triangles: (vertex, edge midpoint,
				// circumcentre)
				final int a = tri[e];
				final int b = tri[next(e)];
				if (e % 3 == 0) {
					circumcentre(e / 3, c);
				}
				final double px = (x[a] + x[b]) / 2;
				final double py = (y[a] + y[b]) / 2;
				final double s = cross(x[a], y[a], px, py, c[0], c[1]); // same for both a & b
				area[a] += s;
				mx[a] += s * (x[a] + px + c[0]) / 3;
				my[a] += s * (y[a] + py + c[1]) / 3;
				area[b] += s;
				mx[b] += s * (x[b] + px + c[0]) / 3;
				my[b] += s * (y[b] + py + c[1]) / 3;
			}
			for (int i = 0; i < n; i++) {
				if (type[i] == FIXED || area[i] < MIN_AREA) {
					continue;
				}
				double dx = OVER_RELAXATION * (mx[i] / area[i] - x[i]);
				double dy = OVER_RELAXATION * (my[i] / area[i] - y[i]);
				final double d = length(dx, dy);
				if (d > 0.5) {
					dx *= 0.5 / d;
					dy *= 0.5 / d;
				}
				if (type[i] == SLIDING) {
					param[i] += path[i].tangential(param[i], dx, dy);
					x[i] = path[i].x(param[i]);
					y[i] = path[i].y(param[i]);
				} else if (isInside(x[i] + dx, y[i] + dy)) {
					x[i] += dx;
					y[i] += dy;
				}
			}
			// usually a few flips are enough, which is much faster than starting over
			if (!isOriented() || legalise(MIN_AREA) >= 0 || attachToBoundary()) {
				triangulateAttached();
			}
		}
	}

	private void triangulateAttached() {
		do {
			triangulate();
		} while (attachToBoundary());
	}

	private boolean isInside(double px, double py) {
		return locator.locate(new Coordinate(originX + scale * px, originY + scale * py)) == Location.INTERIOR;
	}

	// ---------------------------------------------------------------- mesh

	private static int next(int e) {
		return e % 3 == 2 ? e - 2 : e + 1;
	}

	private static int prev(int e) {
		return e % 3 == 0 ? e + 2 : e - 1;
	}

	/** Length of a vector. Much faster than {@link Math#hypot(double, double)}. */
	private static double length(double dx, double dy) {
		return Math.sqrt(dx * dx + dy * dy);
	}

	/** Twice the signed area of a triangle; positive if CCW. */
	private static double cross(double ax, double ay, double bx, double by, double cx, double cy) {
		return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
	}

	private double cross(int a, int b, int c) {
		return cross(x[a], y[a], x[b], y[b], x[c], y[c]);
	}

	/**
	 * Replaces the mesh with a Delaunay triangulation of the vertices that spans
	 * the domain. If possible, it is constrained to the {@link #outline()}.
	 * Otherwise, triangles are kept if their centres are inside the domain.
	 */
	private void triangulate() {
		final List<int[]> outline = constrained ? outline() : List.of();
		if (!outline.isEmpty()) {
			final List<int[]> triangles = delaunay(outline);
			final double expected = outline.stream().mapToDouble(this::area).sum();
			final double actual = triangles.stream().mapToDouble(this::area).sum();
			if (Math.abs(actual - expected) < 1e-6 * expected) {
				setTriangles(triangles.stream().filter(t -> cross(t[0], t[1], t[2]) > MIN_AREA));
				return;
			}
		}
		setTriangles(delaunay(List.of()).stream().filter(t -> {
			final double cx = (x[t[0]] + x[t[1]] + x[t[2]]) / 3;
			final double cy = (y[t[0]] + y[t[1]] + y[t[2]]) / 3;
			return cross(t[0], t[1], t[2]) > MIN_AREA && isInside(cx, cy);
		}));
	}

	/**
	 * Rings formed by joining the vertices along each boundary path, or an empty
	 * list if they aren't valid constraints. This happens where the domain is
	 * narrower than the vertex spacing, so that the rings cross or collapse.
	 */
	private List<int[]> outline() {
		final Map<Path, List<Integer>> vertices = new HashMap<>();
		IntStream.range(0, n).filter(i -> path[i] != null).forEach(i -> vertices.computeIfAbsent(path[i], p -> new ArrayList<>()).add(i));

		final List<int[]> rings = new ArrayList<>();
		final LineString[] lines = new LineString[paths.size()];
		for (Path p : paths) {
			final int[] ring = vertices.getOrDefault(p, List.of()).stream().sorted(Comparator.comparingDouble(i -> p.wrap(param[i])))
					.mapToInt(Integer::intValue).toArray();
			if (ring.length < 3 || area(ring) * p.area() <= 0) {
				return List.of();
			}
			final Coordinate[] coords = new Coordinate[ring.length + 1];
			for (int i = 0; i <= ring.length; i++) {
				final int v = ring[i % ring.length];
				coords[i] = new Coordinate(x[v], y[v]);
				if (i > 0 && coords[i].distance(coords[i - 1]) < MERGE_DISTANCE) {
					return List.of();
				}
			}
			lines[rings.size()] = FACTORY.createLineString(coords);
			rings.add(ring);
		}
		return new IsSimpleOp(FACTORY.createMultiLineString(lines)).isSimple() ? rings : List.of();
	}

	/** Signed area of a ring of vertices; positive if CCW. */
	private double area(int[] ring) {
		double sum = 0;
		for (int i = 1; i < ring.length - 1; i++) {
			sum += cross(ring[0], ring[i], ring[i + 1]);
		}
		return sum / 2;
	}

	/**
	 * Triangles (CCW) of the Delaunay triangulation of the vertices.
	 *
	 * @param outline rings to constrain the triangulation to, having its interior
	 *                on their left. If empty, triangles span the convex hull.
	 */
	private List<int[]> delaunay(List<int[]> outline) {
		final List<Vertex> vertices = new ArrayList<>(n);
		for (int i = 0; i < n; i++) {
			vertices.add(new Vertex(x[i], y[i], 0, i));
		}
		final List<int[]> triangles = new ArrayList<>();
		final Consumer<Vertex[]> collector = t -> {
			final int a = t[0].getIndex();
			final int b = t[1].getIndex();
			final int c = t[2].getIndex();
			triangles.add(cross(a, b, c) > 0 ? new int[] { a, b, c } : new int[] { a, c, b });
		};
		final IncrementalTin tin = new IncrementalTin(1);
		tin.add(new ArrayList<>(vertices), null);
		if (!tin.isBootstrapped()) {
			return triangles;
		}
		if (outline.isEmpty()) {
			TriangleCollector.visitTriangles(tin, collector);
		} else {
			final List<IConstraint> constraints = new ArrayList<>();
			for (int[] ring : outline) {
				constraints.add(new PolygonConstraint(Arrays.stream(ring).mapToObj(vertices::get).toList()));
			}
			tin.addConstraints(constraints, false); // don't insert vertices
			TriangleCollector.visitTrianglesConstrained(tin, collector);
		}
		return triangles;
	}

	private void setTriangles(Stream<int[]> triangles) {
		setTriangles(triangles.flatMapToInt(Arrays::stream).toArray());
	}

	private void setTriangles(int[] triangles) {
		tri = triangles;
		twin = new int[tri.length];
		Arrays.fill(twin, -1);

		/*
		 * Unpaired half-edges are kept in a linked list at whichever of their vertices
		 * has the lower degree. This keeps the lists short (linear time overall, for a
		 * planar mesh), even if some vertices are joined to most of the others.
		 */
		final int[] degree = new int[n];
		for (int v : tri) {
			degree[v]++;
		}
		final int[] first = new int[n];
		final int[] following = new int[tri.length];
		Arrays.fill(first, -1);
		for (int e = 0; e < tri.length; e++) {
			final int a = tri[e], b = tri[next(e)];
			final int v = degree[a] < degree[b] || degree[a] == degree[b] && a < b ? a : b;
			int previous = -1;
			int f = first[v];
			while (f >= 0 && (tri[f] != b || tri[next(f)] != a)) {
				previous = f;
				f = following[f];
			}
			if (f < 0) {
				following[e] = first[v];
				first[v] = e;
				continue;
			}
			link(e, f);
			if (previous < 0) {
				first[v] = following[f];
			} else {
				following[previous] = following[f];
			}
		}
	}

	/**
	 * Weighted in-circle determinant of the two triangles sharing an edge, which is
	 * positive if the edge violates the weighted Delaunay criterion.
	 * <p>
	 * It scales with the fourth power of length, so the tolerance within which it is
	 * rounded to 0 shrinks with the size of its terms. Otherwise, invalid edges
	 * between tightly clustered vertices would be accepted. The tolerance doesn't
	 * grow, since it would then be too loose for triangles with a distant vertex.
	 *
	 * @param g if not null, receives the derivatives with respect to the weights of
	 *          the edge's start, end and two opposite vertices (in which the
	 *          determinant is linear)
	 */
	private double irregularity(int e, double[] g) {
		final int a = tri[e];
		final int b = tri[next(e)];
		final int c = tri[prev(e)];
		final int d = tri[prev(twin[e])];
		final double ax = x[a] - x[d], ay = y[a] - y[d];
		final double bx = x[b] - x[d], by = y[b] - y[d];
		final double cx = x[c] - x[d], cy = y[c] - y[d];
		final double bc = bx * cy - by * cx;
		final double ca = cx * ay - cy * ax;
		final double ab = ax * by - ay * bx;
		if (g != null) {
			g[0] = -bc;
			g[1] = -ca;
			g[2] = -ab;
			g[3] = bc + ca + ab;
		}
		final double ta = (ax * ax + ay * ay - w[a] + w[d]) * bc;
		final double tb = (bx * bx + by * by - w[b] + w[d]) * ca;
		final double tc = (cx * cx + cy * cy - w[c] + w[d]) * ab;
		final double determinant = ta + tb + tc;
		final double tolerance = EPS * Math.min(1, Math.abs(ta) + Math.abs(tb) + Math.abs(tc));
		return Math.abs(determinant) <= tolerance ? 0 : determinant;
	}

	/**
	 * Flips interior edges until the mesh is a regular (weighted Delaunay)
	 * triangulation.
	 *
	 * @param minArea edges are not flipped if either new triangle would have (twice)
	 *                an area below this
	 * @return an irregular edge that was not flipped, or -1 if the mesh is regular
	 */
	private int legalise(double minArea) {
		int[] stack = new int[tri.length + 4];
		int size = 0;
		for (int e = 0; e < tri.length; e++) {
			if (twin[e] > e) {
				stack[size++] = e;
			}
		}
		int irregular = -1;
		boolean flipped = false;
		int budget = 100 * tri.length; // guards against cycling due to rounding error
		while (size > 0 && budget-- > 0) {
			final int a = stack[--size];
			final int b = twin[a];
			if (b < 0 || irregularity(a, null) <= 0) {
				continue;
			}
			final int al = next(a), ar = prev(a);
			final int bl = prev(b), br = next(b);
			final int p0 = tri[ar], pr = tri[a], pl = tri[al], p1 = tri[bl];
			if (cross(p1, pl, p0) <= minArea || cross(p0, pr, p1) <= minArea) {
				irregular = a;
				continue; // may become flippable after its neighbours are flipped
			}
			flipped = true;
			tri[a] = p1;
			tri[b] = p0;
			link(a, twin[bl]);
			link(b, twin[ar]);
			link(ar, bl);
			if (size + 4 > stack.length) {
				stack = Arrays.copyOf(stack, 2 * stack.length);
			}
			stack[size++] = a;
			stack[size++] = b;
			stack[size++] = al;
			stack[size++] = br;
		}
		if (!flipped) {
			return irregular; // every edge was tested against the final mesh
		}
		for (int e = 0; e < tri.length; e++) {
			if (twin[e] > e && irregularity(e, null) > 0) {
				return e;
			}
		}
		return -1;
	}

	private void link(int a, int b) {
		twin[a] = b;
		if (b >= 0) {
			twin[b] = a;
		}
	}

	/** Weighted circumcentre of a triangle. */
	private void circumcentre(int t, double[] out) {
		final int i = tri[3 * t], j = tri[3 * t + 1], k = tri[3 * t + 2];
		final double ux = x[j] - x[i], uy = y[j] - y[i];
		final double vx = x[k] - x[i], vy = y[k] - y[i];
		final double a = (ux * ux + uy * uy + w[i] - w[j]) / 2;
		final double b = (vx * vx + vy * vy + w[i] - w[k]) / 2;
		final double det = ux * vy - uy * vx;
		out[0] = x[i] + (a * vy - b * uy) / det;
		out[1] = y[i] + (b * ux - a * vx) / det;
	}

	// ---------------------------------------------------------------- energy

	/**
	 * Computes the mean energy of the mesh, and its {@link #gradient}.
	 * <p>
	 * For each edge of a triangle, let <code>L</code> be its length, and
	 * <code>h</code> the signed distance from it to the triangle's weighted
	 * circumcentre. With <code>u = (w<sub>i</sub>-w<sub>j</sub>)/L&sup2;</code> and
	 * <code>v = h/L</code>, the edge contributes
	 * <code>2(1 + u&sup2; + 4v&sup2;) / (&radic;(1-u&sup2;) (v + &radic;(v&sup2;+&eta;&sup2;)))</code>.
	 * This is the pseudo-barrier energy of Mitchell et al. (eq. 16), with a
	 * softness that is proportional to edge length. It doesn't depend on scale, so
	 * an optional term, <code>L&sup2; + 1/L&sup2; - 2</code>, encourages uniform
	 * lengths.
	 * <p>
	 * When optimising weights only, it instead contributes
	 * <code>Lh (L&sup2;/48 + (w<sub>i</sub>-w<sub>j</sub>)&sup2;/16L&sup2; + h&sup2;/4)</code>,
	 * the &#8902;<sup>2</sup>-HOT<sub>2,2</sub> energy (simplified from Appendix A
	 * of Mullen et al.).
	 *
	 * @return the energy, or infinity if the weighted midpoint of any edge is not
	 *         within the edge (pseudo-barrier only), in which case the gradient is
	 *         not updated
	 */
	private double energy() {
		final double[] gx = new double[n];
		final double[] gy = new double[n];
		final double[] gw = new double[n];
		final double[] c = new double[2];
		double energy = 0;

		for (int t = 0; t < tri.length / 3; t++) {
			if (ignored != null && ignored[t]) {
				continue;
			}
			circumcentre(t, c);
			double cx = 0, cy = 0; // derivatives with respect to the circumcentre
			for (int e = 3 * t; e < 3 * t + 3; e++) {
				final int i = tri[e];
				final int j = tri[next(e)];
				final double dx = x[j] - x[i];
				final double dy = y[j] - y[i];
				final double rx = c[0] - x[i];
				final double ry = c[1] - y[i];
				final double s = dx * ry - dy * rx; // L*h
				final double l2 = dx * dx + dy * dy;
				final double u = (w[i] - w[j]) / l2;
				final double v = s / l2;

				final double es, el, ew; // derivatives with respect to s, L² and wi-wj
				if (weightsOnly) {
					final double along = l2 * (1 + 3 * u * u) / 48;
					energy += s * (along + s * v / 4);
					es = along + 0.75 * s * v;
					el = s * ((1 - 3 * u * u) / 48 - v * v / 4);
					ew = s * u / 8;
				} else {
					final double u1 = 1 - u * u;
					if (!(u1 > 0)) {
						return Double.POSITIVE_INFINITY;
					}
					final double root = Math.sqrt(v * v + SOFTNESS * SOFTNESS);
					final double barrier = v >= 0 ? v + root : SOFTNESS * SOFTNESS / (root - v); // avoids cancellation
					final double k = 2 / (Math.sqrt(u1) * barrier);
					final double f = k * (1 + u * u + 4 * v * v);
					final double fu = 2 * u * k + f * u / u1;
					final double fv = 8 * v * k - f / root;
					energy += f + sizing * (l2 + 1 / l2 - 2);
					es = fv / l2;
					el = -(fu * u + fv * v) / l2 + sizing * (1 - 1 / (l2 * l2));
					ew = fu / l2;
				}

				final double edx = es * ry + 2 * el * dx;
				final double edy = -es * rx + 2 * el * dy;
				gx[j] += edx;
				gy[j] += edy;
				gx[i] += -edx + es * dy;
				gy[i] += -edy - es * dx;
				gw[i] += ew;
				gw[j] -= ew;
				cx -= es * dy;
				cy += es * dx;
			}

			/*
			 * Propagate to the vertices. The circumcentre c' (relative to vertex i)
			 * satisfies c'.u = (|u|²+wi-wj)/2 and c'.v = (|v|²+wi-wk)/2, which are
			 * differentiated implicitly.
			 */
			final int i = tri[3 * t], j = tri[3 * t + 1], k = tri[3 * t + 2];
			final double ux = x[j] - x[i], uy = y[j] - y[i];
			final double vx = x[k] - x[i], vy = y[k] - y[i];
			final double det = ux * vy - uy * vx;
			final double rx = c[0] - x[i], ry = c[1] - y[i];
			final double lu = (cx * vy - cy * vx) / det;
			final double lv = (cy * ux - cx * uy) / det;
			final double jx = lu * (ux - rx), jy = lu * (uy - ry);
			final double kx = lv * (vx - rx), ky = lv * (vy - ry);
			gx[j] += jx;
			gy[j] += jy;
			gx[k] += kx;
			gy[k] += ky;
			gx[i] += cx - jx - kx;
			gy[i] += cy - jy - ky;
			gw[i] += (lu + lv) / 2;
			gw[j] -= lu / 2;
			gw[k] -= lv / 2;
		}

		final double count = tri.length; // unaffected by flips
		for (int i = 0; i < n; i++) {
			final double dx = gx[i] / count;
			final double dy = gy[i] / count;
			gradient[3 * i] = switch (type[i]) {
				case FREE -> dx;
				case SLIDING -> path[i].tangential(param[i], dx, dy);
				default -> 0;
			};
			gradient[3 * i + 1] = type[i] == FREE ? dy : 0;
			gradient[3 * i + 2] = gw[i] / count;
		}
		return energy / count;
	}

	// ---------------------------------------------------------------- optimiser

	/**
	 * Degrees of freedom of each vertex: (x, y, w), or (param, 0, w) if sliding.
	 */
	private double[] state() {
		final double[] z = new double[3 * n];
		for (int i = 0; i < n; i++) {
			z[3 * i] = type[i] == SLIDING ? param[i] : x[i];
			z[3 * i + 1] = type[i] == SLIDING ? 0 : y[i];
			z[3 * i + 2] = w[i];
		}
		return z;
	}

	private void setState(double[] z) {
		for (int i = 0; i < n; i++) {
			if (type[i] == SLIDING) {
				param[i] = z[3 * i];
				x[i] = path[i].x(param[i]);
				y[i] = path[i].y(param[i]);
			} else {
				x[i] = z[3 * i];
				y[i] = z[3 * i + 1];
			}
			w[i] = z[3 * i + 2];
		}
	}

	/**
	 * Minimises the energy using L-BFGS.
	 * <p>
	 * If vertices may move, connectivity is fixed during each step, and edges are
	 * flipped after it. Flips can raise the energy, so the best state is kept.
	 */
	private void optimise(int iterations) {
		if (tri.length == 0) {
			return;
		}
		if (weightsOnly) {
			Arrays.fill(type, FIXED);
		}
		for (int e = 0; e < tri.length; e++) {
			if (twin[e] < 0 && type[tri[e]] == FREE) {
				type[tri[e]] = FIXED; // would otherwise drift from the boundary
			}
		}
		legalise(weightsOnly ? EPS : MIN_AREA);
		if (weightsOnly) {
			/*
			 * Thin triangles along the hull have distant circumcentres, which would
			 * dominate the energy despite not being visible in the output.
			 */
			ignored = new boolean[tri.length / 3];
			final double[] c = new double[2];
			for (int t = 0; t < ignored.length; t++) {
				circumcentre(t, c);
				ignored[t] = !isInside(c[0], c[1]);
			}
			dependents = dependents();
		}

		// Sums of the gradient over all weights are 0, hence so is the mean weight.
		double energy = energy();
		double[] z = state();
		double[] g = gradient.clone();
		final Deque<double[][]> memory = new ArrayDeque<>(); // pairs of (step, gradient change)
		double bestEnergy = energy;
		double[] best = z;

		for (int iteration = 0; iteration < iterations; iteration++) {
			double[] direction = direction(g, memory);
			if (dot(direction, g) >= 0) {
				memory.clear();
				direction = direction(g, memory);
			}
			final double limit = MAX_MOVE / Arrays.stream(direction).map(Math::abs).max().orElse(0);
			if (!Double.isFinite(limit)) {
				break; // zero gradient
			}

			// Backtracking line search.
			double[] step = null;
			double newEnergy = 0;
			double size = memory.isEmpty() ? limit : Math.min(1, limit);
			for (int trial = 0; trial < 20 && step == null; trial++, size /= 2) {
				final double[] candidate = z.clone();
				for (int i = 0; i < z.length; i++) {
					candidate[i] += size * direction[i];
				}
				setState(candidate);
				if (weightsOnly ? projectWeights() : isOriented()) {
					final double[] s = state();
					for (int i = 0; i < z.length; i++) {
						s[i] -= z[i];
					}
					newEnergy = energy();
					final double slope = dot(s, g);
					if (slope < 0 && newEnergy <= energy + 1e-4 * slope) {
						step = s;
					}
				}
			}

			if (step == null) {
				setState(z);
				if (memory.isEmpty()) {
					break;
				}
				memory.clear(); // retry with steepest descent
				continue;
			}

			z = state();
			final double[] change = gradient.clone();
			for (int i = 0; i < g.length; i++) {
				change[i] -= g[i];
			}
			if (dot(step, change) > 1e-10 * Math.sqrt(dot(step, step) * dot(change, change))) {
				memory.addLast(new double[][] { step, change });
				if (memory.size() > LBFGS_MEMORY) {
					memory.removeFirst();
				}
			}

			boolean flipped = false;
			boolean regular = true;
			if (!weightsOnly) {
				final int[] oldTri = tri.clone();
				final int[] oldTwin = twin.clone();
				regular = legalise(MIN_AREA) < 0; // thinner triangles would block the next step
				flipped = !Arrays.equals(oldTri, tri);
				if (flipped) {
					newEnergy = energy();
					if (!Double.isFinite(newEnergy)) {
						tri = oldTri;
						twin = oldTwin;
						newEnergy = energy();
						flipped = false;
						regular = false;
					}
				}
			}
			if (regular && newEnergy < bestEnergy) {
				bestEnergy = newEnergy;
				best = z;
			}
			g = gradient.clone();
			final boolean converged = !flipped && energy - newEnergy < CONVERGENCE * energy;
			energy = newEnergy;
			if (converged) {
				break;
			}
		}
		setState(best);
	}

	/** L-BFGS two-loop recursion. Gives steepest descent if there's no memory. */
	private static double[] direction(double[] g, Deque<double[][]> memory) {
		final double[] q = new double[g.length];
		for (int i = 0; i < g.length; i++) {
			q[i] = -g[i];
		}
		if (memory.isEmpty()) {
			return q;
		}
		final List<double[][]> pairs = new ArrayList<>(memory);
		final double[] alpha = new double[pairs.size()];
		for (int m = pairs.size() - 1; m >= 0; m--) {
			final double[] s = pairs.get(m)[0], d = pairs.get(m)[1];
			alpha[m] = dot(s, q) / dot(s, d);
			addScaled(q, d, -alpha[m]);
		}
		final double[] s0 = memory.getLast()[0], d0 = memory.getLast()[1];
		final double gamma = dot(s0, d0) / dot(d0, d0);
		for (int i = 0; i < q.length; i++) {
			q[i] *= gamma;
		}
		for (int m = 0; m < alpha.length; m++) {
			final double[] s = pairs.get(m)[0], d = pairs.get(m)[1];
			addScaled(q, s, alpha[m] - dot(d, q) / dot(s, d));
		}
		return q;
	}

	private static double dot(double[] a, double[] b) {
		double sum = 0;
		for (int i = 0; i < a.length; i++) {
			sum += a[i] * b[i];
		}
		return sum;
	}

	private static void addScaled(double[] a, double[] b, double scale) {
		for (int i = 0; i < a.length; i++) {
			a[i] += scale * b[i];
		}
	}

	/** Whether every triangle is still CCW. */
	private boolean isOriented() {
		for (int e = 0; e < tri.length; e += 3) {
			if (!(cross(tri[e], tri[e + 1], tri[e + 2]) > MIN_AREA)) {
				return false;
			}
		}
		return true;
	}

	/**
	 * Moves the weights to nearby values for which every edge satisfies the
	 * weighted Delaunay criterion, and has its weighted midpoint within it. The
	 * latter puts every vertex inside its own dual cell, so that no cell is lost
	 * outside the domain. Both constraints are linear in the weights, and are met
	 * by repeatedly projecting onto those that are violated.
	 * <p>
	 * Few edges are violated at once, so each sweep visits only those having a
	 * weight that changed since they were last tested.
	 *
	 * @return whether such weights were found
	 */
	private boolean projectWeights() {
		final double[] g = new double[4];
		final BitSet pending = new BitSet(tri.length + 1);
		pending.set(tri.length); // never cleared, so that the set needn't track its length
		for (int e = 0; e < tri.length; e++) {
			pending.set(edge(e));
		}
		for (int sweep = 0; sweep < 200; sweep++) {
			boolean valid = true;
			for (int e = pending.nextSetBit(0); e < tri.length; e = pending.nextSetBit(e + 1)) {
				pending.clear(e);
				final int i = tri[e], j = tri[next(e)];
				final double dx = x[j] - x[i], dy = y[j] - y[i];
				final double dw = w[i] - w[j];
				final double overshoot = Math.abs(dw) - MAX_WEIGHT_DIFFERENCE * (dx * dx + dy * dy);
				if (overshoot > EPS) {
					valid = false;
					w[i] -= Math.copySign(overshoot / 2, dw);
					w[j] += Math.copySign(overshoot / 2, dw);
					markDependents(i, pending);
					markDependents(j, pending);
				}
				if (twin[e] < 0) {
					continue;
				}
				final double excess = irregularity(e, g);
				if (excess > 0) {
					valid = false;
					final double d = excess / (g[0] * g[0] + g[1] * g[1] + g[2] * g[2] + g[3] * g[3]);
					final int k = tri[prev(e)], l = tri[prev(twin[e])];
					w[i] -= d * g[0];
					w[j] -= d * g[1];
					w[k] -= d * g[2];
					w[l] -= d * g[3];
					markDependents(i, pending);
					markDependents(j, pending);
					markDependents(k, pending);
					markDependents(l, pending);
				}
			}
			if (valid) {
				return true;
			}
		}
		return false;
	}

	private void markDependents(int v, BitSet pending) {
		for (int e : dependents[v]) {
			pending.set(e);
		}
	}

	/** Finds the {@link #dependents}: the edges of the triangles at each vertex. */
	private int[][] dependents() {
		final int[] size = new int[n];
		for (int v : tri) {
			size[v] += 3;
		}
		final int[][] edges = new int[n][];
		Arrays.setAll(edges, v -> new int[size[v]]);
		for (int e = 0; e < tri.length; e++) {
			final int v = tri[e];
			edges[v][--size[v]] = edge(e);
			edges[v][--size[v]] = edge(next(e));
			edges[v][--size[v]] = edge(prev(e));
		}
		return edges;
	}

	/** The lower of an edge's half-edges, which identifies it. */
	private int edge(int e) {
		return twin[e] < 0 ? e : Math.min(e, twin[e]);
	}

	// ---------------------------------------------------------------- output

	/**
	 * Computes the power diagram of the vertices, clipped to the domain.
	 */
	private PShape dualFaces() {
		/*
		 * The mesh spans the domain only, so its dual isn't generally a power diagram
		 * near a concave boundary. Hence build an unconstrained regular triangulation.
		 * Distant dummy vertices bound every cell of interest.
		 */
		final Envelope env = domain.getEnvelopeInternal();
		final double far = 1000 * (env.getWidth() + env.getHeight()) / scale;
		final int[] used = Arrays.stream(tri).distinct().sorted().toArray(); // others were not optimised
		final int[] sites = used.length == 0 ? IntStream.range(0, n).toArray() : used;
		final double[] px = Arrays.copyOf(Arrays.stream(sites).mapToDouble(i -> x[i]).toArray(), sites.length + 4);
		final double[] py = Arrays.copyOf(Arrays.stream(sites).mapToDouble(i -> y[i]).toArray(), sites.length + 4);
		final double[] pw = Arrays.copyOf(Arrays.stream(sites).mapToDouble(i -> w[i]).toArray(), sites.length + 4);
		for (int i = 0; i < 4; i++) {
			px[sites.length + i] = i % 2 == 0 ? (i - 1) * far : 0;
			py[sites.length + i] = i % 2 == 0 ? 0 : (i - 2) * far;
		}
		setVertices(px, py);
		w = pw;
		setTriangles(delaunay(List.of()).stream());
		for (int e = legalise(EPS); e >= 0; e = legalise(EPS)) {
			final int hidden = hiddenVertex(e);
			if (hidden < 0) {
				break;
			}
			removeVertex(hidden);
			setTriangles(delaunay(List.of()).stream());
		}

		final Coordinate[] centres = dualVertices();

		final PreparedGeometry prepared = PreparedGeometryFactory.prepare(domain);
		final List<Geometry> faces = new ArrayList<>();
		final boolean[] seen = new boolean[n];
		for (int start = 0; start < tri.length; start++) {
			if (tri[start] >= n - 4 || seen[tri[start]]) {
				continue;
			}
			seen[tri[start]] = true;
			final List<Coordinate> ring = new ArrayList<>();
			int e = start;
			do {
				if (ring.isEmpty() || !ring.get(ring.size() - 1).equals2D(centres[e / 3])) {
					ring.add(centres[e / 3]);
				}
				e = twin[prev(e)];
			} while (e != start);
			if (!ring.get(0).equals2D(ring.get(ring.size() - 1))) {
				ring.add(ring.get(0));
			}
			if (ring.size() < 4) {
				continue;
			}
			final Polygon cell = FACTORY.createPolygon(ring.toArray(new Coordinate[0]));
			final Geometry face = prepared.covers(cell) ? cell : cell.intersection(domain);
			for (int i = 0; i < face.getNumGeometries(); i++) {
				// a cell edge that coincides with the boundary may leave a face of no width
				if (face.getGeometryN(i) instanceof Polygon p && p.getArea() > MIN_WIDTH * scale * p.getLength()) {
					faces.add(p);
				}
			}
		}
		return PGS_Conversion.toPShape(faces);
	}

	/**
	 * Computes the weighted circumcentre of each triangle, in the original
	 * coordinates. Circumcentres joined by a negligible dual edge (where vertices
	 * are cocircular) are merged, since rounding error may otherwise reverse the
	 * edge and invalidate its cells.
	 */
	private Coordinate[] dualVertices() {
		final Coordinate[] centres = new Coordinate[tri.length / 3];
		final double[] c = new double[2];
		for (int start = 0; start < centres.length; start++) {
			if (centres[start] != null) {
				continue;
			}
			circumcentre(start, c);
			final double cx = c[0], cy = c[1];
			final double tolerance = 1e-6 * Math.max(1, length(cx, cy));
			centres[start] = new Coordinate(originX + scale * cx, originY + scale * cy);
			final Deque<Integer> stack = new ArrayDeque<>(List.of(start));
			while (!stack.isEmpty()) {
				final int t = stack.pop();
				for (int e = 3 * t; e < 3 * t + 3; e++) {
					final int neighbour = twin[e] / 3;
					if (twin[e] >= 0 && centres[neighbour] == null) {
						circumcentre(neighbour, c);
						if (length(c[0] - cx, c[1] - cy) < tolerance) {
							centres[neighbour] = centres[start];
							stack.push(neighbour);
						}
					}
				}
			}
		}
		return centres;
	}

	/**
	 * Finds a vertex that is not part of the regular triangulation (having an empty
	 * dual cell), given an irregular edge that was not flipped.
	 *
	 * @return the vertex, or -1 if the edge could be flipped, in which case it says
	 *         nothing about its vertices (flipping stopped for another reason)
	 */
	private int hiddenVertex(int e) {
		final int a = tri[e], b = tri[next(e)];
		final int c = tri[prev(e)], d = tri[prev(twin[e])];
		// the edge is unflippable due to a reflex angle at one of its ends
		if (cross(d, b, c) <= EPS) {
			return b;
		}
		return cross(c, a, d) <= EPS ? a : -1;
	}

	private void removeVertex(int v) {
		final int[] keep = IntStream.range(0, n).filter(i -> i != v).toArray();
		final double[] weights = Arrays.stream(keep).mapToDouble(i -> w[i]).toArray();
		setVertices(Arrays.stream(keep).mapToDouble(i -> x[i]).toArray(), Arrays.stream(keep).mapToDouble(i -> y[i]).toArray());
		w = weights;
	}

}
