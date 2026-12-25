package micycle.pgs.commons;

import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.densify.Densifier;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;

import com.github.micycle1.geoblitz.HPRtreeX;
import com.github.micycle1.geoblitz.YStripesPointInAreaLocator;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.function.DoubleBinaryOperator;

/**
 * Creates patterns by partitioning the plane with noise flow-field lines.
 * <p>
 * Recursively splits a polygon in two along a curve that follows a
 * noise-derived direction field, alternating the split axis at each level,
 * stopping once a piece is too small, too thin, or has reached the max
 * recursion depth.
 * 
 * @author Original .js implementation by Claudio Esperança
 * @author Java port by Michael Carleton
 */
public final class NoisePlanePartition {

	private static final int MAX_TRACE_STEPS = 1000;
	private static final double[][] PROBE_DIRECTIONS = { { 0, 1 }, { 1, 0 }, { 1, 1 }, { 1, -1 } };

	private final double width;
	private final double height;
	private final GeometryFactory geometryFactory = new GeometryFactory();

	private final int maxRecursionLevel;
	private final double minArea;
	private final double maxPerimeterAreaRatio;
	private final double curveStep;
	private final double minSide;

	private final SimplexNoise2D baseNoise;
	private final DoubleBinaryOperator noise;

	public NoisePlanePartition(double width, double height, long seed, SimplexParams simplexParams, PartitionParams partitionParams) {
		this.width = width;
		this.height = height;
		this.maxRecursionLevel = partitionParams.maxRecursionLevel();
		this.minArea = partitionParams.minArea();
		this.maxPerimeterAreaRatio = partitionParams.maxPerimeterAreaRatio();
		this.curveStep = partitionParams.curveStep();
		this.minSide = partitionParams.minSide();
		this.baseNoise = new SimplexNoise2D(new Random(seed));
		this.noise = buildNoiseFunction(simplexParams);
	}

	/** Runs the full recursive partition and returns the final leaf polygons. */
	/** Runs the full recursive partition sequentially. */
	public List<Polygon> partition() {
		Polygon canvas = buildCanvasPolygon();
		return recursivePartition(canvas, 0, false);
	}

	public List<Polygon> partitionParallel() {
		int parallelism = Math.max(1, Runtime.getRuntime().availableProcessors() - 2);
		return partitionParallel(parallelism);
	}

	/**
	 * Runs the partition with parallelism in the first few recursion levels.
	 *
	 * parallelLevels = 0 -> sequential parallelLevels = 1 -> roughly first 2
	 * branches in parallel parallelLevels = 2 -> roughly first 4 branches in
	 * parallel
	 */
	public List<Polygon> partitionParallel(int parallelLevels) {
		Polygon canvas = buildCanvasPolygon();
		return recursivePartitionParallel(canvas, 0, false, parallelLevels);
	}

	/**
	 * Convenience method: parallelises the first 3 recursion levels (roughly the
	 * first 8 branches).
	 */
	public List<Polygon> partitionParallelFirst4() {
		return partitionParallel(3);
	}

	private List<Polygon> recursivePartition(Polygon polygon, int depth, boolean sideways) {
		if (shouldStop(polygon, depth)) {
			polygon.setUserData(depth);
			return List.of(polygon);
		}

		Polygon[] split;
		try {
			split = curvePartition(polygon, sideways);
		} catch (RuntimeException e) {
			polygon.setUserData(depth);
			return List.of(polygon);
		}

		List<Polygon> result = new ArrayList<>();
		result.addAll(recursivePartition(split[0], depth + 1, !sideways));
		result.addAll(recursivePartition(split[1], depth + 1, !sideways));
		return result;
	}

	private List<Polygon> recursivePartitionParallel(Polygon polygon, int depth, boolean sideways, int parallelLevels) {
		if (shouldStop(polygon, depth)) {
			polygon.setUserData(depth);
			return List.of(polygon);
		}

		Polygon[] split;
		try {
			split = curvePartition(polygon, sideways);
		} catch (RuntimeException e) {
			polygon.setUserData(depth);
			return List.of(polygon);
		}

		Work a = new Work(split[0], depth + 1, !sideways);
		Work b = new Work(split[1], depth + 1, !sideways);

		if (parallelLevels <= 0) {
			List<Polygon> result = new ArrayList<>();
			result.addAll(recursivePartition(a.polygon(), a.depth(), a.sideways()));
			result.addAll(recursivePartition(b.polygon(), b.depth(), b.sideways()));
			return result;
		}

		return List.of(a, b).parallelStream()
				.flatMap(work -> recursivePartitionParallel(work.polygon(), work.depth(), work.sideways(), parallelLevels - 1).stream()).toList();
	}

	private boolean shouldStop(Polygon polygon, int depth) {
		Envelope env = polygon.getEnvelopeInternal();
		double smallestSide = Math.min(env.getWidth(), env.getHeight());
		double polyArea = polygon.getArea();
		double polyPerimeter = polygon.getLength();

		return depth >= maxRecursionLevel || smallestSide < minSide || polyArea < minArea || polyPerimeter / Math.sqrt(polyArea) > maxPerimeterAreaRatio;
	}

	private Polygon buildCanvasPolygon() {
		Coordinate[] rect = { new Coordinate(0, 0), new Coordinate(width, 0), new Coordinate(width, height), new Coordinate(0, height), new Coordinate(0, 0) };
		Polygon rectangle = geometryFactory.createPolygon(rect);
		// Pre-subdivide long edges so the boundary index used during curve tracing
		// stays local (matches the original's subdividePolygon(rect, 5)).
		return (Polygon) Densifier.densify(rectangle, 5.0);
	}

	private static final class Segment {
		final int index;
		final Coordinate a;
		final Coordinate b;

		Segment(int index, Coordinate a, Coordinate b) {
			this.index = index;
			this.a = a;
			this.b = b;
		}
	}

	private static final class TraceStep {
		final List<Coordinate> points;
		final int exitIndex;

		TraceStep(List<Coordinate> points, int exitIndex) {
			this.points = points;
			this.exitIndex = exitIndex;
		}
	}

	@FunctionalInterface
	private interface CoordinateSampler {
		Coordinate sample(double x, double y);
	}

	/** Splits {@code polygon} into two along a noise-flow curve. */
	private Polygon[] curvePartition(Polygon polygon, boolean sideways) {
		Coordinate[] ring = polygon.getExteriorRing().getCoordinates();
		int n = ring.length - 1; // ring is closed: first == last
		Coordinate[] verts = new Coordinate[n];
		System.arraycopy(ring, 0, verts, 0, n);

		// STRtree is a raw (non-generic) SpatialIndex in JTS: items go in and come
		// out as Object and are cast back to Segment.
		HPRtreeX<Segment> index = new HPRtreeX<>();
		for (int i = 0; i < n; i++) {
			Coordinate a = verts[(i - 1 + n) % n];
			Coordinate b = verts[i];
			index.insert(new Envelope(a, b), new Segment(i, a, b));
		}
		index.build();

		Coordinate p = findInteriorStartPoint(polygon, verts);
		if (p == null) {
			throw new IllegalStateException("can't find a point inside the polygon");
		}

		CoordinateSampler followA = sideways ? this::sampleBackward : this::sampleLeft;
		CoordinateSampler followB = sideways ? this::sampleForward : this::sampleRight;

		TraceStep traceA = traceUntilExit(p, followA, index);
		TraceStep traceB = traceUntilExit(p, followB, index);

		// pts = [p, ...traceA]; reverse; pts += [...traceB]
		// => [qA, ...traceA-reversed..., p, ...traceB..., qB]
		List<Coordinate> pts = new ArrayList<>(traceA.points.size() + traceB.points.size() + 1);
		pts.add(p);
		pts.addAll(traceA.points);
		Collections.reverse(pts);
		pts.addAll(traceB.points);

		int exitSegmentA = traceA.exitIndex;
		int exitSegmentB = traceB.exitIndex;

		List<Coordinate> polyACoords = new ArrayList<>(pts.size() + n);
		polyACoords.addAll(pts);
		polyACoords.add(verts[exitSegmentB]);
		for (int i = (exitSegmentB + 1) % n; i != exitSegmentA; i = (i + 1) % n) {
			polyACoords.add(verts[i]);
		}

		List<Coordinate> polyBCoords = new ArrayList<>(pts.size() + n);
		polyBCoords.addAll(pts);
		Collections.reverse(polyBCoords);
		for (int i = exitSegmentA; i != exitSegmentB; i = (i + 1) % n) {
			polyBCoords.add(verts[i]);
		}

		return new Polygon[] { toPolygon(polyACoords), toPolygon(polyBCoords) };
	}

	private TraceStep traceUntilExit(Coordinate start, CoordinateSampler follow, HPRtreeX<Segment> index) {
		List<Coordinate> pts = new ArrayList<>();
		Coordinate a = start;
		Envelope searchEnv = new Envelope();

		RobustLineIntersector lineIntersector = new RobustLineIntersector();

		for (int step = 0; step < MAX_TRACE_STEPS; step++) {
			Coordinate b = follow.sample(a.x, a.y);
			searchEnv.init(a, b);
			searchEnv.expandBy(1e-6);

			Segment hitSeg = null;
			Coordinate hitPoint = null;

			for (Segment seg : index.query(searchEnv)) {
				lineIntersector.computeIntersection(a, b, seg.a, seg.b);
				if (lineIntersector.hasIntersection()) {
					hitSeg = seg;
					hitPoint = lineIntersector.getIntersection(0);
					break;
				}
			}

			if (hitSeg != null) {
				pts.add(hitPoint);
				return new TraceStep(pts, hitSeg.index);
			}

			pts.add(b);
			a = b;
		}

		throw new IllegalStateException("curve trace exceeded " + MAX_TRACE_STEPS + " steps without exiting the polygon");
	}

	private Polygon toPolygon(List<Coordinate> coords) {
		List<Coordinate> ring = new ArrayList<>(coords);
		if (!ring.get(0).equals2D(ring.get(ring.size() - 1))) {
			ring.add(new Coordinate(ring.get(0)));
		}
		LinearRing lr = geometryFactory.createLinearRing(ring.toArray(new Coordinate[0]));
		return geometryFactory.createPolygon(lr);
	}

	private Coordinate findInteriorStartPoint(Polygon polygon, Coordinate[] verts) {
		YStripesPointInAreaLocator prepared = new YStripesPointInAreaLocator(polygon);
		IndexedFacetDistance boundaryDistance = new IndexedFacetDistance(polygon.getExteriorRing());
		int n = verts.length;

		Coordinate best = null;
		double bestDist = Double.NEGATIVE_INFINITY;

		for (double[] v : PROBE_DIRECTIONS) {
			Coordinate min = null, max = null;
			double minDot = Double.POSITIVE_INFINITY, maxDot = Double.NEGATIVE_INFINITY;
			for (Coordinate c : verts) {
				double dot = c.x * v[0] + c.y * v[1];
				if (dot < minDot) {
					minDot = dot;
					min = c;
				}
				if (dot > maxDot) {
					maxDot = dot;
					max = c;
				}
			}
			Coordinate middle = midpoint(min, max);
			Coordinate[][] pairs = { { min, middle }, { middle, max }, { min, max } };
			for (Coordinate[] pair : pairs) {
				Coordinate q = findPointBetween(pair[0], pair[1], 10, prepared);
				if (q != null) {
					double dist = boundaryDistance.distance(geometryFactory.createPoint(q));
					if (dist > bestDist) {
						bestDist = dist;
						best = q;
					}
				}
			}
		}

		int[][] indexPairs = { { 0, n / 2 }, { n / 4, (3 * n) / 4 } };
		for (int[] ip : indexPairs) {
			Coordinate a = verts[ip[0] % n];
			Coordinate b = verts[ip[1] % n];
			Coordinate q = findPointBetween(a, b, 10, prepared);
			if (q != null) {
				double dist = boundaryDistance.distance(geometryFactory.createPoint(q));
				if (dist > bestDist) {
					bestDist = dist;
					best = q;
				}
			}
		}
		return best;
	}

	private Coordinate findPointBetween(Coordinate a, Coordinate b, int tries, YStripesPointInAreaLocator prepared) {
		Coordinate mid = midpoint(a, b);
		if (prepared.locate(mid) == Location.INTERIOR) {
			return mid;
		}
		if (--tries <= 0) {
			return null;
		}
		Coordinate left = findPointBetween(a, mid, tries, prepared);
		if (left != null) {
			return left;
		}
		return findPointBetween(mid, b, tries, prepared);
	}

	private static Coordinate midpoint(Coordinate a, Coordinate b) {
		return new Coordinate((a.x + b.x) / 2.0, (a.y + b.y) / 2.0);
	}

	private DoubleBinaryOperator buildNoiseFunction(SimplexParams simplexParams) {
		double xFrequency = 1.0 / simplexParams.xFeatureSize();
		double yFrequency = 1.0 / simplexParams.yFeatureSize();

		DoubleBinaryOperator octaved = octaveCombine(baseNoise::noise, simplexParams.octaves());
		double t = simplexParams.t();

		return (x, y) -> octaved.applyAsDouble(x * xFrequency + t, y * yFrequency + t);
	}

	private static DoubleBinaryOperator octaveCombine(DoubleBinaryOperator noise, int octaves) {
		return (x, y) -> {
			double total = 0, frequency = 1, amplitude = 1, value = 0;
			for (int i = 0; i < octaves; i++) {
				value += noise.applyAsDouble(x * frequency, y * frequency) * amplitude;
				total += amplitude;
				amplitude *= 0.5;
				frequency *= 2;
			}
			return value / total;
		};
	}

	private Coordinate sampleForward(double x, double y) {
		double ang = noise.applyAsDouble(x, y) * Math.PI;
		return new Coordinate(x + Math.cos(ang) * curveStep, y + Math.sin(ang) * curveStep);
	}

	private Coordinate sampleBackward(double x, double y) {
		double ang = noise.applyAsDouble(x, y) * Math.PI;
		return new Coordinate(x - Math.cos(ang) * curveStep, y - Math.sin(ang) * curveStep);
	}

	private Coordinate sampleLeft(double x, double y) {
		double ang = noise.applyAsDouble(x, y) * Math.PI;
		double dx = Math.cos(ang) * curveStep;
		double dy = Math.sin(ang) * curveStep;
		return new Coordinate(x + dy, y - dx);
	}

	private Coordinate sampleRight(double x, double y) {
		double ang = noise.applyAsDouble(x, y) * Math.PI;
		double dx = Math.cos(ang) * curveStep;
		double dy = Math.sin(ang) * curveStep;
		return new Coordinate(x - dy, y + dx);
	}

	/**
	 * Parameters controlling the simplex-noise direction field used to guide the
	 * partition curves.
	 *
	 * @param xFeatureSize approximate horizontal size, in coordinate units, over
	 *                     which the noise field noticeably changes. Smaller values
	 *                     produce finer/more frequent variation; larger values
	 *                     produce broader/smoother variation.
	 * @param yFeatureSize approximate vertical size, in coordinate units, over
	 *                     which the noise field noticeably changes. Smaller values
	 *                     produce finer/more frequent variation; larger values
	 *                     produce broader/smoother variation.
	 * @param octaves      number of fractal noise octaves to combine. Higher values
	 *                     add progressively finer detail to the direction field.
	 * @param t            translation applied to both simplex input axes. Varying
	 *                     this value animates the partition direction field over
	 *                     time.
	 */
	public record SimplexParams(double xFeatureSize, double yFeatureSize, int octaves, double t) {

		public SimplexParams {
			if (xFeatureSize <= 0 || yFeatureSize <= 0) {
				throw new IllegalArgumentException("feature sizes must be > 0");
			}
			if (octaves < 1) {
				throw new IllegalArgumentException("octaves must be >= 1");
			}
		}

		public SimplexParams(double xFeatureSize, double yFeatureSize, int octaves) {
			this(xFeatureSize, yFeatureSize, octaves, 0.0);
		}
	}

	/**
	 * Parameters controlling the recursive polygon partitioning process.
	 *
	 * @param maxRecursionLevel     maximum recursion depth. A polygon reaching this
	 *                              depth is returned as a leaf.
	 * @param minArea               minimum polygon area. Polygons with area below
	 *                              this value are not split further.
	 * @param maxPerimeterAreaRatio maximum allowed shape thinness ratio, computed
	 *                              as {@code perimeter / Math.sqrt(area)}. Polygons
	 *                              above this ratio are considered too thin or
	 *                              irregular and are not split further.
	 * @param curveStep             step length, in coordinate units, used while
	 *                              tracing the noise-following split curve.
	 * @param minSide               minimum width or height of the polygon envelope.
	 *                              If the smaller envelope side is below this
	 *                              value, the polygon is not split further.
	 */
	public record PartitionParams(int maxRecursionLevel, double minArea, double maxPerimeterAreaRatio, double curveStep, double minSide) {
	}

	private record Work(Polygon polygon, int depth, boolean sideways) {
	}

	/** 2D simplex noise (Gustavson-style), with a seeded permutation table. */
	private static final class SimplexNoise2D {
		private static final double F2 = 0.5 * (Math.sqrt(3.0) - 1.0);
		private static final double G2 = (3.0 - Math.sqrt(3.0)) / 6.0;
		private static final int[][] GRAD3 = { { 1, 1, 0 }, { -1, 1, 0 }, { 1, -1, 0 }, { -1, -1, 0 }, { 1, 0, 1 }, { -1, 0, 1 }, { 1, 0, -1 }, { -1, 0, -1 },
				{ 0, 1, 1 }, { 0, -1, 1 }, { 0, 1, -1 }, { 0, -1, -1 } };

		private final int[] perm = new int[512];

		SimplexNoise2D(Random random) {
			int[] base = new int[256];
			for (int i = 0; i < 256; i++)
				base[i] = i;
			for (int i = 255; i > 0; i--) {
				int j = random.nextInt(i + 1);
				int tmp = base[i];
				base[i] = base[j];
				base[j] = tmp;
			}
			for (int i = 0; i < 512; i++)
				perm[i] = base[i & 255];
		}

		private static int fastFloor(double x) {
			int xi = (int) x;
			return x < xi ? xi - 1 : xi;
		}

		private static double dot2(int[] g, double x, double y) {
			return g[0] * x + g[1] * y;
		}

		double noise(double xin, double yin) {
			double s = (xin + yin) * F2;
			int i = fastFloor(xin + s);
			int j = fastFloor(yin + s);
			double t = (i + j) * G2;
			double x0 = xin - (i - t);
			double y0 = yin - (j - t);

			int i1, j1;
			if (x0 > y0) {
				i1 = 1;
				j1 = 0;
			} else {
				i1 = 0;
				j1 = 1;
			}

			double x1 = x0 - i1 + G2;
			double y1 = y0 - j1 + G2;
			double x2 = x0 - 1.0 + 2.0 * G2;
			double y2 = y0 - 1.0 + 2.0 * G2;

			int ii = i & 255;
			int jj = j & 255;
			int gi0 = perm[ii + perm[jj]] % 12;
			int gi1 = perm[ii + i1 + perm[jj + j1]] % 12;
			int gi2 = perm[ii + 1 + perm[jj + 1]] % 12;

			double n0, n1, n2;
			double t0 = 0.5 - x0 * x0 - y0 * y0;
			if (t0 < 0) {
				n0 = 0.0;
			} else {
				t0 *= t0;
				n0 = t0 * t0 * dot2(GRAD3[gi0], x0, y0);
			}
			double t1 = 0.5 - x1 * x1 - y1 * y1;
			if (t1 < 0) {
				n1 = 0.0;
			} else {
				t1 *= t1;
				n1 = t1 * t1 * dot2(GRAD3[gi1], x1, y1);
			}
			double t2 = 0.5 - x2 * x2 - y2 * y2;
			if (t2 < 0) {
				n2 = 0.0;
			} else {
				t2 *= t2;
				n2 = t2 * t2 * dot2(GRAD3[gi2], x2, y2);
			}
			return 70.0 * (n0 + n1 + n2);
		}
	}
}
