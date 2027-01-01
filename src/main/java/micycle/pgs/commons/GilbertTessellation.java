package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.SplittableRandom;
import java.util.TreeMap;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.operation.polygonize.Polygonizer;
import org.locationtech.jts.simplify.DouglasPeuckerSimplifier;

public class GilbertTessellation {

	private static final double TWO_PI = Math.PI * 2;

	/** Simulation steps per maximum domain dimension. */
	private static final int STEPS_PER_DIM = 500;

	/** Spatial grid cell size in simulation steps. */
	private static final int STEPS_PER_CELL = 4;

	/** Safety cap on simulation ticks. */
	private static final int MAX_TICKS = 1_000_000;

	/** Ignore intersections at the starting point of a growth step. */
	private static final double T_EPS = 1e-9;

	/** Relative tolerance for near-parallel segments. */
	private static final double PARALLEL_EPS = 1e-14;

	private static final GeometryFactory GF = new GeometryFactory();

	private final double width;
	private final double height;
	private final double maxDim;

	private final int nCracks;
	private final int arms;

	private final double[] angles;
	private final double velocityVariation;
	private final double curviness;
	private final double simplifyTolerance;
	private final long seed;

	private final double step;

	private final double invCellSize;
	private final int gridWidth;
	private final int gridHeight;

	/** Temporary simulation data. */
	private List<Segment>[] grid;

	private final List<Arm> armList = new ArrayList<>();

	/**
	 * Boundary junctions ordered counterclockwise. 0 = bottom, 1 = right, 2 = top,
	 * 3 = left.
	 */
	private final List<TreeMap<Double, Coordinate>> boundaryJunctions = new ArrayList<>(4);

	/** Reused for all collision queries. */
	private final Hit hit = new Hit();

	/** Prevents duplicate segment tests across neighboring grid cells. */
	private long queryStamp;

	private List<LineString> cachedRuns;
	private List<LineString> cachedBoundary;

	public GilbertTessellation(double width, double height, int nCracks, int arms, double[] angles, double velocityVariation, double curviness, long seed) {

		this(width, height, nCracks, arms, angles, velocityVariation, curviness, Math.max(width, height) / STEPS_PER_DIM, seed);
	}

	public GilbertTessellation(double width, double height, int nCracks, int arms, double[] angles, double velocityVariation, double curviness,
			double simplifyTolerance, long seed) {
		if (!(width > 0) || !(height > 0) || !Double.isFinite(width) || !Double.isFinite(height)) {
			throw new IllegalArgumentException("Domain dimensions must be finite and positive");
		}

		if (nCracks < 0) {
			throw new IllegalArgumentException("nCracks must be >= 0");
		}

		if (arms < 1) {
			throw new IllegalArgumentException("arms must be >= 1");
		}

		if (!Double.isFinite(velocityVariation) || !Double.isFinite(curviness) || !Double.isFinite(simplifyTolerance)) {
			throw new IllegalArgumentException("Simulation parameters must be finite");
		}

		this.width = width;
		this.height = height;
		this.maxDim = Math.max(width, height);

		this.nCracks = nCracks;
		this.arms = arms;

		this.angles = angles == null || angles.length == 0 ? null : angles.clone();

		if (this.angles != null) {
			for (double angle : this.angles) {
				if (!Double.isFinite(angle)) {
					throw new IllegalArgumentException("Angles must be finite");
				}
			}
		}

		this.velocityVariation = Math.min(Math.abs(velocityVariation), 0.95);
		this.curviness = Math.abs(curviness);
		this.simplifyTolerance = Math.max(0, simplifyTolerance);
		this.seed = seed;

		step = maxDim / STEPS_PER_DIM;

		if (!(step > 0)) {
			throw new IllegalArgumentException("Domain is too small");
		}

		invCellSize = 1.0 / (step * STEPS_PER_CELL);

		if (!Double.isFinite(invCellSize)) {
			throw new IllegalArgumentException("Domain is too small");
		}

		gridWidth = (int) (width * invCellSize) + 1;
		gridHeight = (int) (height * invCellSize) + 1;

		for (int i = 0; i < 4; i++) {
			boundaryJunctions.add(new TreeMap<>());
		}
	}

	/**
	 * Returns the crack arrangement as straight segments.
	 */
	public List<PEdge> compute() {
		ensureSimulated();
		return toEdges(cachedRuns);
	}

	/**
	 * Returns polygonal cells formed by the crack arrangement and domain boundary.
	 */
	@SuppressWarnings("unchecked")
	public List<Polygon> computePolygons() {
		ensureSimulated();

		final Polygonizer polygonizer = new Polygonizer();

		polygonizer.add(cachedRuns);
		polygonizer.add(cachedBoundary);

		final Collection<Polygon> polygons = polygonizer.getPolygons();
		return new ArrayList<>(polygons);
	}

	@SuppressWarnings("unchecked")
	private void ensureSimulated() {
		if (cachedRuns != null) {
			return;
		}

		grid = (List<Segment>[]) new List<?>[gridWidth * gridHeight];

		try {
			seedCracks();

			final List<Arm> active = new ArrayList<>(armList);

			int tick = 0;

			while (!active.isEmpty() && tick++ < MAX_TICKS) {
				final int size = active.size();
				int remaining = 0;

				/*
				 * Stable, in-place compaction. Preserves arm update order while removing
				 * stopped arms from subsequent simulation ticks.
				 */
				for (int i = 0; i < size; i++) {
					final Arm arm = active.get(i);

					if (advance(arm)) {
						active.set(remaining++, arm);
					}
				}

				if (remaining < size) {
					active.subList(remaining, size).clear();
				}
			}

			final List<LineString> runs = buildSimplifiedRuns();
			final List<LineString> boundary = buildBoundaryLines();

			cachedBoundary = boundary;
			cachedRuns = runs;

		} finally {
			// Only the resulting linework is needed after simulation.
			grid = null;
			hit.segment = null;
			armList.clear();

			for (TreeMap<Double, Coordinate> junctions : boundaryJunctions) {
				junctions.clear();
			}
		}
	}

	private void seedCracks() {

		/*
		 * Independent streams ensure that changing one parameter does not reshuffle the
		 * random values belonging to another parameter.
		 */
		final SplittableRandom root = new SplittableRandom(seed);

		final SplittableRandom positions = root.split();
		final SplittableRandom orientations = root.split();
		final SplittableRandom velocities = root.split();
		final SplittableRandom turns = root.split();

		final double armSpacing = TWO_PI / arms;

		for (int i = 0; i < nCracks; i++) {

			final double sx = positions.nextDouble(width);
			final double sy = positions.nextDouble(height);

			final double baseAngle = angles == null ? orientations.nextDouble(TWO_PI) : angles[orientations.nextInt(angles.length)];

			final double velocity = 1 + velocityVariation * velocities.nextDouble(-1.0, 1.0);

			final double turn = curviness * turns.nextDouble(-1.0, 1.0);

			final double ds = step * velocity;

			/*
			 * Angular displacement per tick.
			 *
			 * Equivalent to: omega = turn * TWO_PI / maxDim; delta = omega * ds;
			 */
			final double delta = turn * (TWO_PI / STEPS_PER_DIM) * velocity;

			if (!Double.isFinite(delta)) {
				throw new IllegalArgumentException("Curviness is too large");
			}

			final double cosDelta = Math.cos(delta);
			final double sinDelta = Math.sin(delta);

			final Coordinate origin = new Coordinate(sx, sy);

			for (int k = 0; k < arms; k++) {
				final double angle = baseAngle + k * armSpacing;

				armList.add(new Arm(origin, angle, ds, cosDelta, sinDelta, delta != 0));
			}
		}
	}

	/**
	 * Advances an arm by one simulation step.
	 *
	 * @return true if the arm is still growing
	 */
	private boolean advance(Arm arm) {

		final Coordinate p = arm.tip;

		final double px = p.x;
		final double py = p.y;

		/*
		 * Rotate the displacement vector incrementally instead of evaluating sin(theta)
		 * and cos(theta) on every tick.
		 */
		if (arm.curved) {
			final double dx = arm.dx;

			arm.dx = dx * arm.cosDelta - arm.dy * arm.sinDelta;
			arm.dy = dx * arm.sinDelta + arm.dy * arm.cosDelta;
		}

		final double dx = arm.dx;
		final double dy = arm.dy;

		final double qx = px + dx;
		final double qy = py + dy;

		double tStop = 1;
		int boundarySide = -1;

		// Domain boundary.

		if (dx > 0 && qx >= width) {
			tStop = (width - px) / dx;
			boundarySide = 1;

		} else if (dx < 0 && qx <= 0) {
			tStop = -px / dx;
			boundarySide = 3;
		}

		if (dy > 0 && qy >= height) {
			final double t = (height - py) / dy;

			if (t < tStop || boundarySide == -1) {
				tStop = t;
				boundarySide = 2;
			}

		} else if (dy < 0 && qy <= 0) {
			final double t = -py / dy;

			if (t < tStop || boundarySide == -1) {
				tStop = t;
				boundarySide = 0;
			}
		}

		tStop = Math.max(0, Math.min(1, tStop));

		// Only search the portion of the proposed step inside the domain.
		queryCollision(arm, px, py, dx, dy, tStop);

		final boolean collided = hit.segment != null;

		if (collided) {
			tStop = hit.t;
			boundarySide = -1;
		}

		if (tStop <= 0) {
			return false;
		}

		Coordinate end;

		if (collided) {
			final Segment target = hit.segment;

			/*
			 * Reuse existing coordinates when hitting a segment endpoint. Otherwise
			 * calculate the intersection once and share it between the terminating arm and
			 * the target arm.
			 */
			if (hit.u <= 0) {
				end = target.a;
			} else if (hit.u >= 1) {
				end = target.b;
			} else {
				end = new Coordinate(px + dx * tStop, py + dy * tStop);
			}

			target.arm.addJunction(target.index + hit.u, end);

		} else {
			double ex = px + dx * tStop;
			double ey = py + dy * tStop;

			/*
			 * Snap explicitly to the exact boundary coordinate rather than relying on
			 * floating-point interpolation to reproduce it.
			 */
			switch (boundarySide) {
				case 0 :
					ey = 0;
					break;
				case 1 :
					ex = width;
					break;
				case 2 :
					ey = height;
					break;
				case 3 :
					ex = 0;
					break;
			}

			ex = Math.max(0, Math.min(width, ex));
			ey = Math.max(0, Math.min(height, ey));

			end = new Coordinate(ex, ey);

			if (boundarySide != -1) {
				recordBoundaryJunction(boundarySide, end);
			}
		}

		if (p.equals2D(end)) {
			return false;
		}

		addSegment(arm, end);

		return !collided && boundarySide == -1;
	}

	private void queryCollision(Arm arm, double px, double py, double dx, double dy, double maxT) {

		hit.segment = null;
		hit.t = maxT;

		final long stamp = ++queryStamp;

		final double qx = px + dx * maxT;
		final double qy = py + dy * maxT;

		final double minX = Math.min(px, qx);
		final double maxX = Math.max(px, qx);
		final double minY = Math.min(py, qy);
		final double maxY = Math.max(py, qy);

		final int cx0 = cellX(minX);
		final int cx1 = cellX(maxX);
		final int cy0 = cellY(minY);
		final int cy1 = cellY(maxY);

		for (int cy = cy0; cy <= cy1; cy++) {
			final int row = cy * gridWidth;

			for (int cx = cx0; cx <= cx1; cx++) {
				final List<Segment> cell = grid[row + cx];

				if (cell == null) {
					continue;
				}

				for (int i = 0, n = cell.size(); i < n; i++) {
					final Segment s = cell.get(i);

					if (s.stamp == stamp) {
						continue;
					}

					s.stamp = stamp;

					// Ignore the arm's immediately preceding segment.
					if (s == arm.lastSegment) {
						continue;
					}

					// Cheap bounding-box rejection before exact intersection.
					if (s.maxX < minX || s.minX > maxX || s.maxY < minY || s.minY > maxY) {
						continue;
					}

					testIntersection(px, py, dx, dy, s);
				}
			}
		}
	}

	/**
	 * Tests a single candidate without allocating temporary arrays or intersection
	 * objects.
	 */
	private void testIntersection(double px, double py, double rx, double ry, Segment s) {

		final double sx = s.dx;
		final double sy = s.dy;

		final double cross1 = rx * sy;
		final double cross2 = ry * sx;
		final double denom = cross1 - cross2;

		/*
		 * A relative tolerance, rather than a fixed absolute threshold, makes the test
		 * less dependent on the scale of the domain.
		 */
		if (Math.abs(denom) <= PARALLEL_EPS * (Math.abs(cross1) + Math.abs(cross2))) {
			return;
		}

		final double wx = s.a.x - px;
		final double wy = s.a.y - py;

		final double t = (wx * sy - wy * sx) / denom;

		/*
		 * Accept t == 1. Previously a collision exactly at the end of a simulation step
		 * could be missed permanently.
		 */
		if (t <= T_EPS || t > hit.t) {
			return;
		}

		if (t == hit.t && hit.segment != null) {
			return;
		}

		final double u = (wx * ry - wy * rx) / denom;

		if (u < 0 || u > 1) {
			return;
		}

		hit.t = t;
		hit.u = u;
		hit.segment = s;
	}

	/**
	 * Appends a point and spatially indexes the newly formed segment.
	 */
	private void addSegment(Arm arm, Coordinate end) {

		final Segment segment = new Segment(arm, arm.pts.size() - 1, arm.tip, end);

		arm.pts.add(end);
		arm.tip = end;
		arm.lastSegment = segment;

		final int cx0 = cellX(segment.minX);
		final int cx1 = cellX(segment.maxX);
		final int cy0 = cellY(segment.minY);
		final int cy1 = cellY(segment.maxY);

		for (int cy = cy0; cy <= cy1; cy++) {
			final int row = cy * gridWidth;

			for (int cx = cx0; cx <= cx1; cx++) {
				final int index = row + cx;

				List<Segment> cell = grid[index];

				if (cell == null) {
					cell = new ArrayList<>(4);
					grid[index] = cell;
				}

				cell.add(segment);
			}
		}
	}

	private int cellX(double x) {
		return Math.max(0, Math.min(gridWidth - 1, (int) (x * invCellSize)));
	}

	private int cellY(double y) {
		return Math.max(0, Math.min(gridHeight - 1, (int) (y * invCellSize)));
	}

	/**
	 * Builds maximal crack runs between topological nodes.
	 *
	 * Junctions are consumed in sorted order, avoiding a separate TreeMap subrange
	 * lookup for each simulation segment.
	 */
	private List<LineString> buildSimplifiedRuns() {

		final List<LineString> lines = new ArrayList<>(armList.size());

		for (Arm arm : armList) {
			final List<Coordinate> pts = arm.pts;
			final int last = pts.size() - 1;

			if (last < 1) {
				continue;
			}

			/*
			 * Straight cracks need no Douglas-Peucker pass. Every intermediate simulation
			 * point is redundant except for actual junctions.
			 */
			if (!arm.curved && simplifyTolerance > 0) {
				Coordinate previous = pts.get(0);

				if (arm.junctions != null) {
					for (Coordinate junction : arm.junctions.values()) {
						addLine(lines, previous, junction);
						previous = junction;
					}
				}

				addLine(lines, previous, pts.get(last));
				continue;
			}

			if (arm.junctions == null || arm.junctions.isEmpty()) {
				addRun(lines, pts);
				continue;
			}

			final Iterator<Map.Entry<Double, Coordinate>> iterator = arm.junctions.entrySet().iterator();

			Map.Entry<Double, Coordinate> junction = iterator.next();

			List<Coordinate> run = new ArrayList<>();
			run.add(pts.get(0));

			for (int i = 1; i <= last; i++) {

				/*
				 * Includes junctions exactly at existing path vertices, which open subMap
				 * bounds would otherwise miss.
				 */
				while (junction != null && junction.getKey() <= i) {
					final Coordinate node = junction.getValue();

					appendDistinct(run, node);
					addRun(lines, run);

					run = new ArrayList<>();
					run.add(node);

					junction = iterator.hasNext() ? iterator.next() : null;
				}

				appendDistinct(run, pts.get(i));
			}

			addRun(lines, run);
		}

		return lines;
	}

	private void addRun(List<LineString> lines, List<Coordinate> run) {
		final int size = run.size();

		if (size < 2) {
			return;
		}

		if (size == 2) {
			addLine(lines, run.get(0), run.get(1));
			return;
		}

		final LineString raw = GF.createLineString(run.toArray(new Coordinate[0]));

		if (simplifyTolerance <= 0) {
			lines.add(raw);
			return;
		}

		final LineString simplified = (LineString) DouglasPeuckerSimplifier.simplify(raw, simplifyTolerance);

		/*
		 * Do not allow simplification to collapse a small closed run, for example one
		 * created by a self-intersection.
		 */
		if (simplified.isEmpty() || simplified.getNumPoints() < 2 || (raw.isClosed() && simplified.getNumPoints() < 4)) {
			lines.add(raw);
		} else {
			lines.add(simplified);
		}
	}

	private static void appendDistinct(List<Coordinate> points, Coordinate point) {

		if (points.isEmpty() || !points.get(points.size() - 1).equals2D(point)) {
			points.add(point);
		}
	}

	private static void addLine(List<LineString> lines, Coordinate from, Coordinate to) {

		if (!from.equals2D(to)) {
			lines.add(GF.createLineString(new Coordinate[] { from, to }));
		}
	}

	private void recordBoundaryJunction(int side, Coordinate p) {
		final double position;

		switch (side) {
			case 0 :
				position = p.x;
				break;
			case 1 :
				position = p.y;
				break;
			case 2 :
				position = -p.x;
				break;
			case 3 :
				position = -p.y;
				break;
			default :
				throw new IllegalArgumentException("Invalid side: " + side);
		}

		boundaryJunctions.get(side).put(position, p);
	}

	/**
	 * Produces individually noded boundary edges for the polygonizer.
	 */
	private List<LineString> buildBoundaryLines() {

		final List<LineString> lines = new ArrayList<>();

		final Coordinate[] corners = { new Coordinate(0, 0), new Coordinate(width, 0), new Coordinate(width, height), new Coordinate(0, height) };

		for (int side = 0; side < 4; side++) {
			Coordinate previous = corners[side];

			for (Coordinate point : boundaryJunctions.get(side).values()) {
				addLine(lines, previous, point);
				previous = point;
			}

			addLine(lines, previous, corners[(side + 1) % 4]);
		}

		return lines;
	}

	private static List<PEdge> toEdges(List<LineString> lines) {
		int count = 0;

		for (LineString line : lines) {
			count += line.getNumPoints() - 1;
		}

		final List<PEdge> edges = new ArrayList<>(count);

		for (LineString line : lines) {
			Coordinate previous = line.getCoordinateN(0);

			for (int i = 1, n = line.getNumPoints(); i < n; i++) {
				final Coordinate current = line.getCoordinateN(i);

				edges.add(new PEdge(previous.x, previous.y, current.x, current.y));

				previous = current;
			}
		}

		return edges;
	}

	/**
	 * One growing ray of a crack.
	 */
	private static final class Arm {

		final List<Coordinate> pts = new ArrayList<>();

		/** Lazily allocated, since not every arm receives a junction. */
		TreeMap<Double, Coordinate> junctions;

		Coordinate tip;
		Segment lastSegment;

		/** Current per-tick displacement vector. */
		double dx;
		double dy;

		/** Precomputed rotation for each growth tick. */
		final double cosDelta;
		final double sinDelta;

		final boolean curved;

		Arm(Coordinate origin, double angle, double ds, double cosDelta, double sinDelta, boolean curved) {

			tip = origin;

			dx = Math.cos(angle) * ds;
			dy = Math.sin(angle) * ds;

			this.cosDelta = cosDelta;
			this.sinDelta = sinDelta;
			this.curved = curved;

			pts.add(origin);
		}

		void addJunction(double position, Coordinate point) {
			if (junctions == null) {
				junctions = new TreeMap<>();
			}

			junctions.put(position, point);
		}
	}

	/**
	 * A segment is allocated once and shared between all overlapping grid cells.
	 * Frequently accessed geometric quantities are precomputed.
	 */
	private static final class Segment {

		final Arm arm;
		final int index;

		final Coordinate a;
		final Coordinate b;

		final double dx;
		final double dy;

		final double minX;
		final double minY;
		final double maxX;
		final double maxY;

		long stamp;

		Segment(Arm arm, int index, Coordinate a, Coordinate b) {
			this.arm = arm;
			this.index = index;

			this.a = a;
			this.b = b;

			dx = b.x - a.x;
			dy = b.y - a.y;

			minX = Math.min(a.x, b.x);
			minY = Math.min(a.y, b.y);
			maxX = Math.max(a.x, b.x);
			maxY = Math.max(a.y, b.y);
		}
	}

	/**
	 * Reusable result of a collision query.
	 */
	private static final class Hit {
		double t;
		double u;
		Segment segment;
	}
}