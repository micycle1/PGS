package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;

/**
 * Generates <i>Substrate</i>-style crack patterns within a rectangular domain.
 * Initial seed cracks grow bidirectionally from random interior points until
 * they encounter an existing crack or the domain boundary. Subsequent cracks
 * originate at points sampled uniformly along the existing crack network and
 * grow approximately perpendicular to their parent.
 * <p>
 * An optional minimum spacing constraint suppresses short cracks, closely
 * spaced junctions and narrow slivers formed by neighbouring, approximately
 * parallel cracks. Candidates violating these constraints are rejected before
 * being added to the network.
 * <p>
 * Inspired by Jared Tarbell's <i>Substrate</i> (2003). Unlike the original
 * raster-based implementation, this implementation uses analytic ray–segment
 * intersections and sequential growth, with each crack reaching its terminal
 * length before the next is spawned.
 * <p>
 * Collision detection and geometric proximity queries are accelerated using
 * an adaptive uniform spatial grid. Generation is incremental and deterministic
 * for a given seed and sequence of generation requests.
 *
 * @author Michael Carleton
 * @since 2.3
 */
public class SubstrateCracks {

	/** Minimum numerical crack length relative to the maximum domain dimension. */
	private static final double MIN_LENGTH_FRACTION = 1e-4;

	/** Maximum consecutive unsuccessful placement attempts. */
	private static final int MAX_ATTEMPTS = 150;

	/** Sine of the maximum angle between approximately parallel cracks. */
	private static final double PARALLEL_SIN = Math.sin(Math.toRadians(10));

	/** Angular tolerance for detecting numerically parallel directions. */
	private static final double PARALLEL_EPS = 1e-12;

	/** Geometric tolerance in normalised domain coordinates. */
	private static final double EPS = 1e-12;

	/** Maximum number of spatial grid cells along either axis. */
	private static final int MAX_GRID_RESOLUTION = 1024;

	private static final double TWO_PI = 2 * Math.PI;

	/** Domain dimensions normalised by the maximum dimension. */
	private final double width, height;
	private final double scale;

	private final int initialCracks;
	private final double angleVariance;
	private final double minSpacing;
	private final double minSpacingSq;
	private final double minLength;

	private final SplittableRandom random;
	private final List<Crack> cracks = new ArrayList<>();

	private double totalLength;
	private long queryId;

	private SpatialGrid grid;

	/** Reusable traversal state; avoids allocations during spatial queries. */
	private final GridWalker walker = new GridWalker();

	/**
	 * Constructs a crack generator without additional geometric spacing
	 * constraints.
	 *
	 * @param width         width of the domain
	 * @param height        height of the domain
	 * @param initialCracks number of bidirectional seed cracks (>= 1)
	 * @param angleVariance maximum absolute angular deviation, in radians,
	 *                      from a perfect right angle
	 * @param seed          random seed
	 */
	public SubstrateCracks(double width, double height, int initialCracks, double angleVariance, long seed) {
		this(width, height, initialCracks, angleVariance, 0, seed);
	}

	/**
	 * Constructs a crack generator with optional geometric spacing constraints.
	 * <p>
	 * A positive minimum spacing enforces:
	 * <ul>
	 * <li>A minimum crack length.</li>
	 * <li>A minimum distance between crack endpoints and existing junctions.</li>
	 * <li>A minimum separation between approximately parallel cracks over
	 * sufficiently long overlapping portions.</li>
	 * </ul>
	 * The spacing is specified in domain coordinates. A value of approximately
	 * two to three times the intended rendering stroke weight is a useful
	 * starting point for avoiding visually merged lines.
	 *
	 * @param width         width of the domain
	 * @param height        height of the domain
	 * @param initialCracks number of seed cracks grown bidirectionally from
	 *                      random interior points at random angles (>= 1)
	 * @param angleVariance maximum absolute angular deviation, in radians,
	 *                      from a perfect right angle when spawning from a
	 *                      parent (0 gives strictly perpendicular cracks)
	 * @param minSpacing    minimum feature spacing in domain coordinates;
	 *                      0 disables additional spacing constraints
	 * @param seed          random seed
	 */
	public SubstrateCracks(double width, double height, int initialCracks, double angleVariance, double minSpacing,
			long seed) {
		if (!Double.isFinite(width) || width <= 0 || !Double.isFinite(height) || height <= 0) {
			throw new IllegalArgumentException("Domain dimensions must be finite and positive.");
		}
		if (initialCracks < 1) {
			throw new IllegalArgumentException("At least one initial crack is required.");
		}
		if (!Double.isFinite(angleVariance) || angleVariance < 0) {
			throw new IllegalArgumentException("Angle variance must be finite and non-negative.");
		}
		if (!Double.isFinite(minSpacing) || minSpacing < 0) {
			throw new IllegalArgumentException("Minimum spacing must be finite and non-negative.");
		}

		scale = Math.max(width, height);

		this.width = width / scale;
		this.height = height / scale;
		this.initialCracks = initialCracks;
		this.angleVariance = angleVariance;
		this.minSpacing = minSpacing / scale;

		minSpacingSq = this.minSpacing * this.minSpacing;
		minLength = Math.max(MIN_LENGTH_FRACTION, this.minSpacing);

		random = new SplittableRandom(seed);
		grid = new SpatialGrid(this.width, this.height, 1);
	}

	/**
	 * Grows the crack network until {@code n} cracks have been placed or the
	 * consecutive placement attempt budget is exhausted. Previously generated
	 * cracks are retained between calls.
	 * <p>
	 * If fewer cracks are requested than have already been generated, the
	 * corresponding prefix of the existing network is returned.
	 *
	 * @param n target number of cracks
	 * @return up to {@code n} non-crossing segments in generation order
	 */
	public List<PEdge> getCracks(final int n) {
		if (n < 0) {
			throw new IllegalArgumentException("Number of cracks must be non-negative.");
		}

		int failures = 0;

		while (cracks.size() < n && failures < MAX_ATTEMPTS) {
			if (addCrack()) {
				failures = 0;
			} else {
				failures++;
			}
		}

		final int count = Math.min(n, cracks.size());
		final List<PEdge> edges = new ArrayList<>(count);

		for (int i = 0; i < count; i++) {
			final Crack c = cracks.get(i);

			final double x1 = clamp(c.x, width) * scale;
			final double y1 = clamp(c.y, height) * scale;
			final double x2 = clamp(c.endX(), width) * scale;
			final double y2 = clamp(c.endY(), height) * scale;

			edges.add(new PEdge(x1, y1, x2, y2));
		}

		return edges;
	}

	private boolean addCrack() {
		if (cracks.size() < initialCracks) {
			return addSeedCrack();
		}

		// A single random draw determines both the parent and spawn position.
		final double r = random.nextDouble(totalLength);
		final int index = findCrack(r);
		final Crack parent = cracks.get(index);

		final double start = index == 0 ? 0 : cracks.get(index - 1).cumulativeLength;
		final double distance = Math.min(r - start, parent.length);

		// Reject origins too close to either endpoint of the parent.
		if (distance < minSpacing || parent.length - distance < minSpacing) {
			return false;
		}

		final double ox = parent.x + parent.dx * distance;
		final double oy = parent.y + parent.dy * distance;

		// Existing junctions are represented by endpoints of other cracks.
		if (minSpacing > 0 && nearEndpoint(ox, oy)) {
			return false;
		}

		// Rotate the parent direction by exactly ±90°.
		double dx, dy;

		if (random.nextBoolean()) {
			dx = -parent.dy;
			dy = parent.dx;
		} else {
			dx = parent.dy;
			dy = -parent.dx;
		}

		if (angleVariance != 0) {
			final double jitter = (2 * random.nextDouble() - 1) * angleVariance;
			final double cos = Math.cos(jitter);
			final double sin = Math.sin(jitter);

			final double x = dx * cos - dy * sin;
			final double y = dx * sin + dy * cos;
			final double invLength = 1.0 / Math.sqrt(x * x + y * y);

			dx = x * invLength;
			dy = y * invLength;

			if (Math.abs(dx * parent.dy - dy * parent.dx) < PARALLEL_EPS) {
				return false;
			}
		}

		final double length = cast(ox, oy, dx, dy, parent, minLength);

		if (length < minLength) {
			return false;
		}

		if (minSpacing > 0) {
			final double ex = ox + dx * length;
			final double ey = oy + dy * length;

			if (nearEndpoint(ex, ey)) {
				return false;
			}

			if (tooCloseParallel(ox, oy, dx, dy, length)) {
				return false;
			}
		}

		addSegment(ox, oy, dx, dy, length);
		return true;
	}

	/**
	 * Grows a seed crack in both directions, ensuring that neither endpoint
	 * terminates freely within the domain.
	 */
	private boolean addSeedCrack() {
		final double ox = random.nextDouble() * width;
		final double oy = random.nextDouble() * height;

		final double theta = random.nextDouble(TWO_PI);
		final double dx = Math.cos(theta);
		final double dy = Math.sin(theta);

		final double forward = cast(ox, oy, dx, dy, null, 0);
		final double backward = cast(ox, oy, -dx, -dy, null, 0);

		if (forward <= EPS || backward <= EPS) {
			return false;
		}

		final double length = forward + backward;

		if (length < minLength) {
			return false;
		}

		final double x = ox - dx * backward;
		final double y = oy - dy * backward;

		if (minSpacing > 0) {
			final double ex = ox + dx * forward;
			final double ey = oy + dy * forward;

			if (nearEndpoint(x, y) || nearEndpoint(ex, ey)) {
				return false;
			}

			if (tooCloseParallel(x, y, dx, dy, length)) {
				return false;
			}
		}

		addSegment(x, y, dx, dy, length);
		return true;
	}

	private void addSegment(double x, double y, double dx, double dy, double length) {
		totalLength += length;

		final Crack crack = new Crack(x, y, dx, dy, length, totalLength);
		cracks.add(crack);

		if (grid.shouldRefine(cracks.size(), minSpacing)) {
			int resolution = grid.resolution;

			do {
				resolution <<= 1;
			} while (resolution < 8 && resolution < MAX_GRID_RESOLUTION
					&& minSpacing <= 0.25 / resolution);

			grid = new SpatialGrid(width, height, resolution);

			for (int i = 0; i < cracks.size(); i++) {
				grid.insert(cracks.get(i), walker);
			}
		} else {
			grid.insert(crack, walker);
		}
	}

	/**
	 * Finds the crack containing the specified distance along the concatenation
	 * of all cracks. Sampling this distance uniformly gives each crack a
	 * selection probability proportional to its length.
	 */
	private int findCrack(double distance) {
		int lo = 0;
		int hi = cracks.size() - 1;

		while (lo < hi) {
			final int mid = (lo + hi) >>> 1;

			if (cracks.get(mid).cumulativeLength <= distance) {
				lo = mid + 1;
			} else {
				hi = mid;
			}
		}

		return lo;
	}

	/**
	 * Casts a ray until it encounters an existing crack or the domain boundary.
	 * Grid cells are traversed in increasing distance from the origin.
	 *
	 * @param rejectBelow early termination distance for candidates that are
	 *                    already too short to accept
	 */
	private double cast(double ox, double oy, double dx, double dy, Crack parent, double rejectBelow) {
		double tHit = boundaryDistance(ox, oy, dx, dy);

		if (tHit < rejectBelow || cracks.isEmpty()) {
			return tHit;
		}

		final long id = ++queryId;
		walker.init(grid, ox, oy, dx, dy);

		do {
			final ArrayList<Crack> cell = grid.cells[walker.index()];

			if (cell != null) {
				for (int i = 0, n = cell.size(); i < n; i++) {
					final Crack c = cell.get(i);

					if (c == parent || c.lastQuery == id) {
						continue;
					}

					c.lastQuery = id;
					tHit = intersect(ox, oy, dx, dy, c, tHit);

					if (tHit < rejectBelow || tHit <= 0) {
						return tHit;
					}
				}
			}
		} while (walker.advance(tHit));

		return tHit;
	}

	/**
	 * Returns whether a proposed junction lies within the exclusion radius of
	 * an existing endpoint. Every interior junction is represented by at least
	 * one crack endpoint, so explicit subdivision is unnecessary.
	 */
	private boolean nearEndpoint(double x, double y) {
		final ArrayList<Crack> cell = grid.cell(x, y);

		if (cell == null) {
			return false;
		}

		for (int i = 0, n = cell.size(); i < n; i++) {
			final Crack c = cell.get(i);

			double dx = x - c.x;
			double dy = y - c.y;

			if (dx * dx + dy * dy < minSpacingSq) {
				return true;
			}

			dx = x - c.endX();
			dy = y - c.endY();

			if (dx * dx + dy * dy < minSpacingSq) {
				return true;
			}
		}

		return false;
	}

	/**
	 * Checks the completed candidate for sustained proximity to approximately
	 * parallel cracks. Validation is performed after collision detection so
	 * that geometry beyond the candidate's terminal point is ignored.
	 */
	private boolean tooCloseParallel(double x, double y, double dx, double dy, double length) {
		final long id = ++queryId;
		walker.init(grid, x, y, dx, dy);

		do {
			final ArrayList<Crack> cell = grid.cells[walker.index()];

			if (cell != null) {
				for (int i = 0, n = cell.size(); i < n; i++) {
					final Crack c = cell.get(i);

					if (c.lastQuery == id) {
						continue;
					}

					c.lastQuery = id;

					if (tooCloseParallel(x, y, dx, dy, length, c)) {
						return true;
					}
				}
			}
		} while (walker.advance(length));

		return false;
	}

	/**
	 * Returns whether an existing crack runs within the candidate's clearance
	 * distance for a longitudinal overlap of at least {@code minSpacing}.
	 * <p>
	 * The existing segment is projected onto the candidate's local coordinate
	 * system. Its perpendicular separation varies linearly along the projected
	 * overlap, permitting the close-proximity interval to be calculated
	 * analytically.
	 */
	private boolean tooCloseParallel(double x, double y, double dx, double dy, double length, Crack s) {
		final double cross = dx * s.dy - dy * s.dx;

		if (Math.abs(cross) > PARALLEL_SIN) {
			return false;
		}

		final double px = s.x - x;
		final double py = s.y - y;
		final double dot = dx * s.dx + dy * s.dy;

		// Project the existing segment onto the candidate's longitudinal axis.
		final double a = px * dx + py * dy;
		final double b = a + s.length * dot;

		final double lo = Math.max(0, Math.min(a, b));
		final double hi = Math.min(length, Math.max(a, b));

		if (hi - lo < minSpacing) {
			return false;
		}

		// Signed perpendicular distance at the existing segment's origin.
		final double offset = dx * py - dy * px;

		if (Math.abs(cross) < PARALLEL_EPS) {
			return Math.abs(offset) < minSpacing;
		}

		final double slope = cross / dot;

		// Separation at either end of the overlapping interval.
		final double d0 = offset + slope * (lo - a);
		final double d1 = offset + slope * (hi - a);

		if ((d0 >= minSpacing && d1 >= minSpacing) || (d0 <= -minSpacing && d1 <= -minSpacing)) {
			return false;
		}

		if (Math.abs(d0) < minSpacing && Math.abs(d1) < minSpacing) {
			return true;
		}

		// Clip the overlap to the interval satisfying |separation| < spacing.
		final double t0 = a + (-minSpacing - offset) / slope;
		final double t1 = a + (minSpacing - offset) / slope;

		final double closeLo = Math.max(lo, Math.min(t0, t1));
		final double closeHi = Math.min(hi, Math.max(t0, t1));

		return closeHi - closeLo >= minSpacing;
	}

	/**
	 * Distance along a ray to the first domain boundary.
	 */
	private double boundaryDistance(double ox, double oy, double dx, double dy) {
		double t = Double.POSITIVE_INFINITY;

		if (dx > 0) {
			t = (width - ox) / dx;
		} else if (dx < 0) {
			t = -ox / dx;
		}

		if (dy > 0) {
			t = Math.min(t, (height - oy) / dy);
		} else if (dy < 0) {
			t = Math.min(t, -oy / dy);
		}

		return Math.max(0, t);
	}

	/**
	 * Returns the distance to the ray–segment intersection, or {@code maxT}
	 * if no nearer intersection exists. Both direction vectors are normalised.
	 * <p>
	 * Intersection parameters are tested before division, avoiding division
	 * altogether for rejected candidates.
	 */
	private static double intersect(double ox, double oy, double dx, double dy, Crack s, double maxT) {
		final double denom = dx * s.dy - dy * s.dx;
		final double px = s.x - ox;
		final double py = s.y - oy;

		final double tNum = px * s.dy - py * s.dx;

		if (Math.abs(denom) < PARALLEL_EPS) {
			if (Math.abs(tNum) <= EPS) {
				// Conservatively handle collinear and nearly collinear overlap.
				final double a = px * dx + py * dy;
				final double b = a + s.length * (s.dx * dx + s.dy * dy);

				if (Math.max(a, b) >= -EPS) {
					return Math.min(maxT, Math.max(0, Math.min(a, b)));
				}

				return maxT;
			}

			if (denom == 0) {
				return maxT;
			}
		}

		if (denom > 0) {
			if (tNum < -EPS * denom || tNum >= maxT * denom) {
				return maxT;
			}
		} else {
			if (tNum > -EPS * denom || tNum <= maxT * denom) {
				return maxT;
			}
		}

		final double uNum = px * dy - py * dx;

		if (denom > 0) {
			if (uNum < -EPS * denom || uNum > (s.length + EPS) * denom) {
				return maxT;
			}
		} else {
			if (uNum > -EPS * denom || uNum < (s.length + EPS) * denom) {
				return maxT;
			}
		}

		return Math.max(0, tNum / denom);
	}

	private static double clamp(double value, double max) {
		return Math.max(0, Math.min(max, value));
	}

	/**
	 * Parametric segment with a unit direction vector and a cached cumulative
	 * length for length-weighted sampling.
	 */
	private static final class Crack {

		final double x, y;
		final double dx, dy;
		final double length;
		final double cumulativeLength;

		/** Prevents duplicate tests during spatial queries. */
		long lastQuery;

		Crack(double x, double y, double dx, double dy, double length, double cumulativeLength) {
			this.x = x;
			this.y = y;
			this.dx = dx;
			this.dy = dy;
			this.length = length;
			this.cumulativeLength = cumulativeLength;
		}

		double endX() {
			return x + dx * length;
		}

		double endY() {
			return y + dy * length;
		}
	}

	/**
	 * Append-only, adaptive uniform spatial grid. Each crack is indexed in the
	 * cells it traverses together with a one-cell halo, allowing collision
	 * detection, endpoint proximity and parallel clearance queries to share
	 * the same index.
	 * <p>
	 * Refinement is limited by the minimum spacing so that the halo always
	 * covers the required geometric clearance.
	 */
	private static final class SpatialGrid {

		final int resolution;
		final int cols, rows;
		final double cellSize;
		final ArrayList<Crack>[] cells;

		@SuppressWarnings("unchecked")
		SpatialGrid(double width, double height, int resolution) {
			this.resolution = resolution;
			cellSize = 1.0 / resolution;

			cols = Math.max(1, (int) Math.ceil(width * resolution));
			rows = Math.max(1, (int) Math.ceil(height * resolution));

			cells = (ArrayList<Crack>[]) new ArrayList<?>[cols * rows];
		}

		boolean shouldRefine(int size, double minSpacing) {
			if (resolution >= MAX_GRID_RESOLUTION) {
				return false;
			}

			// The refined cell size must remain at least twice the clearance.
			if (minSpacing > cellSize * 0.25) {
				return false;
			}

			return size >= Math.max(64, 4 * cells.length);
		}

		ArrayList<Crack> cell(double x, double y) {
			return cells[row(y) * cols + column(x)];
		}

		void insert(Crack c, GridWalker walker) {
			walker.init(this, c.x, c.y, c.dx, c.dy);

			do {
				insertNeighbourhood(walker.ix, walker.iy, c);
			} while (walker.advance(c.length));
		}

		/**
		 * Indexes a crack in the current cell and its immediate neighbours.
		 * The halo also handles segments lying on cell boundaries and rays
		 * passing exactly through grid corners.
		 */
		private void insertNeighbourhood(int ix, int iy, Crack c) {
			final int minX = Math.max(0, ix - 1);
			final int maxX = Math.min(cols - 1, ix + 1);
			final int minY = Math.max(0, iy - 1);
			final int maxY = Math.min(rows - 1, iy + 1);

			for (int y = minY; y <= maxY; y++) {
				final int offset = y * cols;

				for (int x = minX; x <= maxX; x++) {
					final int index = offset + x;
					ArrayList<Crack> cell = cells[index];

					if (cell == null) {
						cells[index] = cell = new ArrayList<>(4);
					}

					// Insertion is sequential, so any previous occurrence of
					// this crack must be the last entry in the cell.
					if (cell.isEmpty() || cell.get(cell.size() - 1) != c) {
						cell.add(c);
					}
				}
			}
		}

		int column(double x) {
			return Math.max(0, Math.min(cols - 1, (int) (x * resolution)));
		}

		int row(double y) {
			return Math.max(0, Math.min(rows - 1, (int) (y * resolution)));
		}
	}

	/**
	 * Reusable two-dimensional Amanatides–Woo grid traversal. Cells are
	 * visited in increasing parametric distance along a ray.
	 */
	private static final class GridWalker {

		private SpatialGrid grid;

		private int ix, iy;
		private int stepX, stepY;

		private double nextX, nextY;
		private double deltaX, deltaY;

		void init(SpatialGrid grid, double ox, double oy, double dx, double dy) {
			this.grid = grid;

			ix = grid.column(ox);
			iy = grid.row(oy);

			stepX = dx > 0 ? 1 : dx < 0 ? -1 : 0;
			stepY = dy > 0 ? 1 : dy < 0 ? -1 : 0;

			deltaX = stepX == 0 ? Double.POSITIVE_INFINITY : grid.cellSize / Math.abs(dx);
			deltaY = stepY == 0 ? Double.POSITIVE_INFINITY : grid.cellSize / Math.abs(dy);

			nextX = firstCrossing(ox, dx, ix, stepX);
			nextY = firstCrossing(oy, dy, iy, stepY);
		}

		int index() {
			return iy * grid.cols + ix;
		}

		/**
		 * Advances to the next cell unless its entrance lies beyond the
		 * requested traversal distance.
		 */
		boolean advance(double maxT) {
			if (Math.min(nextX, nextY) > maxT + EPS) {
				return false;
			}

			if (nextX < nextY) {
				ix += stepX;
				nextX += deltaX;
			} else if (nextY < nextX) {
				iy += stepY;
				nextY += deltaY;
			} else {
				ix += stepX;
				iy += stepY;
				nextX += deltaX;
				nextY += deltaY;
			}

			return ix >= 0 && ix < grid.cols && iy >= 0 && iy < grid.rows;
		}

		private double firstCrossing(double origin, double direction, int index, int step) {
			if (step == 0) {
				return Double.POSITIVE_INFINITY;
			}

			final double boundary = (step > 0 ? index + 1 : index) * grid.cellSize;
			return Math.max(0, (boundary - origin) / direction);
		}
	}
}