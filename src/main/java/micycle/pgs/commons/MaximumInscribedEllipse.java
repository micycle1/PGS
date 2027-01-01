package micycle.pgs.commons;

import org.locationtech.jts.algorithm.MinimumDiameter;
import org.locationtech.jts.geom.*;

import java.util.Arrays;
import java.util.Comparator;
import java.util.PriorityQueue;

import static java.lang.Math.*;

/**
 * Computes a maximum-area ellipse contained in a JTS polygon.
 * <p>
 * Supports convex and concave polygons, including holes. The returned ellipse
 * may have any center, orientation and aspect ratio.
 * <p>
 * The algorithm transforms candidate ellipses into circles using
 * area-preserving affine transforms. It performs branch-and-bound over ellipse
 * aspect ratio and orientation, with an inner branch-and-bound search for the
 * maximum inscribed circle in each transformed polygon.
 * <p>
 * The search is globally convergent to the supplied tolerance, subject to
 * double-precision arithmetic and provided the computational budget is not
 * exhausted. If the budget is exhausted, the best ellipse found is returned
 * along with an upper bound on the possible optimal area.
 *
 * <h2>Tolerance</h2> The tolerance is an absolute distance in the polygon
 * coordinate system. It bounds the remaining error in equivalent radius:
 *
 * <pre>{@code
 * equivalentRadius = sqrt(semiMajor * semiMinor)
 * }</pre>
 *
 * This is the radius of a circle having the same area as the ellipse. It does
 * not independently bound center position, orientation, or axis lengths.
 *
 * <h2>Example</h2>
 *
 * <pre>{@code
 * var result = MaximumInscribedEllipse.solve(polygon, 0.1);
 *
 * System.out.println(result.area());
 * System.out.println(result.radiusGap());
 * }</pre>
 *
 * <p>
 * The input polygon must be valid, non-empty and have positive area. The input
 * geometry is not modified.
 */
public final class MaximumInscribedEllipse {

	private static final double HALF_PI = PI * 0.5;
	/**
	 * Number of sampled polygon-width directions used only to tighten outer
	 * shape-search upper bounds. Must be even, since direction i + WIDTH_DIRECTIONS
	 * / 2 is perpendicular to direction i.
	 */
	private static final int DIRECTIONS = 16;
	// Number of polygon segments per BVH leaf.
	private static final int LEAF_SIZE = 8;

	// Absolute radius tolerance, in normalized coordinates.
	private final double tolerance;
	private final long budget;
	private long tests;
	private int evaluations;

	// Original coordinates, normalized to unit envelope diagonal.
	private final double[] ox;
	private final double[] oy;
	// Reusable transformed coordinates.
	private final double[] tx;
	private final double[] ty;
	// Directed polygon segments: vertex i -> vertex next[i].
	private final int[] next;
	private final int size;
	// Per-evaluation transformed segment data, filled during refit.
	private final double[] segmentDX;
	private final double[] segmentDY;
	private final double[] segmentLengthSquared;
	private final double[] segmentInvLengthSquared;

	private final double originX;
	private final double originY;
	private final double scale;
	private final Node root;

	// Global incumbent, in normalized original coordinates.
	private double bestRadius;
	private double bestX;
	private double bestY;
	private double bestK = 1.0;
	private double bestAngle;

	// Absolute radius upper bound from polygon area.
	private final double areaRadius;

	// Precomputed directional widths.
	private final double[] dirX = new double[DIRECTIONS];
	private final double[] dirY = new double[DIRECTIONS];
	private final double[] halfWidth = new double[DIRECTIONS];
	private final double[] halfWidthSquared = new double[DIRECTIONS];
	private final double initialAngle;

	// Upper bound of regions removed within tolerance.
	private double discardedUpper;

	// Current affine transformation.
	private double currentK;
	private double currentAngle;
	private double currentRootK;
	private double currentCos;
	private double currentSin;

	// Current largest-circle search.
	private double localRadius;

	// Scratch variables for signed-distance queries.
	private double nearestSquared;
	private boolean inside;

	private record ShapeBox(double kMin, double kMax, double angle, double halfAngle, double upper) {
	}

	private final PriorityQueue<ShapeBox> shapes = new PriorityQueue<>(Comparator.comparingDouble(ShapeBox::upper).reversed());
	private final CellHeap cells = new CellHeap();

	/**
	 * Solve to the specified absolute tolerance, without an explicit computational
	 * budget.
	 */
	public static Result solve(Polygon polygon, double tolerance) {
		return solve(polygon, tolerance, Long.MAX_VALUE);
	}

	/**
	 * @param polygon          valid, non-empty JTS polygon
	 * @param tolerance        absolute tolerance on the equivalent radius
	 *                         sqrt(semiMajor * semiMinor), in input units
	 * @param maxDistanceTests computational budget
	 */
	public static Result solve(Polygon polygon, double tolerance, long maxDistanceTests) {
		if (polygon == null || polygon.isEmpty() || polygon.getArea() <= 0.0 || !polygon.isValid()) {
			throw new IllegalArgumentException("Expected a valid, non-empty polygon");
		}
		if (!(tolerance > 0.0) || !Double.isFinite(tolerance)) {
			throw new IllegalArgumentException("Tolerance must be finite and positive");
		}
		if (maxDistanceTests < 3) {
			throw new IllegalArgumentException("Distance-test budget must be at least 3");
		}

		return new MaximumInscribedEllipse(polygon, tolerance, maxDistanceTests).run();
	}

	private MaximumInscribedEllipse(Polygon polygon, double tolerance, long budget) {
		this.budget = budget;

		Envelope envelope = polygon.getEnvelopeInternal();
		originX = envelope.getMinX() + envelope.getWidth() * 0.5;
		originY = envelope.getMinY() + envelope.getHeight() * 0.5;
		scale = hypot(envelope.getWidth(), envelope.getHeight());

		// Coordinates are normalized by the envelope diagonal, so the tolerance is too.
		this.tolerance = tolerance / scale;

		areaRadius = sqrt(polygon.getArea() / PI) / scale;

		size = polygon.getNumPoints() - polygon.getNumInteriorRing() - 1;
		ox = new double[size];
		oy = new double[size];
		tx = new double[size];
		ty = new double[size];
		next = new int[size];
		segmentDX = new double[size];
		segmentDY = new double[size];
		segmentLengthSquared = new double[size];
		segmentInvLengthSquared = new double[size];

		int offset = readRing(polygon.getExteriorRing(), 0);
		for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
			offset = readRing(polygon.getInteriorRingN(i), offset);
		}

		root = new Node(0, size);

		// A guaranteed interior seed for a valid polygon.
		Coordinate seed = polygon.getInteriorPoint().getCoordinate();
		bestX = (seed.x - originX) / scale;
		bestY = (seed.y - originY) / scale;

		// Align the first search direction with the supporting
		// segment of the polygon's minimum-width strip.
		LineString support = new MinimumDiameter(polygon).getSupportingSegment();
		Coordinate a = support.getCoordinateN(0);
		Coordinate b = support.getCoordinateN(1);
		initialAngle = atan2(b.y - a.y, b.x - a.x);

		initializeWidths();
	}

	private int readRing(LineString ring, int offset) {
		int count = ring.getNumPoints() - 1;
		int start = offset;
		CoordinateSequence seq = ring.getCoordinateSequence();

		for (int i = 0; i < count; i++) {
			ox[offset] = (seq.getX(i) - originX) / scale;
			oy[offset] = (seq.getY(i) - originY) / scale;
			next[offset] = i == count - 1 ? start : offset + 1;
			offset++;
		}

		return offset;
	}

	private void initializeWidths() {
		for (int j = 0; j < DIRECTIONS; j++) {
			double angle = initialAngle + PI * j / DIRECTIONS;
			double c = cos(angle);
			double s = sin(angle);
			dirX[j] = c;
			dirY[j] = s;

			double minProjection = Double.POSITIVE_INFINITY;
			double maxProjection = Double.NEGATIVE_INFINITY;
			for (int i = 0; i < size; i++) {
				double d = c * ox[i] + s * oy[i];
				minProjection = min(minProjection, d);
				maxProjection = max(maxProjection, d);
			}

			halfWidth[j] = (maxProjection - minProjection) * 0.5;
			halfWidthSquared[j] = halfWidth[j] * halfWidth[j];
		}
	}

	private double targetRadius() {
		return bestRadius + tolerance;
	}

	private Result run() {
		// Initialize with an ellipse matching the aspect ratio
		// of the minimum-width-oriented bounding box.
		double initialK = max(1.0, halfWidth[0] / halfWidth[DIRECTIONS / 2]);
		evaluate(initialK, initialAngle, 1.0, 1.05);

		if (!(bestRadius > 0.0)) {
			throw new IllegalStateException("Unable to establish an interior solution");
		}
		if (areaRadius <= targetRadius()) {
			return result(areaRadius);
		}

		// Also try a circle.
		if (initialK > 1.000001 && budget - tests >= 3) {
			evaluate(1.0, 0.0, 1.0, 1.05);
		}

		// The normalized envelope diagonal is 1.
		// Therefore a <= 1/2.
		//
		// Since a = r * sqrt(k):
		//
		// k <= 1 / (4 r^2).
		double maxK = max(1.0, 0.25 / (bestRadius * bestRadius));

		// Initial logarithmic aspect-ratio bands.
		for (double lo = 1.0; lo < maxK;) {
			double hi = min(maxK, lo * 2.0);
			enqueue(lo, hi, initialAngle, HALF_PI, areaRadius);
			lo = hi;
		}

		while (!shapes.isEmpty()) {
			ShapeBox box = shapes.peek();
			if (box.upper <= targetRadius()) {
				break;
			}
			if (budget - tests < 3) {
				break;
			}
			shapes.poll();

			double lo = box.kMin;
			double hi = box.kMax;
			double k = sqrt(lo * hi);
			double angle = box.angle;
			double delta = box.halfAngle;
			double sinDelta = sin(delta);

			// Maximum affine distortion over this shape box.
			double stretch = max(distortion(k, lo, sinDelta), distortion(k, hi, sinDelta));

			// Loose circle solves for large shape regions.
			// Increase precision as the region becomes smaller.
			double innerFactor = 1.0 + 0.20 * (stretch - 1.0);

			double circleUpper = evaluate(k, angle, stretch, innerFactor);
			double upper = min(box.upper, circleUpper * stretch);

			if (upper <= targetRadius()) {
				discardedUpper = max(discardedUpper, upper);
				continue;
			}

			// Compare radial and angular distortion to select
			// the most useful subdivision dimension.
			double ratioSpread = (hi - lo) / lo;
			double angularSpread = (hi - 1.0 / hi) * sinDelta;
			boolean splitAngle = angularSpread > ratioSpread;

			if (splitAngle) {
				double d = delta * 0.5;
				if (angle + d == angle || angle - d == angle) {
					discardedUpper = max(discardedUpper, upper);
					break;
				}
				enqueue(lo, hi, angle - d, d, upper);
				enqueue(lo, hi, angle + d, d, upper);
			} else {
				if (k == lo || k == hi) {
					discardedUpper = max(discardedUpper, upper);
					break;
				}
				enqueue(lo, k, angle, delta, upper);
				enqueue(k, hi, angle, delta, upper);
			}
		}

		double upper = max(bestRadius, discardedUpper);
		if (!shapes.isEmpty()) {
			upper = max(upper, shapes.peek().upper);
		}

		return result(upper);
	}

	private void enqueue(double lo, double hi, double angle, double halfAngle, double parentUpper) {
		double upper = parentUpper;
		// Major-axis diameter cannot exceed the
		// normalized envelope diagonal.
		upper = min(upper, 0.5 / sqrt(lo));
		// Directional width constraints.
		upper = min(upper, widthBound(lo, hi, angle, halfAngle));

		if (upper <= targetRadius()) {
			discardedUpper = max(discardedUpper, upper);
			return;
		}

		shapes.add(new ShapeBox(lo, hi, angle, halfAngle, upper));
	}

	/**
	 * Maximum singular value of the relative area-preserving affine transformation.
	 */
	private static double distortion(double k0, double k, double sinDelta) {
		double dk = k - k0;
		double z2 = 0.25 * (dk * dk / (k * k0) + (k - 1.0 / k) * (k0 - 1.0 / k0) * sinDelta * sinDelta);
		double z = sqrt(max(0.0, z2));
		return sqrt(1.0 + z2) + z;
	}

	private double widthBound(double lo, double hi, double angle, double halfAngle) {
		double c = cos(angle);
		double s = sin(angle);
		double cd = cos(halfAngle);
		double sd = sin(halfAngle);

		double invLo = 1.0 / lo;
		double invHi = 1.0 / hi;
		double loSlope = lo - invLo;
		double hiSlope = hi - invHi;
		// The unconstrained minimizer sqrt((1-q)/q) of k*q + (1-q)/k lies
		// below lo when q >= qLo, and above hi when q <= qHi.
		double qLo = 1.0 / (1.0 + lo * lo);
		double qHi = 1.0 / (1.0 + hi * hi);

		double upper2 = areaRadius * areaRadius;

		for (int i = 0; i < DIRECTIONS; i++) {
			double alignment = abs(c * dirX[i] + s * dirY[i]);
			double perpendicular = abs(c * dirY[i] - s * dirX[i]);

			// Smallest possible absolute cosine over
			// the orientation interval.
			double m = max(0.0, alignment * cd - perpendicular * sd);
			double q = min(1.0, m * m);

			// Closed-form minimum of k*q + (1-q)/k on [lo,hi].
			double denominator2;
			if (q >= qLo) {
				denominator2 = invLo + loSlope * q;
			} else if (q <= qHi) {
				denominator2 = invHi + hiSlope * q;
			} else {
				denominator2 = 2.0 * sqrt(q * (1.0 - q));
			}

			// Divide only if this constraint tightens the bound.
			double w2 = halfWidthSquared[i];
			if (w2 < upper2 * denominator2) {
				upper2 = w2 / denominator2;
			}
		}

		return sqrt(upper2);
	}

	/**
	 * Specialization of {@link #widthBound} for a single fixed shape (lo == hi,
	 * halfAngle == 0), with orientation given by its cosine and sine.
	 */
	private double fixedWidthBound(double k, double c, double s, double cap) {
		double invK = 1.0 / k;
		double slope = k - invK;
		double upper2 = cap * cap;

		for (int i = 0; i < DIRECTIONS; i++) {
			double dot = c * dirX[i] + s * dirY[i];
			double q = min(1.0, dot * dot);
			double denominator2 = invK + slope * q;
			double w2 = halfWidthSquared[i];
			if (w2 < upper2 * denominator2) {
				upper2 = w2 / denominator2;
			}
		}

		return sqrt(upper2);
	}

	/**
	 * Evaluates a fixed ellipse shape.
	 *
	 * Returns an upper bound on the optimal circle radius for that shape, while
	 * updating the global incumbent.
	 */
	private double evaluate(double k, double angle, double stretch, double innerFactor) {
		evaluations++;

		currentK = k;
		currentAngle = angle;
		currentRootK = sqrt(k);
		currentCos = cos(angle);
		currentSin = sin(angle);

		double c = currentCos;
		double s = currentSin;
		double f = currentRootK;

		// Affine transformation matrix: rotate by -angle, then scale x by 1/f and y by
		// f.
		double invF = 1.0 / f;
		double m00 = c * invF;
		double m01 = s * invF;
		double m10 = -s * f;
		double m11 = c * f;

		// Transform directly into reusable arrays.
		for (int i = 0; i < size; i++) {
			double x = ox[i];
			double y = oy[i];
			tx[i] = m00 * x + m01 * y;
			ty[i] = m10 * x + m11 * y;
		}

		// Refit, rather than rebuild, the spatial index.
		refit(root);

		double hx = (root.maxX - root.minX) * 0.5;
		double hy = (root.maxY - root.minY) * 0.5;
		double cx = root.minX + hx;
		double cy = root.minY + hy;

		double cap = min(areaRadius, min(hx, hy));
		cap = fixedWidthBound(k, c, s, cap);

		localRadius = 0.0;
		cells.clear();

		// Warm-start from the current best ellipse center.
		sample(m00 * bestX + m01 * bestY, m10 * bestX + m11 * bestY);

		// Bounding-box center.
		double centerDistance = sample(cx, cy);
		if (cap <= localRadius) {
			return localRadius;
		}

		// Any improving circle lies within the envelope, so its center lies
		// within the envelope eroded by the current radius. Since cap > localRadius
		// and cap <= min(hx, hy), the eroded half-extents remain positive.
		hx -= localRadius;
		hy -= localRadius;
		double rootUpper = min(cap, centerDistance + sqrt(hx * hx + hy * hy));
		if (rootUpper <= localRadius) {
			return localRadius;
		}
		cells.add(cx, cy, hx, hy, rootUpper);

		while (true) {
			double upper = cells.isEmpty() ? localRadius : max(localRadius, min(cap, cells.upper()));

			// First condition: enough precision for this probe.
			//
			// Second condition: even the entire outer shape
			// region cannot improve the solution sufficiently.
			double stop = max(localRadius * innerFactor + tolerance * 0.5, targetRadius() / stretch);

			if (upper <= stop || cells.isEmpty() || budget - tests < 2) {
				return upper;
			}

			cells.poll();
			double x = cells.x;
			double y = cells.y;
			double chx = cells.hx;
			double chy = cells.hy;

			// Binary subdivision along the longer dimension.
			// This avoids producing extremely elongated cells.
			if (chx >= chy) {
				double h = chx * 0.5;
				if (x + h == x) {
					return upper;
				}
				addCell(x - h, y, h, chy);
				addCell(x + h, y, h, chy);
			} else {
				double h = chy * 0.5;
				if (y + h == y) {
					return upper;
				}
				addCell(x, y - h, chx, h);
				addCell(x, y + h, chx, h);
			}
		}
	}

	private void addCell(double x, double y, double hx, double hy) {
		double d = sample(x, y);
		// Signed distance is 1-Lipschitz.
		double upper = d + sqrt(hx * hx + hy * hy);
		if (upper > localRadius) {
			cells.add(x, y, hx, hy, upper);
		}
	}

	/**
	 * Primitive max-heap of search cells, keyed on upper bound. Avoids per-cell
	 * allocation and is reused across shape evaluations. {@link #poll()} stores the
	 * removed cell in the public fields.
	 */
	private static final class CellHeap {

		private double[] xs = new double[128];
		private double[] ys = new double[128];
		private double[] hxs = new double[128];
		private double[] hys = new double[128];
		private double[] bounds = new double[128];
		private int size;

		double x;
		double y;
		double hx;
		double hy;

		boolean isEmpty() {
			return size == 0;
		}

		void clear() {
			size = 0;
		}

		double upper() {
			return bounds[0];
		}

		void add(double x, double y, double hx, double hy, double upper) {
			if (size == bounds.length) {
				grow();
			}
			int i = size++;
			while (i > 0) {
				int p = (i - 1) >>> 1;
				if (bounds[p] >= upper) {
					break;
				}
				copy(p, i);
				i = p;
			}
			xs[i] = x;
			ys[i] = y;
			hxs[i] = hx;
			hys[i] = hy;
			bounds[i] = upper;
		}

		void poll() {
			x = xs[0];
			y = ys[0];
			hx = hxs[0];
			hy = hys[0];

			int last = --size;
			if (last == 0) {
				return;
			}

			double upper = bounds[last];
			int i = 0;
			int half = last >>> 1;
			while (i < half) {
				int child = (i << 1) + 1;
				int right = child + 1;
				if (right < last && bounds[right] > bounds[child]) {
					child = right;
				}
				if (bounds[child] <= upper) {
					break;
				}
				copy(child, i);
				i = child;
			}
			copy(last, i);
		}

		private void copy(int from, int to) {
			xs[to] = xs[from];
			ys[to] = ys[from];
			hxs[to] = hxs[from];
			hys[to] = hys[from];
			bounds[to] = bounds[from];
		}

		private void grow() {
			int capacity = bounds.length << 1;
			xs = Arrays.copyOf(xs, capacity);
			ys = Arrays.copyOf(ys, capacity);
			hxs = Arrays.copyOf(hxs, capacity);
			hys = Arrays.copyOf(hys, capacity);
			bounds = Arrays.copyOf(bounds, capacity);
		}
	}

	private double sample(double x, double y) {
		tests++;

		double radius = signedDistance(x, y);
		if (radius > localRadius) {
			localRadius = radius;
		}

		if (radius > bestRadius) {
			bestRadius = radius;
			bestK = currentK;
			bestAngle = currentAngle;

			// Inverse affine transformation.
			double u = x * currentRootK;
			double v = y / currentRootK;
			bestX = currentCos * u - currentSin * v;
			bestY = currentSin * u + currentCos * v;
		}

		return radius;
	}

	private static final class Node {

		final int from;
		final int to;
		final Node left;
		final Node right;
		double minX;
		double minY;
		double maxX;
		double maxY;

		Node(int from, int to) {
			this.from = from;
			this.to = to;

			if (to - from <= LEAF_SIZE) {
				left = null;
				right = null;
			} else {
				int mid = (from + to) >>> 1;
				left = new Node(from, mid);
				right = new Node(mid, to);
			}
		}
	}

	private void refit(Node node) {
		if (node.left != null) {
			refit(node.left);
			refit(node.right);
			node.minX = min(node.left.minX, node.right.minX);
			node.minY = min(node.left.minY, node.right.minY);
			node.maxX = max(node.left.maxX, node.right.maxX);
			node.maxY = max(node.left.maxY, node.right.maxY);
			return;
		}

		double minX = Double.POSITIVE_INFINITY;
		double minY = Double.POSITIVE_INFINITY;
		double maxX = Double.NEGATIVE_INFINITY;
		double maxY = Double.NEGATIVE_INFINITY;

		// Leaves partition the segments, so this also fills
		// the per-segment cache for every segment.
		for (int i = node.from; i < node.to; i++) {
			int j = next[i];
			double ax = tx[i];
			double ay = ty[i];
			double bx = tx[j];
			double by = ty[j];

			double dx = bx - ax;
			double dy = by - ay;
			double len2 = dx * dx + dy * dy;
			segmentDX[i] = dx;
			segmentDY[i] = dy;
			segmentLengthSquared[i] = len2;
			segmentInvLengthSquared[i] = len2 > 0.0 ? 1.0 / len2 : 0.0;

			minX = min(minX, min(ax, bx));
			minY = min(minY, min(ay, by));
			maxX = max(maxX, max(ax, bx));
			maxY = max(maxY, max(ay, by));
		}

		node.minX = minX;
		node.minY = minY;
		node.maxX = maxX;
		node.maxY = maxY;
	}

	private double signedDistance(double x, double y) {
		nearestSquared = Double.POSITIVE_INFINITY;
		inside = false;
		query(root, x, y, 0.0);
		double d = sqrt(nearestSquared);
		return inside ? d : -d;
	}

	private void query(Node node, double x, double y, double boxDistanceSquared) {
		// The node can be skipped if it cannot improve the
		// nearest distance AND cannot affect ray-crossing parity.
		if (boxDistanceSquared >= nearestSquared && (y < node.minY || y >= node.maxY || x >= node.maxX)) {
			return;
		}

		if (node.left != null) {
			Node a = node.left;
			Node b = node.right;
			double da = boxDistanceSquared(a, x, y);
			double db = boxDistanceSquared(b, x, y);

			// Nearest child first for better pruning.
			if (da <= db) {
				query(a, x, y, da);
				query(b, x, y, db);
			} else {
				query(b, x, y, db);
				query(a, x, y, da);
			}
			return;
		}

		double nearest = nearestSquared;
		boolean parity = inside;

		for (int i = node.from; i < node.to; i++) {
			int j = next[i];
			double ax = tx[i];
			double ay = ty[i];
			double by = ty[j];
			double dx = segmentDX[i];
			double dy = segmentDY[i];
			double px = x - ax;
			double py = y - ay;
			double cross = dx * py - dy * px;

			// Even-odd point containment.
			// Works independently of ring orientation.
			if ((ay > y) != (by > y)) {
				if ((cross > 0.0) == (dy > 0.0)) {
					parity = !parity;
				}
			}

			// Squared point-to-segment distance.
			double dot = px * dx + py * dy;
			double d2;
			if (dot <= 0.0) {
				d2 = px * px + py * py;
			} else if (dot >= segmentLengthSquared[i]) {
				double qx = x - tx[j];
				double qy = y - by;
				d2 = qx * qx + qy * qy;
			} else {
				d2 = cross * cross * segmentInvLengthSquared[i];
			}

			nearest = min(nearest, d2);
		}

		nearestSquared = nearest;
		inside = parity;
	}

	private static double boxDistanceSquared(Node node, double x, double y) {
		double dx = max(0.0, max(node.minX - x, x - node.maxX));
		double dy = max(0.0, max(node.minY - y, y - node.maxY));
		return dx * dx + dy * dy;
	}

	private Result result(double radiusUpper) {
		double f = sqrt(bestK);

		double angle = bestAngle % PI;
		if (angle < 0.0) {
			angle += PI;
		}

		double radius = bestRadius * scale;
		double upper = max(radiusUpper, bestRadius) * scale;

		return new Result(originX + bestX * scale, originY + bestY * scale, radius * f, radius / f, angle, PI * upper * upper, tests, evaluations);
	}

	public record Result(double centerX, double centerY, double semiMajor, double semiMinor, double angle, double upperArea, long distanceTests,
			int shapeEvaluations) {

		public double area() {
			return PI * semiMajor * semiMinor;
		}

		public double aspectRatio() {
			return semiMajor / semiMinor;
		}

		public double relativeGap() {
			return max(0.0, upperArea / area() - 1.0);
		}

		public double equivalentRadius() {
			return sqrt(semiMajor * semiMinor);
		}

		public double upperEquivalentRadius() {
			return sqrt(upperArea / PI);
		}

		public double radiusGap() {
			return max(0.0, upperEquivalentRadius() - equivalentRadius());
		}

		public double areaGap() {
			return max(0.0, upperArea - area());
		}

		public boolean isConverged(double tolerance) {
			return radiusGap() <= tolerance;
		}

		public Coordinate center() {
			return new Coordinate(centerX, centerY);
		}

		/**
		 * Polygonal approximation of the ellipse.
		 *
		 * The approximation is inscribed in the analytical ellipse.
		 */
		public Polygon toPolygon(GeometryFactory factory, int segments) {
			if (segments < 4) {
				throw new IllegalArgumentException("segments < 4");
			}

			Coordinate[] coordinates = new Coordinate[segments + 1];
			double c = cos(angle);
			double s = sin(angle);
			for (int i = 0; i < segments; i++) {
				double t = 2.0 * PI * i / segments;
				double x = semiMajor * cos(t);
				double y = semiMinor * sin(t);
				coordinates[i] = new Coordinate(centerX + c * x - s * y, centerY + s * x + c * y);
			}
			coordinates[segments] = coordinates[0].copy();

			return factory.createPolygon(coordinates);
		}

		/**
		 * Polygonal approximation of the ellipse, with a vertex count chosen so that no
		 * point of the ellipse lies further than {@code maxDeviation} from the polygon.
		 *
		 * The approximation is inscribed in the analytical ellipse. To bound the vertex
		 * count, it has at most two vertices per unit of perimeter; where that cap
		 * applies, the deviation may exceed {@code maxDeviation}. It always has at
		 * least 21 vertices, so very small ellipses may get more than two per unit.
		 */
		public Polygon toPolygon(GeometryFactory factory, double maxDeviation) {
			if (!(maxDeviation > 0.0)) {
				throw new IllegalArgumentException("maxDeviation must be positive");
			}

			/*
			 * Uniform parametric sampling is the affine image of a regular polygon
			 * inscribed in the unit circle, whose sagitta is 1 - cos(PI / n) = 2 sin^2(PI /
			 * 2n). The affine map stretches it by at most semiMajor. The asin form avoids
			 * cancellation for small deviations.
			 */
			double halfStep = 2.0 * asin(sqrt(min(1.0, maxDeviation / (2.0 * semiMajor))));
			double n = ceil(PI / halfStep);

			// Ramanujan's perimeter approximation.
			double a = semiMajor;
			double b = semiMinor;
			double perimeter = PI * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b)));
			// At most one vertex every half unit of perimeter.
			n = min(n, floor(perimeter * 2));
			// Minimum of 21 vertices, for tiny ellipses.
			n = max(n, 21);

			return toPolygon(factory, (int) min(n, Integer.MAX_VALUE - 1));
		}
	}
}
