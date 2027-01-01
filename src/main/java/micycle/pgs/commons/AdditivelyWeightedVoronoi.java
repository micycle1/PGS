package micycle.pgs.commons;

import java.math.BigDecimal;
import java.math.MathContext;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.IntConsumer;
import java.util.stream.IntStream;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateFilter;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.operation.valid.IsValidOp;

import com.github.micycle1.robustpredicates.QuadraticRoot;
import com.github.micycle1.robustpredicates.RobustPredicates;

import net.jafama.FastMath;

/**
 * Computes polygonal approximations of two-dimensional additively weighted
 * Voronoi cells (the Apollonius diagram).
 *
 * <p>
 * Sites are encoded as {@link Coordinate}s. Their x and y ordinates specify the
 * site centre, and z specifies the additive weight. A non-finite z is
 * interpreted as zero.
 *
 * <p>
 * The distance from a point p to site i is:
 *
 * <pre>
 * d_i(p) = |p - p_i| - w_i
 * </pre>
 *
 * <h2>Construction</h2>
 *
 * For a focal site i, another site j contributes a reciprocal radial
 * constraint:
 *
 * <pre>
 * rho(t) = (dw + dx cos(t) + dy sin(t)) / D
 *
 * dx = x_j - x_i
 * dy = y_j - y_i
 * dw = w_j - w_i
 * D  = (dx^2 + dy^2 - dw^2) / 2
 * </pre>
 * Breakpoints store a unit direction and the two constraints defining the
 * crossing. Overlapping direction error bounds trigger an exact comparison
 * of the selected half-angle roots using the original inputs.
 *
 * The cell is the upper envelope of these sinusoids, including four additional
 * constraints representing the clipping rectangle.
 *
 * <p>
 * A spatial hierarchy stores site-centre bounding boxes and maximum subtree
 * weights. Branch-and-bound traversal inserts only constraints capable of
 * affecting the current envelope.
 *
 * <p>
 * The resulting directed boundaries are paired across adjacent cells. Shared
 * vertex identities are established through endpoint equivalence, rather than
 * global coordinate snapping. Each shared hyperbolic arc is subsequently
 * flattened once and consumed in opposite directions by its incident cells.
 *
 * <p>
 * The geometric approximation tolerance controls curve tessellation, not
 * angular sampling or competitor discovery.
 *
 * @author Michael Carleton
 */
public class AdditivelyWeightedVoronoi {
	private static final int RIGHT = -1;
	private static final int TOP = -2;
	private static final int LEFT = -3;
	private static final int BOTTOM = -4;
	private static final int LEAF_SIZE = 12;
	private static final int PARALLEL_THRESHOLD = 256;
	private static final int WORK_BLOCK = 64;
	private static final int MAX_SUBDIVISION_DEPTH = 64;

	// Upper bound on relative error for the filtered squared distances (see separation).
	private static final double REL_ERROR = 1e-10;
	private static final MathContext CONSTRUCTION = MathContext.DECIMAL128;
	private static final double DEFAULT_BOUNDS_SCALE = 1.5;
	private final GeometryFactory gf;
	private final double tolerance;
	private volatile boolean strict;
	private volatile int defects;

	public AdditivelyWeightedVoronoi(GeometryFactory gf) {
		this(gf, 1e-3);
	}

	/**
	 * @param gf             geometry factory for the output polygons
	 * @param errorTolerance maximum chord deviation used for tessellation, in input
	 *                       coordinate units
	 */
	public AdditivelyWeightedVoronoi(GeometryFactory gf, double errorTolerance) {
		if (gf == null) {
			throw new IllegalArgumentException("GeometryFactory must not be null");
		}

		if (!(errorTolerance > 0) || !Double.isFinite(errorTolerance)) {
			throw new IllegalArgumentException("Tolerance must be finite and positive");
		}

		this.gf = gf;
		this.tolerance = errorTolerance;
	}

	/**
	 * Enables additional topology and polygon validity checks.
	 */
	public void setStrict(boolean strict) {
		this.strict = strict;
	}

	/**
	 * Returns the number of unmatched or inconsistent shared edges detected during
	 * the most recent completed invocation.
	 */
	public int getDefectCount() {
		return defects;
	}

	/**
	 * Computes non-empty clipped cells in ascending input-site order.
	 *
	 * <p>
	 * Each polygon carries its input site index as user data. A site may produce
	 * multiple polygons when its cell is intersected by an external clipping
	 * rectangle.
	 *
	 * @param sites  weighted sites
	 * @param bounds optional clipping rectangle
	 * @return non-empty polygonal cells
	 */
	public List<Polygon> computeCells(List<Coordinate> sites, Envelope bounds) {
		return computeCells(sites, bounds, false);
	}

	// Sequential reference traversal for checking the spatial pruning and parallel path.
	List<Polygon> computeCells(List<Coordinate> sites, Envelope bounds, boolean exhaustive) {
		defects = 0;

		if (sites == null || sites.isEmpty()) {
			return List.of();
		}

		Run run = new Run(sites, bounds, strict, exhaustive);
		List<Polygon> result = run.compute();
		defects = run.defectCount;

		return result;
	}

	// ---------------------------------------------------------------
	// Per-invocation state
	// ---------------------------------------------------------------

	private final class Run {
		final int n;
		final double[] x;
		final double[] y;
		final double[] w;
		final int[] active;
		final int shift;
		final double[] originalX;
		final double[] originalY;
		final boolean[] predicateSafe;
		final double tol;
		final double xmin;
		final double xmax;
		final double ymin;
		final double ymax;
		final Envelope clip;
		final Geometry clipGeometry;
		final boolean trim;
		final boolean check;
		final boolean exhaustive;
		final SpatialIndex index;
		final HalfEdge[][] cells;
		final boolean[] rejected;
		int defectCount;

		Run(List<Coordinate> sites, Envelope bounds, boolean check, boolean exhaustive) {
			this.exhaustive = exhaustive;
			this.check = check;
			n = sites.size();
			x = new double[n];
			y = new double[n];
			w = new double[n];
			Envelope data = new Envelope();
			double minWeight = Double.POSITIVE_INFINITY;
			double maxWeight = Double.NEGATIVE_INFINITY;

			for (int i = 0; i < n; i++) {
				Coordinate p = sites.get(i);

				if (p == null || !Double.isFinite(p.x) || !Double.isFinite(p.y)) {
					throw new IllegalArgumentException("Invalid site coordinates at index " + i);
				}

				x[i] = p.x;
				y[i] = p.y;
				double z = p.getZ();
				w[i] = Double.isFinite(z) ? z : 0;
				minWeight = Math.min(minWeight, w[i]);
				maxWeight = Math.max(maxWeight, w[i]);

				data.expandToInclude(x[i], y[i]);
			}

			int[] unique = deduplicate();
			clip = bounds == null ? defaultClip(data, minWeight, maxWeight) : new Envelope(bounds);

			validateBounds(clip);

			/*
			 * The polar representation requires that each focal site be strictly inside the
			 * working rectangle.
			 */
			Envelope box = new Envelope(clip);
			boolean external = false;

			for (int i : unique) {
				if (x[i] <= clip.getMinX() || x[i] >= clip.getMaxX() || y[i] <= clip.getMinY() || y[i] >= clip.getMaxY()) {
					external = true;
					break;
				}
			}

			if (external) {
				box.expandToInclude(data);

				double extent = Math.max(box.getWidth(), box.getHeight());
				double magnitude = maxAbs(box);
				double padding = Math.max(1e-6 * extent, 8 * Math.ulp(magnitude));

				box.expandBy(padding);
				validateBounds(box);
			}

			trim = external;
			clipGeometry = trim ? gf.toGeometry(clip) : null;

			/*
			 * Scaling by a power of two avoids introducing a general floating-point
			 * multiplication error into site coordinates.
			 *
			 * Only differences of weights are scaled. Keeping the original weights avoids
			 * losing small differences through an unnecessary common-offset subtraction.
			 */
			double magnitude = maxAbs(box);
			shift = -Math.getExponent(magnitude);
			originalX = x.clone();
			originalY = y.clone();
			predicateSafe = new boolean[n];
			double scaledTolerance = Math.scalb(tolerance, shift);
			tol = scaledTolerance > 0 ? scaledTolerance : Double.MIN_VALUE;

			for (int i = 0; i < n; i++) {
				predicateSafe[i] = safeExponent(x[i]) && safeExponent(y[i]) && safeExponent(w[i]);
				x[i] = scaledCoordinate(x[i]);
				y[i] = scaledCoordinate(y[i]);
			}

			xmin = scaledCoordinate(box.getMinX());
			xmax = scaledCoordinate(box.getMaxX());
			ymin = scaledCoordinate(box.getMinY());
			ymax = scaledCoordinate(box.getMaxY());

			if (!(xmin < xmax && ymin < ymax)) {
				throw failure("Working bounds lost numerical precision");
			}

			for (int i : unique) {
				if (!(x[i] > xmin && x[i] < xmax && y[i] > ymin && y[i] < ymax)) {
					throw failure("Site not strictly inside working bounds: " + i);
				}
			}

			// After removing hidden sites every remaining pair has Q > 0.
			// Containment is transitive, so all searches can use the same tree.
			SpatialIndex all = new SpatialIndex(unique);
			if (minWeight == maxWeight) {
				active = unique;
			} else {
				active = Arrays.stream(unique).filter(i -> !all.hidden(i, all.root)).toArray();
			}
			index = active.length == unique.length ? all : new SpatialIndex(active);
			cells = new HalfEdge[n][];
			rejected = new boolean[n];
		}

		List<Polygon> compute() {
			/*
			 * Stage 1: independent analytic envelopes.
			 */
			int blocks = (active.length + WORK_BLOCK - 1) / WORK_BLOCK;

			forRange(blocks, !exhaustive && active.length >= PARALLEL_THRESHOLD, block -> {
				Builder builder = new Builder();
				int first = block * WORK_BLOCK;
				int last = Math.min(active.length, first + WORK_BLOCK);

				for (int k = first; k < last; k++) {
					int i = active[k];
					cells[i] = builder.build(i);
				}
			});

			/*
			 * Stage 2: resolve topological equivalences.
			 *
			 * This stage is deliberately sequential and deterministic.
			 */
			stitch();

			/*
			 * Compress before allowing concurrent reads.
			 */
			for (int i : active) {
				HalfEdge[] ring = cells[i];

				if (ring != null) {
					for (HalfEdge h : ring) {
						h.start = h.start.root();
					}
				}
			}

			/*
			 * Stage 3: flatten each undirected edge exactly once.
			 */
			forRange(active.length, !exhaustive && active.length >= PARALLEL_THRESHOLD, k -> flattenCellEdges(active[k]));

			/*
			 * Stage 4: assemble polygons from shared geometry.
			 */
			/*
			 * active is reordered by the KD-tree. Use ascending site order for the public
			 * result.
			 */
			IntStream output = IntStream.range(0, n);

			if (!exhaustive && active.length >= PARALLEL_THRESHOLD) {
				output = output.parallel();
			}

			return output.mapToObj(this::polygons).flatMap(List::stream).toList();
		}

		/**
		 * Exact centre deduplication. The largest weight wins, and the smallest index
		 * wins ties.
		 */
		private int[] deduplicate() {
			Map<SiteKey, Integer> winners = new HashMap<>(mapCapacity(n));

			for (int i = 0; i < n; i++) {
				SiteKey key = SiteKey.of(x[i], y[i]);
				Integer old = winners.get(key);

				if (old == null || w[i] > w[old]) {
					winners.put(key, i);
				}
			}

			boolean[] chosen = new boolean[n];

			for (int i : winners.values()) {
				chosen[i] = true;
			}

			int[] ids = new int[winners.size()];
			int k = 0;

			for (int i = 0; i < n; i++) {
				if (chosen[i]) {
					ids[k++] = i;
				}
			}

			return ids;
		}

		private double scaledCoordinate(double value) {
			double scaled = Math.scalb(value, shift);
			if (Math.scalb(scaled, -shift) != value) {
				throw failure("Loss of precision scaling coordinate " + value);
			}
			return scaled;
		}

		double weightDifference(double a, double b) {
			double difference = a - b;

			if (Double.isFinite(difference)) {
				return Math.scalb(difference, shift);
			}

			/*
			 * Attempt scaling first if the unscaled subtraction overflowed.
			 */
			return Math.scalb(a, shift) - Math.scalb(b, shift);
		}

		Coordinate output(double px, double py) {
			return new Coordinate(Math.scalb(px, -shift), Math.scalb(py, -shift));
		}

		// -----------------------------------------------------------
		// Weighted spatial hierarchy
		// -----------------------------------------------------------

		/**
		 * Median-partitioned KD-tree.
		 *
		 * Every node bounds a contiguous range of active site indices. In addition to
		 * its centre bounding rectangle, each node stores the maximum additive weight
		 * over that range.
		 */
		private final class SpatialIndex {
			final Node root;
			final int[] ids;

			SpatialIndex(int[] ids) {
				this.ids = ids;
				root = build(0, ids.length);
			}

			private boolean hidden(int i, Node node) {
				if (!exhaustive) {
					if (node.maxWeight <= w[i]) {
						return false;
					}
					// The L-infinity distance to the box bounds Euclidean distance
					// from below. Round down before comparing with the upper weight gap.
					double dx = Math.max(node.xmin - x[i], x[i] - node.xmax);
					double dy = Math.max(node.ymin - y[i], y[i] - node.ymax);
					double dw = Math.nextUp(Math.scalb(Math.nextUp(node.maxWeight - w[i]), shift));
					if (Math.nextDown(Math.max(dx, dy)) > dw) {
						return false;
					}
				}
				if (node.left != null) {
					return hidden(i, node.left) || hidden(i, node.right);
				}
				for (int k = node.lo; k < node.hi; k++) {
					int j = ids[k];
					if (w[j] > w[i] && separationSign(i, j) <= 0) {
						return true;
					}
				}
				return false;
			}

			private Node build(int lo, int hi) {
				Node node = new Node();
				node.lo = lo;
				node.hi = hi;
				double minX = Double.POSITIVE_INFINITY;
				double minY = Double.POSITIVE_INFINITY;
				double maxX = Double.NEGATIVE_INFINITY;
				double maxY = Double.NEGATIVE_INFINITY;
				double maxW = Double.NEGATIVE_INFINITY;

				for (int k = lo; k < hi; k++) {
					int i = ids[k];
					minX = Math.min(minX, x[i]);
					maxX = Math.max(maxX, x[i]);
					minY = Math.min(minY, y[i]);
					maxY = Math.max(maxY, y[i]);
					maxW = Math.max(maxW, w[i]);
				}

				node.xmin = minX;
				node.xmax = maxX;
				node.ymin = minY;
				node.ymax = maxY;
				node.maxWeight = maxW;

				if (hi - lo > LEAF_SIZE) {
					int mid = (lo + hi) >>> 1;
					boolean splitX = maxX - minX >= maxY - minY;

					select(lo, hi - 1, mid, splitX);

					node.left = build(lo, mid);
					node.right = build(mid, hi);
				}

				return node;
			}

			/**
			 * In-place quickselect. Site index is the deterministic final tie-breaker.
			 */
			private void select(int lo, int hi, int kth, boolean splitX) {
				while (lo < hi) {
					int i = lo;
					int j = hi;
					int pivot = ids[(lo + hi) >>> 1];

					while (i <= j) {
						while (compare(ids[i], pivot, splitX) < 0) {
							i++;
						}

						while (compare(ids[j], pivot, splitX) > 0) {
							j--;
						}

						if (i <= j) {
							int t = ids[i];
							ids[i] = ids[j];
							ids[j] = t;
							i++;
							j--;
						}
					}

					if (kth <= j) {
						hi = j;
					} else if (kth >= i) {
						lo = i;
					} else {
						return;
					}
				}
			}

			private int compare(int a, int b, boolean splitX) {
				double av = splitX ? x[a] : y[a];
				double bv = splitX ? x[b] : y[b];
				int cmp = Double.compare(av, bv);

				return cmp != 0 ? cmp : Integer.compare(a, b);
			}
		}

		// -----------------------------------------------------------
		// Analytic cell construction
		// -----------------------------------------------------------

		/**
		 * Reused for a block of focal sites. The two interval buffers are swapped
		 * following successful insertions.
		 */
		private final class Builder {
			Buffer current = new Buffer(16);
			Buffer spare = new Buffer(16);
			int site;
			double sx;
			double sy;
			double sw;
			double radius;
			// Most comparisons do not split an interval. Only retain directions
			// that become new breakpoints in the output buffer.
			final Breakpoint beginScratch = new Breakpoint();
			final Breakpoint endScratch = new Breakpoint();

			HalfEdge[] build(int i) {
				site = i;
				sx = x[i];
				sy = y[i];
				sw = w[i];
				initialiseClip();

				visit(index.root);

				return makeRing();
			}

			/**
			 * Starts with the known radial envelope of the rectangle.
			 *
			 * Intervals are represented on [0, 2pi]. The right-hand side initially occurs
			 * on both sides of the angular seam.
			 */
			private void initialiseClip() {
				double l = sx - xmin;
				double r = xmax - sx;
				double b = sy - ymin;
				double t = ymax - sy;
				Constraint right = new Constraint(RIGHT, 0, 1, 0, r);
				Constraint top = new Constraint(TOP, 0, 0, 1, t);
				Constraint left = new Constraint(LEFT, 0, -1, 0, l);
				Constraint bottom = new Constraint(BOTTOM, 0, 0, -1, b);

				current.clear();

				current.emit(right, START);
				current.emit(top, corner(top, right, r, t));
				current.emit(left, corner(left, top, -l, t));
				current.emit(bottom, corner(bottom, left, -l, -b));
				current.emit(right, corner(right, bottom, r, -b));

				double diagonal = Math.hypot(Math.nextUp(Math.max(l, r)), Math.nextUp(Math.max(t, b)));
				radius = Math.nextUp(Math.nextUp(diagonal));
			}

			private Breakpoint corner(Constraint next, Constraint previous, double dx, double dy) {
				double norm = Math.hypot(dx, dy);
				return new Breakpoint(next, previous, 1, dx / norm, dy / norm, 1e-14);
			}

			// Only a traversal heuristic. Rejection always uses the squared test below.
			private double priority(Node node) {
				double dx = Math.max(Math.max(node.xmin - sx, sx - node.xmax), 0);
				double dy = Math.max(Math.max(node.ymin - sy, sy - node.ymax), 0);
				return Math.max(dx, dy) - weightDifference(node.maxWeight, sw);
			}

			private boolean prune(Node node) {
				double px = Math.max(node.xmin, Math.min(sx, node.xmax));
				double py = Math.max(node.ymin, Math.min(sy, node.ymax));
				return prune(px, py, node.maxWeight);
			}

			private boolean prune(double px, double py, double weight) {
				if (exhaustive || !Double.isFinite(radius)) {
					return false;
				}
				// d > 2R + dw. Round every operation on the right upward.
				double dw = Math.nextUp(Math.scalb(Math.nextUp(weight - sw), shift));
				double upper = Math.nextUp(2 * radius + dw);
				if (upper < 0) {
					return true;
				}
				// Scaled coordinates are in [-2, 2], so no distance exceeds 8.
				return upper < 8 && safeExponent(upper) && safeExponent(sx) && safeExponent(sy)
						&& safeExponent(px) && safeExponent(py)
						&& RobustPredicates.apolloniusSeparation2d(sx, sy, 0, px, py, upper) > 0;
			}

			/**
			 * Nearer weighted subtrees are visited first. This avoids a per-cell priority
			 * queue while retaining branch-and-bound pruning.
			 */
			private void visit(Node node) {
				if (node.left == null) {
					for (int k = node.lo; k < node.hi; k++) {
						int j = active[k];

						if (j != site) {
							consider(j);
						}
					}

					return;
				}

				Node first = node.left;
				Node second = node.right;
				if (priority(second) < priority(first)) {
					first = node.right;
					second = node.left;
				}

				if (!prune(first)) {
					visit(first);
				}

				/*
				 * The first subtree may have substantially reduced radius.
				 */
				if (!prune(second)) {
					visit(second);
				}
			}

			private void consider(int j) {
				if (prune(x[j], y[j], w[j])) {
					return;
				}
				double dx = x[j] - sx;
				double dy = y[j] - sy;
				double dw = weightDifference(w[j], sw);
				double den = 0.5 * separation(site, j, dx, dy, dw);
				Constraint candidate = new Constraint(j, dw, dx, dy, den);

				if (insert(candidate)) {
					radius = maxRadius();
				}
			}

			/**
			 * Inserts the candidate into the upper envelope.
			 *
			 * For each incumbent, the candidate-winning set is a circular interval,
			 * obtained directly from the difference sinusoid. No midpoint trigonometric
			 * evaluation is needed to determine the winner.
			 */
			private boolean insert(Constraint candidate) {
				spare.clear();
				boolean changed = false;
				for (int k = 0; k < current.size; k++) {
					Constraint incumbent = current.owner[k];
					Breakpoint lo = current.start[k];
					Breakpoint hi = k + 1 < current.size ? current.start[k + 1] : END;

					double a = differenceOfProducts(candidate.a, incumbent.den, incumbent.a, candidate.den);
					double b = differenceOfProducts(candidate.b, incumbent.den, incumbent.b, candidate.den);
					double c = differenceOfProducts(candidate.c, incumbent.den, incumbent.c, candidate.den);
					double norm = Math.fma(b, b, c * c);
					double size = candidate.size * incumbent.den + incumbent.size * candidate.den;

					// On an arc shorter than pi there is at most one stationary
					// point. If the candidate loses at both ends and the derivative
					// rules out an interior maximum, no roots need constructing.
					double margin = 8 * (lo.error + hi.error + REL_ERROR);
					double bound = margin * size;
					if (!exhaustive && bound >= Double.MIN_NORMAL && a + b * lo.u + c * lo.v < -bound
							&& a + b * hi.u + c * hi.v < -bound
							&& lo.u * hi.v - lo.v * hi.u > margin
							&& (c * lo.u - b * lo.v < -bound || c * hi.u - b * hi.v > bound)) {
						spare.emit(incumbent, lo);
						continue;
					}

					// H = b^2 + c^2 - a^2 = D_j D_k Q_jk. Hidden sites
					// have already been removed, so both crossings are proper.
					double h;
					if (w[candidate.id] == sw && (incumbent.id < 0 || w[incumbent.id] == sw)) {
						h = norm;
					} else if (incumbent.id >= 0) {
						int j = candidate.id;
						int other = incumbent.id;
						h = candidate.den * incumbent.den * separation(j, other, x[other] - x[j], y[other] - y[j],
								weightDifference(w[other], w[j]));
					} else {
						// Both centres lie strictly inside the working rectangle.
						double distance = wallDistance(incumbent.id, candidate.id);
						h = candidate.den * Math.fma(2 * incumbent.den, distance, candidate.den);
					}

					// Bound coefficient cancellation relative to the length of (b,c).
					// Each coefficient has absolute error bounded by a small
					// multiple of REL_ERROR * size. Each direction component
					// divides two products by norm, so allow for both products,
					// the factored square root, and perturbation of the divisor.
					double error = 64 * REL_ERROR * size / Math.max(Math.abs(b), Math.abs(c));
					Breakpoint begin, end;
					if (h >= Double.MIN_NORMAL && norm >= Double.MIN_NORMAL && error < 1e-4) {
						double inv = 1 / norm;
						double s = Math.sqrt(h);
						begin = crossing(candidate, incumbent, 1, differenceOfProducts(c, s, a, b) * inv,
								differenceOfProducts(-b, s, a, c) * inv, error);
						end = crossing(candidate, incumbent, -1, differenceOfProducts(-c, s, a, b) * inv,
								differenceOfProducts(b, s, a, c) * inv, error);
					} else {
						ExactCrossing exact = exactCrossing(site, candidate, incumbent);
						begin = preciseDirection(candidate, incumbent, exact, 1);
						end = preciseDirection(candidate, incumbent, exact, -1);
					}

					// On the cut circle the middle interval belongs to the candidate
					// for begin < end, and to the incumbent for a wrapping arc.
					boolean wraps = compare(begin, end) > 0;
					Breakpoint left = wraps ? end : begin;
					Breakpoint right = wraps ? begin : end;
					Constraint outside = wraps ? candidate : incumbent;
					Constraint inside = wraps ? incumbent : candidate;
					if (compare(right, lo) <= 0 || compare(left, hi) >= 0) {
						spare.emit(outside, lo);
						changed |= wraps;
						continue;
					}
					boolean prefix = compare(lo, left) < 0;
					boolean suffix = compare(right, hi) < 0;
					if (prefix) {
						spare.emit(outside, lo);
					}
					spare.emit(inside, prefix ? left.copy() : lo);
					if (suffix) {
						spare.emit(outside, right.copy());
					}
					changed |= !wraps || prefix || suffix;
				}
				if (!changed) {
					return false;
				}

				Buffer tmp = current;
				current = spare;
				spare = tmp;

				return true;
			}

			private Breakpoint preciseDirection(Constraint p, Constraint q, ExactCrossing exact, int branch) {
				BigDecimal norm = exact.norm();
				BigDecimal s = exact.discriminant().sqrt(CONSTRUCTION).multiply(BigDecimal.valueOf(branch));
				double u = exact.c.multiply(s).subtract(exact.a.multiply(exact.b)).divide(norm, CONSTRUCTION).doubleValue();
				double v = exact.b.multiply(s).add(exact.a.multiply(exact.c)).negate().divide(norm, CONSTRUCTION).doubleValue();
				return crossing(p, q, branch, u, v, 1e-14);
			}

			private Breakpoint crossing(Constraint p, Constraint q, int branch, double u, double v, double error) {
				Breakpoint point = branch > 0 ? beginScratch : endScratch;
				point.set(p, q, branch, u, v, error);
				if (u > 0 && Math.abs(v) <= error) {
					// At the seam the quadratic loses its leading term. Its
					// remaining finite root has the sign of the linear derivative.
					QuadraticRoot root = root(point);
					if (root == null) {
						return START;
					}
					point.key = root.signum() < 0 ? 0 : 4;
				}
				return point;
			}

			private QuadraticRoot root(Breakpoint point) {
				if (point.root == null) {
					point.root = exactCrossing(site, point.p, point.q).root(point.branch);
				}
				return point.root;
			}

			private int compare(Breakpoint a, Breakpoint b) {
				if (a == b) {
					return 0;
				}
				if (a == START || b == END) {
					return -1;
				}
				if (a == END || b == START) {
					return 1;
				}
				double diff = a.key - b.key;
				if (Math.abs(diff) > 8 * (a.error + b.error)) {
					return diff < 0 ? -1 : 1;
				}
				return root(a).compareTo(root(b));
			}

			/**
			 * A bounded positive reciprocal envelope attains its minimum at a breakpoint.
			 * The interior stationary minimum of any individual valid constraint is
			 * non-positive.
			 */
			private double maxRadius() {
				double maximum = 0;
				int size = current.size;

				for (int k = 0; k < size; k++) {
					Constraint p = current.owner[(k + size - 1) % size];
					Constraint q = current.owner[k];

					if (p == q) {
						/*
						 * Artificial angular seam, not a vertex.
						 */
						continue;
					}

					Breakpoint point = current.start[k];
					double r0 = upperRadius(p, point);
					double r1 = upperRadius(q, point);

					/*
					 * Conservatively choose the larger of two nominally equal breakpoint radii.
					 */
					double r = Math.max(r0, r1);

					if (!Double.isFinite(r)) {
						return Double.POSITIVE_INFINITY;
					}

					maximum = Math.max(maximum, r);
				}

				return maximum > 0 ? maximum : Double.POSITIVE_INFINITY;
			}

			private HalfEdge[] makeRing() {
				int size = current.size;

				/*
				 * Merge the two runs belonging to the same constraint on either side of the
				 * artificial angular seam.
				 */
				int first = size > 1 && current.owner[0] == current.owner[size - 1] ? 1 : 0;
				int count = size - first;

				if (count < 2) {
					if (check) {
						throw failure("Degenerate envelope for site " + site);
					}

					return null;
				}

				HalfEdge[] ring = new HalfEdge[count];

				for (int k = 0; k < count; k++) {
					int index = first + k;
					int previous = k == 0 ? size - 1 : index - 1;
					Constraint p = current.owner[previous];
					Constraint q = current.owner[index];
					Vertex v = resolveVertex(site, p, q, current.start[index]);
					ring[k] = new HalfEdge(site, q.id, v, q.den);
				}

				for (int k = 0; k < count; k++) {
					ring[k].next = ring[(k + 1) % count];
				}

				return ring;
			}
		}

		// -----------------------------------------------------------
		// Robust local geometric predicates and vertex construction
		// -----------------------------------------------------------

		// Use the original units for all six predicate arguments.
		private int separationSign(int i, int j) {
			if (!predicateSafe[i] || !predicateSafe[j]) {
				return exactSeparation(i, j).signum();
			}
			return RobustPredicates.apolloniusSeparation2d(originalX[i], originalY[i], w[i], originalX[j], originalY[j], w[j]);
		}

		// Construction only. The sign has already been established by the visibility pass.
		private double separation(int i, int j, double dx, double dy, double dw) {
			dw = Math.abs(dw);
			double major = Math.max(Math.abs(dx), Math.abs(dy));
			double minor = Math.min(Math.abs(dx), Math.abs(dy));
			double q = Math.fma(major - dw, major + dw, minor * minor);
			// The absolute roundoff is at most a few ulps of major^2.
			// Limit amplification to 1e4, leaving margin in REL_ERROR.
			if (q >= Double.MIN_NORMAL && q > 1e-4 * major * major) {
				return q;
			}
			return positiveValue(exactSeparation(i, j));
		}

		private double positiveValue(BigDecimal q) {
			double value = q.doubleValue();
			if (!(value >= Double.MIN_NORMAL) || !Double.isFinite(value)) {
				throw failure("Unrepresentable squared separation in working units");
			}
			return value;
		}

		private BigDecimal exactWeight(int i, int j) {
			BigDecimal dw = difference(w[j], w[i]);
			BigDecimal factor = BigDecimal.valueOf(2).pow(Math.abs(shift));
			return shift >= 0 ? dw.multiply(factor) : dw.divide(factor);
		}

		private BigDecimal exactSeparation(int i, int j) {
			return difference(x[j], x[i]).pow(2).add(difference(y[j], y[i]).pow(2)).subtract(exactWeight(i, j).pow(2));
		}

		private double wallDistance(int side, int j) {
			return switch (side) {
				case RIGHT -> xmax - x[j];
				case LEFT -> x[j] - xmin;
				case TOP -> ymax - y[j];
				case BOTTOM -> y[j] - ymin;
				default -> throw new IllegalArgumentException();
			};
		}

		// Rebuild from input values, including the low bits lost in subtractions.
		private ExactConstraint exactConstraint(int i, Constraint p) {
			int j = p.id;
			if (j >= 0) {
				return new ExactConstraint(exactWeight(i, j), difference(x[j], x[i]), difference(y[j], y[i]),
						exactSeparation(i, j).multiply(BigDecimal.valueOf(0.5)));
			}
			BigDecimal h = switch (j) {
				case RIGHT -> difference(xmax, x[i]);
				case LEFT -> difference(x[i], xmin);
				case TOP -> difference(ymax, y[i]);
				case BOTTOM -> difference(y[i], ymin);
				default -> throw new IllegalArgumentException();
			};
			return new ExactConstraint(BigDecimal.ZERO, new BigDecimal(p.b), new BigDecimal(p.c), h);
		}

		private ExactCrossing exactCrossing(int site, Constraint p, Constraint q) {
			ExactConstraint first = exactConstraint(site, p);
			ExactConstraint second = exactConstraint(site, q);
			return new ExactCrossing(first.a.multiply(second.den).subtract(second.a.multiply(first.den)),
					first.b.multiply(second.den).subtract(second.b.multiply(first.den)),
					first.c.multiply(second.den).subtract(second.c.multiply(first.den)));
		}

		// At an owner change q - p has positive derivative. Evaluate the radial
		// quotient with a conjugate if the rational and radical parts cancel.
		private Vertex preciseVertex(int site, Constraint p, Constraint q, int mask) {
			ExactCrossing cross = exactCrossing(site, q, p);
			ExactConstraint first = exactConstraint(site, q);
			BigDecimal h = cross.discriminant();
			BigDecimal s = h.sqrt(CONSTRUCTION);
			BigDecimal ux = cross.a.multiply(cross.b).negate();
			BigDecimal uy = cross.a.multiply(cross.c).negate();
			BigDecimal rational = first.a.multiply(cross.norm()).add(first.b.multiply(ux)).add(first.c.multiply(uy));
			BigDecimal radical = first.b.multiply(cross.c).subtract(first.c.multiply(cross.b));
			BigDecimal denominator = radicalSum(rational, radical, h, s);
			BigDecimal factor = first.den.divide(denominator, CONSTRUCTION);
			double px = new BigDecimal(x[site]).add(factor.multiply(radicalSum(ux, cross.c, h, s))).doubleValue();
			double py = new BigDecimal(y[site]).add(factor.multiply(radicalSum(uy, cross.b.negate(), h, s))).doubleValue();
			return new Vertex((mask & 1) != 0 ? xmax : (mask & 2) != 0 ? xmin : px,
					(mask & 4) != 0 ? ymax : (mask & 8) != 0 ? ymin : py, 0, mask);
		}

		/**
		 * Resolves the intersection between two active constraints.
		 *
		 * The angular intersection already known from envelope construction supplies
		 * the initial branch. Two local Newton corrections improve coordinate
		 * consistency without solving another angular equation.
		 */
		private Vertex resolveVertex(int site, Constraint p, Constraint q, Breakpoint point) {
			int mask = clipMask(p.id) | clipMask(q.id);

			/*
			 * Rectangle corners are known exactly.
			 */
			if (p.id < 0 && q.id < 0) {
				double px = (mask & 1) != 0 ? xmax : xmin;
				double py = (mask & 4) != 0 ? ymax : ymin;

				return new Vertex(px, py, 0, mask);
			}

			double u = point.u;
			double v = point.v;
			if (p.numerator(u, v) < 1e-5 * p.size || q.numerator(u, v) < 1e-5 * q.size
					|| p.den < 1e-6 * p.size * p.size || q.den < 1e-6 * q.size * q.size) {
				return preciseVertex(site, p, q, mask);
			}
			double r0 = radialDistance(p, u, v);
			double r1 = radialDistance(q, u, v);
			double r = Math.min(r0, r1);

			if (!(r > 0) || !Double.isFinite(r)) {
				throw failure("Unresolved envelope vertex for site " + site);
			}

			double rx = r * u;
			double ry = r * v;
			double condition = 1;

			/*
			 * Solve:
			 *
			 * p.b rx + p.c ry + p.a |r| = p.den q.b rx + q.c ry + q.a |r| = q.den
			 */
			for (int iteration = 0; iteration < 2; iteration++) {
				r = FastMath.hypot(rx, ry);

				if (!(r > 0)) {
					break;
				}

				u = rx / r;
				v = ry / r;
				double px = Math.fma(p.a, u, p.b);
				double py = Math.fma(p.a, v, p.c);
				double qx = Math.fma(q.a, u, q.b);
				double qy = Math.fma(q.a, v, q.c);
				double det = differenceOfProducts(px, qy, py, qx);
				double norm = FastMath.hypot(px, py) * FastMath.hypot(qx, qy);

				if (!(norm > 0)) {
					break;
				}

				condition = Math.abs(det) / norm;

				if (!(condition > 1e-14)) {
					break;
				}

				double fp = Math.fma(p.b, rx, Math.fma(p.c, ry, Math.fma(p.a, r, -p.den)));
				double fq = Math.fma(q.b, rx, Math.fma(q.c, ry, Math.fma(q.a, r, -q.den)));
				double dx = differenceOfProducts(py, fq, qy, fp) / det;
				double dy = differenceOfProducts(qx, fp, px, fq) / det;

				/*
				 * This is a local correction, not a new root search. Reject a large step that
				 * could change branches.
				 */
				if (!Double.isFinite(dx) || !Double.isFinite(dy) || Math.max(Math.abs(dx), Math.abs(dy)) > 1e-4 * r) {
					break;
				}

				rx += dx;
				ry += dy;

				if (dx == 0 && dy == 0) {
					break;
				}
			}

			double px = x[site] + rx;
			double py = y[site] + ry;

			if ((mask & 1) != 0) {
				px = xmax;
			} else if ((mask & 2) != 0) {
				px = xmin;
			}

			if ((mask & 4) != 0) {
				py = ymax;
			} else if ((mask & 8) != 0) {
				py = ymin;
			}

			if (!Double.isFinite(px) || !Double.isFinite(py)) {
				throw failure("Non-finite vertex for site " + site);
			}

			/*
			 * Prefer well-conditioned, local constructions when several incident cells
			 * nominate the same topological vertex.
			 */
			double quality = r / Math.max(condition, 1e-15);

			return new Vertex(px, py, quality, mask);
		}

		// -----------------------------------------------------------
		// Half-edge pairing and vertex equivalence
		// -----------------------------------------------------------

		/**
		 * Groups directed site-site edges by unordered site pair.
		 *
		 * Two arrays of linked lists avoid a hash-table allocation for every individual
		 * edge. The first bucket is the smaller site index; the second is the larger
		 * one.
		 */
		private void stitch() {
			HalfEdge[] lower = new HalfEdge[n];
			HalfEdge[] upper = new HalfEdge[n];
			int[] touched = new int[n];

			for (int i = 0; i < n; i++) {
				HalfEdge[] ring = cells[i];

				if (ring == null) {
					continue;
				}

				for (HalfEdge h : ring) {
					if (h.other < 0) {
						continue;
					}

					int a = Math.min(h.site, h.other);
					h.link = lower[a];
					lower[a] = h;
				}
			}

			for (int a = 0; a < n; a++) {
				int count = 0;
				HalfEdge h = lower[a];

				while (h != null) {
					HalfEdge next = h.link;
					int b = Math.max(h.site, h.other);

					if (upper[b] == null) {
						touched[count++] = b;
					}

					h.link = upper[b];
					upper[b] = h;
					h = next;
				}

				for (int k = 0; k < count; k++) {
					int b = touched[k];

					pairGroup(a, b, upper[b]);

					upper[b] = null;
				}
			}
		}

		private void pairGroup(int a, int b, HalfEdge head) {
			/*
			 * Ordinary case: one edge from each site.
			 */
			HalfEdge second = head.link;

			if (second != null && second.link == null && head.site != second.site) {
				HalfEdge left = head.site == a ? head : second;
				HalfEdge right = head.site == a ? second : head;

				pair(left, right);

				return;
			}

			/*
			 * A site pair may share multiple disconnected portions of the same hyperbola
			 * branch. Order them by transverse position.
			 */
			int na = 0;
			int nb = 0;

			for (HalfEdge h = head; h != null; h = h.link) {
				if (h.site == a) {
					na++;
				} else {
					nb++;
				}
			}

			if (na == 0 || na != nb) {
				defect(a, b, "Unequal half-edge counts: " + na + " and " + nb);

				return;
			}

			HalfEdge[] as = new HalfEdge[na];
			HalfEdge[] bs = new HalfEdge[nb];
			Comparator<HalfEdge> order = (h, k) -> {
				int lower = transverse(a, b, h.lower, k.lower);
				return lower != 0 ? lower : transverse(a, b, h.upper, k.upper);
			};
			int ia = 0;
			int ib = 0;

			for (HalfEdge h = head; h != null; h = h.link) {
				Vertex p = h.start;
				Vertex q = h.next.start;

				boolean forward = transverse(a, b, p, q) <= 0;
				h.lower = forward ? p : q;
				h.upper = forward ? q : p;

				if (h.site == a) {
					as[ia++] = h;
				} else {
					bs[ib++] = h;
				}
			}

			Arrays.sort(as, order);
			Arrays.sort(bs, order);
			for (int k = 1; k < na; k++) {
				if (order.compare(as[k - 1], as[k]) == 0 || order.compare(bs[k - 1], bs[k]) == 0) {
					defect(a, b, "Indistinguishable transverse intervals");
					return;
				}
			}

			for (int k = 0; k < na; k++) {
				pair(as[k], bs[k]);
			}
		}

		private int transverse(int a, int b, Vertex p, Vertex q) {
			if (safeExponent(x[a]) && safeExponent(y[a]) && safeExponent(x[b]) && safeExponent(y[b])
					&& safeExponent(p.x) && safeExponent(p.y) && safeExponent(q.x) && safeExponent(q.y)) {
				return -RobustPredicates.parallel2d(x[a], y[a], x[b], y[b], p.x, p.y, q.x, q.y);
			}
			return difference(x[b], x[a]).multiply(difference(p.y, q.y))
					.compareTo(difference(y[b], y[a]).multiply(difference(p.x, q.x)));
		}

		private void pair(HalfEdge a, HalfEdge b) {
			if (a.site != b.other || b.site != a.other || a.twin != null || b.twin != null) {
				defect(a.site, b.site, "Invalid half-edge pairing");

				return;
			}

			Vertex a0 = a.start.root();
			Vertex a1 = a.next.start.root();
			Vertex b0 = b.start.root();
			Vertex b1 = b.next.start.root();

			/*
			 * Different sides of the clipping rectangle cannot represent the same vertex.
			 * Adjacent sides can, at a corner.
			 */
			if (!compatibleMasks(a0.mask, b1.mask) || !compatibleMasks(a1.mask, b0.mask)) {
				defect(a.site, b.site, "Incompatible clipping endpoints");

				return;
			}

			/*
			 * This test detects grossly inconsistent arc matching. It never causes
			 * unrelated vertices to be merged by spatial proximity: pairing has already
			 * been established topologically.
			 */
			if (!consistent(a0, b1) || !consistent(a1, b0)) {
				defect(a.site, b.site, "Inconsistent shared-edge endpoints");

				return;
			}

			a.twin = b;
			b.twin = a;

			union(a0, b1);
			union(a1, b0);
		}

		private boolean consistent(Vertex a, Vertex b) {
			double magnitude = Math.max(Math.max(Math.abs(a.x), Math.abs(a.y)), Math.max(Math.abs(b.x), Math.abs(b.y)));
			double roundoff = 128 * Math.ulp(magnitude);

			/*
			 * quality estimates the sensitivity of the individual vertex constructions. The
			 * additional allowance is local rather than proportional to the global clipping
			 * extent.
			 */
			double allowance = roundoff + 2e-11 * (a.quality + b.quality);

			return Math.abs(a.x - b.x) <= allowance && Math.abs(a.y - b.y) <= allowance;
		}

		private void union(Vertex a, Vertex b) {
			a = a.root();
			b = b.root();

			if (a == b) {
				return;
			}

			if (a.rank < b.rank) {
				Vertex temp = a;
				a = b;
				b = temp;
			}

			int mask = a.mask | b.mask;

			if (!compatibleMasks(a.mask, b.mask)) {
				throw failure("Conflicting vertex clipping constraints");
			}

			if (b.quality < a.quality) {
				a.x = b.x;
				a.y = b.y;
				a.quality = b.quality;
			}

			a.mask = mask;

			if ((mask & 1) != 0) {
				a.x = xmax;
			} else if ((mask & 2) != 0) {
				a.x = xmin;
			}

			if ((mask & 4) != 0) {
				a.y = ymax;
			} else if ((mask & 8) != 0) {
				a.y = ymin;
			}

			b.parent = a;

			if (a.rank == b.rank) {
				a.rank++;
			}
		}

		private void defect(int i, int j, String reason) {
			defectCount++;

			if (check) {
				throw failure(reason + " for sites " + i + " and " + j);
			}

			rejected[i] = true;
			rejected[j] = true;
		}

		// -----------------------------------------------------------
		// Shared edge generation
		// -----------------------------------------------------------

		private void flattenCellEdges(int i) {
			HalfEdge[] ring = cells[i];

			if (ring == null) {
				return;
			}

			for (HalfEdge h : ring) {
				if (h.other < 0) {
					h.line = straight(h);
					continue;
				}

				if (h.twin == null) {
					/*
					 * An unmatched edge was already recorded during stitching. Its incident cell is
					 * rejected.
					 */
					continue;
				}

				/*
				 * The smaller site index owns geometric construction.
				 */
				if (h.site > h.other) {
					continue;
				}

				Vertex p = h.start;
				Vertex q = h.next.start;
				Coordinate[] line;

				if (p == q || samePosition(p, q)) {
					line = straight(h);
				} else if (w[h.site] == w[h.other]) {
					line = straight(h);
				} else {
					/*
					 * A two-edge cell requires an interior point on at least one curved edge to
					 * remain representable.
					 */
					boolean forceInterior = cells[h.site].length == 2 || cells[h.other].length == 2;
					line = new Hyperbola(h.site, h.other, h.den).flatten(p, q, forceInterior);
				}

				h.line = line;
				h.twin.line = line;
				h.twin.reverse = true;
			}
		}

		private Coordinate[] straight(HalfEdge h) {
			Vertex a = h.start;
			Vertex b = h.next.start;

			return new Coordinate[] { output(a.x, a.y), output(b.x, b.y) };
		}

		// -----------------------------------------------------------
		// Direct hyperbola tessellation
		// -----------------------------------------------------------

		/**
		 * The site-pair frame has its x-axis along the focal axis and its y-axis
		 * perpendicular to that axis.
		 *
		 * In this frame a bisector is:
		 *
		 * <pre>
		 * X(t) = A cosh(t)
		 * Y(t) = B sinh(t)
		 * </pre>
		 *
		 * A is signed, selecting the correct branch.
		 *
		 * For an interval with hyperbolic midpoint m and half-span h, the tangent at m
		 * is parallel to the chord. The exact maximum perpendicular chord deviation is:
		 *
		 * <pre>
		 * |A| B (cosh(h) - 1)
		 * -------------------
		 * hypot(A sinh(m), B cosh(m))
		 * </pre>
		 *
		 * Subdivision uses q = exp(-|t1 - t0| / 2). Its child value is simply sqrt(q),
		 * so no hyperbolic functions are needed recursively.
		 */
		private final class Hyperbola {
			final int i;
			final int j;
			final double ex;
			final double ey;
			final double nx;
			final double ny;
			final double A;
			final double B;
			final double C;
			final double absA;
			final double sign;

			/*
			 * The focus nearest the selected branch's vertex.
			 */
			final double fx;
			final double fy;
			final double vertexOffset;

			Hyperbola(int i, int j, double den) {
				this.i = i;
				this.j = j;
				double dx = x[j] - x[i];
				double dy = y[j] - y[i];
				double d = FastMath.hypot(dx, dy);
				ex = dx / d;
				ey = dy / d;
				nx = -ey;
				ny = ex;
				double dw = weightDifference(w[i], w[j]);
				A = 0.5 * dw;
				C = 0.5 * d;
				absA = Math.abs(A);
				sign = Math.copySign(1.0, A);
				double b2 = 0.5 * den;

				if (!(b2 > 0) || !Double.isFinite(b2)) {
					throw failure("Invalid hyperbola for sites " + i + ", " + j);
				}

				B = Math.sqrt(b2);
				fx = A > 0 ? x[j] : x[i];
				fy = A > 0 ? y[j] : y[i];

				/*
				 * C - |A|, evaluated without cancellation.
				 */
				vertexOffset = b2 / (C + absA);
			}

			Coordinate[] flatten(Vertex p, Vertex q, boolean forceInterior) {
				double s0 = projection(p.x - fx, p.y - fy, nx, ny);
				double s1 = projection(q.x - fx, q.y - fy, nx, ny);
				List<Coordinate> out = new ArrayList<>(8);

				out.add(output(p.x, p.y));

				/*
				 * Split at the hyperbola vertex. On either side, both local coordinates vary
				 * monotonically, so the maximum distance to the supporting line is also the
				 * maximum distance to the finite chord segment.
				 */
				if ((s0 < 0 && s1 > 0) || (s0 > 0 && s1 < 0)) {
					subdivide(s0, 0, intervalQ(s0, 0), out, 0);

					out.add(point(0));

					subdivide(0, s1, intervalQ(0, s1), out, 0);
				} else if (s0 != s1) {
					double q0 = intervalQ(s0, s1);

					subdivide(s0, s1, q0, out, 0);

					if (forceInterior && out.size() == 1) {
						double sm = midpoint(s0, s1, q0);

						if (sm != s0 && sm != s1) {
							out.add(point(sm));
						}
					}
				}

				/*
				 * Use the globally shared endpoint coordinates rather than independently
				 * evaluating endpoint parameterizations.
				 */
				out.add(output(q.x, q.y));

				return out.toArray(Coordinate[]::new);
			}

			/**
			 * On one side of the vertex,
			 *
			 * exp(|t|) = (hypot(B, s) + |s|) / B.
			 *
			 * The common factor B cancels in the ratio.
			 */
			private double intervalQ(double s0, double s1) {
				double e0 = FastMath.hypot(B, s0) + Math.abs(s0);
				double e1 = FastMath.hypot(B, s1) + Math.abs(s1);
				double lo = Math.min(e0, e1);
				double hi = Math.max(e0, e1);
				double q = Math.sqrt(lo) / Math.sqrt(hi);

				if (!(q > 0) || !Double.isFinite(q)) {
					throw failure("Invalid hyperbolic interval " + i + "|" + j);
				}

				return Math.min(1.0, q);
			}

			/**
			 * At the hyperbolic midpoint:
			 *
			 * s_m = (s0 + s1) / (2 cosh(h)) = (s0 + s1) q / (1 + q^2).
			 */
			private double midpoint(double s0, double s1, double q) {
				return (s0 + s1) * (q / (1 + q * q));
			}

			/**
			 * Emits interior points only. Endpoints are supplied by the shared topological
			 * vertices.
			 */
			private void subdivide(double s0, double s1, double q, List<Coordinate> out, int depth) {
				double sm = midpoint(s0, s1, q);

				/*
				 * cosh(h) - 1 = (1 - q)^2 / (2q).
				 *
				 * This form remains accurate for short arcs.
				 */
				double delta = 1 - q;
				double kMinusOne = delta * delta / (2 * q);

				/*
				 * A^2 sinh(m)^2 + B^2 cosh(m)^2 = B^2 + C^2 (s_m / B)^2.
				 */
				double speed = FastMath.hypot(B, C * (sm / B));
				double sagitta = absA * (B / speed) * kMinusOne;

				if (Double.isFinite(sagitta) && sagitta <= tol) {
					return;
				}

				if (depth >= MAX_SUBDIVISION_DEPTH || sm == s0 || sm == s1 || !(q < 1)) {
					throw failure("Hyperbola subdivision did not converge: " + i + "|" + j);
				}

				double childQ = Math.sqrt(q);

				subdivide(s0, sm, childQ, out, depth + 1);

				out.add(point(sm));

				subdivide(sm, s1, childQ, out, depth + 1);
			}

			/**
			 * Evaluates a hyperbola point from its transverse coordinate. Uses an offset
			 * from the nearer focus to avoid subtracting nearly equal focal and semi-axis
			 * distances at the vertex.
			 */
			private Coordinate point(double s) {
				double sinh = s / B;
				double cosh = FastMath.hypot(1, sinh);

				/*
				 * cosh(t) - 1 = sinh(t)^2 / (cosh(t) + 1).
				 */
				double coshMinusOne = sinh * (sinh / (cosh + 1));
				double offset = sign * Math.fma(absA, coshMinusOne, -vertexOffset);
				double px = Math.fma(offset, ex, Math.fma(s, nx, fx));
				double py = Math.fma(offset, ey, Math.fma(s, ny, fy));

				if (!Double.isFinite(px) || !Double.isFinite(py)) {
					throw failure("Non-finite hyperbola point " + i + "|" + j);
				}

				return output(px, py);
			}
		}

		// -----------------------------------------------------------
		// Polygon assembly
		// -----------------------------------------------------------

		private List<Polygon> polygons(int i) {
			HalfEdge[] edges = cells[i];

			if (edges == null || rejected[i]) {
				return List.of();
			}

			int capacity = 1;

			for (HalfEdge edge : edges) {
				if (edge.line == null) {
					if (check) {
						throw failure("Missing geometry for site " + i);
					}

					return List.of();
				}

				capacity += edge.line.length - 1;
			}

			List<Coordinate> ring = new ArrayList<>(capacity);

			for (HalfEdge h : edges) {
				append(ring, h.line, h.reverse);
			}

			if (ring.size() < 4) {
				if (check) {
					throw failure("Collapsed polygon for site " + i);
				}

				return List.of();
			}

			Coordinate first = ring.get(0);
			Coordinate last = ring.get(ring.size() - 1);

			if (!first.equals2D(last)) {
				throw failure("Open polygon ring for site " + i);
			}

			Polygon polygon = gf.createPolygon(ring.toArray(Coordinate[]::new));

			if (check) {
				validatePolygon(polygon, i);
			}

			if (!trim || clip.contains(polygon.getEnvelopeInternal())) {
				if (trim) {
					// clipped cells are rounded by overlay, so round whole cells to conform
					polygon.apply((CoordinateFilter) gf.getPrecisionModel()::makePrecise);
					polygon.geometryChanged();
				}

				polygon.setUserData(i);

				return List.of(polygon);
			}

			if (!clip.intersects(polygon.getEnvelopeInternal())) {
				return List.of();
			}

			Geometry clipped = polygon.intersection(clipGeometry);
			List<Polygon> result = new ArrayList<>(1);

			collectPolygons(clipped, i, result);

			return result;
		}

		/**
		 * Copies coordinates into the output polygon to avoid aliasing mutable JTS
		 * coordinates between independently editable polygons.
		 */
		private void append(List<Coordinate> ring, Coordinate[] line, boolean reverse) {
			int start = reverse ? line.length - 1 : 0;
			int step = reverse ? -1 : 1;

			if (!ring.isEmpty()) {
				Coordinate previous = ring.get(ring.size() - 1);

				if (!previous.equals2D(line[start])) {
					throw failure("Disconnected half-edge geometry");
				}

				start += step;
			}

			for (int k = start; k >= 0 && k < line.length; k += step) {
				Coordinate p = line[k];

				if (ring.isEmpty() || !ring.get(ring.size() - 1).equals2D(p)) {
					ring.add(new Coordinate(p));
				}
			}
		}

		private void collectPolygons(Geometry geometry, int site, List<Polygon> out) {
			if (geometry.isEmpty()) {
				return;
			}

			if (geometry instanceof Polygon polygon) {
				if (check) {
					validatePolygon(polygon, site);
				}

				polygon.setUserData(site);
				out.add(polygon);
			} else if (geometry instanceof GeometryCollection collection) {
				for (int i = 0; i < collection.getNumGeometries(); i++) {
					collectPolygons(collection.getGeometryN(i), site, out);
				}
			}
		}

		private void validatePolygon(Polygon polygon, int site) {
			IsValidOp validation = new IsValidOp(polygon);

			if (!validation.isValid()) {
				throw failure("Invalid polygon for site " + site + ": " + validation.getValidationError());
			}
		}
	}

	// ---------------------------------------------------------------
	// Envelope data
	// ---------------------------------------------------------------

	/**
	 * Unnormalized reciprocal-radius constraint:
	 *
	 * rho(t) = (a + b cos(t) + c sin(t)) / den
	 *
	 * Keeping the denominator separate avoids explicitly forming very large
	 * reciprocal coefficients for nearly dominated sites.
	 */
	private static final class Constraint {
		final int id;
		final double a;
		final double b;
		final double c;
		final double den;
		final double size;

		Constraint(int id, double a, double b, double c, double den) {
			this.id = id;
			this.a = a;
			this.b = b;
			this.c = c;
			this.den = den;
			size = Math.max(Math.abs(a), Math.max(Math.abs(b), Math.abs(c)));
		}

		double numerator(double cos, double sin) {
			return Math.fma(b, cos, Math.fma(c, sin, a));
		}
	}

	private record ExactConstraint(BigDecimal a, BigDecimal b, BigDecimal c, BigDecimal den) {
	}

	private record ExactCrossing(BigDecimal a, BigDecimal b, BigDecimal c) {
		BigDecimal norm() {
			return b.pow(2).add(c.pow(2));
		}

		BigDecimal discriminant() {
			return norm().subtract(a.pow(2));
		}

		// t = tan((theta - pi)/2) increases from -infinity to +infinity.
		// The sign of the derivative identifies the branch, even for a linear root.
		QuadraticRoot root(int branch) {
			BigDecimal leading = a.add(b);
			if (leading.signum() == 0 && branch != -c.signum()) {
				return null; // positive x seam
			}
			return new QuadraticRoot(leading, c.negate(), a.subtract(b), branch);
		}
	}

	private static final Breakpoint START = new Breakpoint(null, null, 0, 1, 0, 0);
	private static final Breakpoint END = new Breakpoint(null, null, 0, 1, 0, 0);

	private static final class Breakpoint {
		Constraint p, q;
		int branch;
		double u, v, error;
		double key;
		QuadraticRoot root;

		Breakpoint() {
		}

		Breakpoint(Constraint p, Constraint q, int branch, double u, double v, double error) {
			set(p, q, branch, u, v, error);
		}

		Breakpoint copy() {
			Breakpoint copy = new Breakpoint(p, q, branch, u, v, error);
			copy.key = key;
			copy.root = root;
			return copy;
		}

		void set(Constraint p, Constraint q, int branch, double u, double v, double error) {
			root = null;
			this.p = p;
			this.q = q;
			this.branch = branch;
			this.u = u;
			this.v = v;
			this.error = error;
			// Monotone along the four sides of the L1 unit circle.
			double x = u / (Math.abs(u) + Math.abs(v));
			key = v >= 0 ? 1 - x : 3 + x;
		}
	}

	private static final class Buffer {
		Constraint[] owner;
		Breakpoint[] start;
		int size;

		Buffer(int capacity) {
			owner = new Constraint[capacity];
			start = new Breakpoint[capacity];
		}

		void clear() {
			size = 0;
		}

		// The caller emits only strictly positive intervals in circular order.
		void emit(Constraint constraint, Breakpoint point) {
			if (size > 0 && owner[size - 1] == constraint) {
				return;
			}
			if (size == owner.length) {
				owner = Arrays.copyOf(owner, size << 1);
				start = Arrays.copyOf(start, size << 1);
			}
			owner[size] = constraint;
			start[size++] = point;
		}
	}

	// ---------------------------------------------------------------
	// Topological data
	// ---------------------------------------------------------------

	private static final class Vertex {
		double x;
		double y;
		double quality;
		int mask;
		int rank;
		Vertex parent;

		Vertex(double x, double y, double quality, int mask) {
			this.x = x;
			this.y = y;
			this.quality = quality;
			this.mask = mask;
			parent = this;
		}

		Vertex root() {
			Vertex p = this;

			while (p.parent != p) {
				p = p.parent;
			}

			Vertex current = this;

			while (current.parent != current) {
				Vertex next = current.parent;
				current.parent = p;
				current = next;
			}

			return p;
		}
	}

	private static final class HalfEdge {
		final int site;
		final int other;
		final double den;
		Vertex start;
		HalfEdge next;
		HalfEdge twin;

		/*
		 * Temporary linked-list and sorting fields used during stitching.
		 */
		HalfEdge link;
		Vertex lower;
		Vertex upper;
		Coordinate[] line;
		boolean reverse;

		HalfEdge(int site, int other, Vertex start, double den) {
			this.den = den;
			this.site = site;
			this.other = other;
			this.start = start;
		}
	}

	private static final class Node {
		int lo;
		int hi;
		double xmin;
		double ymin;
		double xmax;
		double ymax;
		double maxWeight;
		Node left;
		Node right;
	}

	private record SiteKey(double x, double y) {
		static SiteKey of(double x, double y) {
			/*
			 * Canonicalize signed zeros to match coordinate == semantics.
			 */
			return new SiteKey(x == 0 ? 0 : x, y == 0 ? 0 : y);
		}
	}

	// ---------------------------------------------------------------
	// Numerical and miscellaneous helpers
	// ---------------------------------------------------------------

	// Every nonzero input in this range is a multiple of 2^-502.
	// Degree-two expansion products and their residuals stay representable.
	private static boolean safeExponent(double x) {
		return x == 0 || Math.abs(Math.getExponent(x)) <= 450;
	}

	private static BigDecimal difference(double a, double b) {
		return new BigDecimal(a).subtract(new BigDecimal(b));
	}

	private static BigDecimal radicalSum(BigDecimal a, BigDecimal b, BigDecimal h, BigDecimal sqrt) {
		BigDecimal term = b.multiply(sqrt);
		if (a.signum() * b.signum() < 0) {
			return a.pow(2).subtract(b.pow(2).multiply(h)).divide(a.subtract(term), CONSTRUCTION);
		}
		return a.add(term);
	}

	private static double upperRadius(Constraint c, Breakpoint point) {
		// Bound the effect of both direction components and numerator roundoff.
		// A nonpositive lower bound disables pruning for this envelope.
		double lower = c.numerator(point.u, point.v) - c.size * (4 * point.error + 1e-14);
		return lower > 0 ? Math.nextUp(c.den * (1 + 2 * REL_ERROR) / lower) : Double.POSITIVE_INFINITY;
	}

	private static double radialDistance(Constraint c, double cos, double sin) {
		double numerator = c.numerator(cos, sin);

		return numerator > 0 ? c.den / numerator : Double.POSITIVE_INFINITY;
	}

	/**
	 * Compensated difference of products, using fused multiply-add to recover the
	 * rounding error in the second product.
	 */
	private static double differenceOfProducts(double a, double b, double c, double d) {
		double cd = c * d;
		double error = Math.fma(-c, d, cd);

		return Math.fma(a, b, -cd) + error;
	}

	private static double projection(double x, double y, double nx, double ny) {
		return Math.fma(x, nx, y * ny);
	}

	private static boolean samePosition(Vertex a, Vertex b) {
		return a.x == b.x && a.y == b.y;
	}

	private static int clipMask(int id) {
		return switch (id) {
			case RIGHT -> 1;
			case LEFT -> 2;
			case TOP -> 4;
			case BOTTOM -> 8;
			default -> 0;
		};
	}

	private static boolean compatibleMasks(int a, int b) {
		int union = a | b;

		return (union & 3) != 3 && (union & 12) != 12;
	}

	private static double maxAbs(Envelope e) {
		return Math.max(Math.max(Math.abs(e.getMinX()), Math.abs(e.getMaxX())), Math.max(Math.abs(e.getMinY()), Math.abs(e.getMaxY())));
	}

	private static Envelope defaultClip(Envelope data, double minWeight, double maxWeight) {
		double diagonal = data.getDiameter();

		if (!(diagonal > 0)) {
			diagonal = 1;
		}

		/*
		 * A common additive weight offset does not change the diagram. Use the weight
		 * range rather than absolute weight magnitudes.
		 */
		double range = maxWeight - minWeight;

		if (!Double.isFinite(range)) {
			range = diagonal;
		}

		double half = DEFAULT_BOUNDS_SCALE * (diagonal + 2 * range + 1);
		double cx = 0.5 * data.getMinX() + 0.5 * data.getMaxX();
		double cy = 0.5 * data.getMinY() + 0.5 * data.getMaxY();

		/*
		 * Ensure that a translated single-site dataset still receives a representable
		 * bounding rectangle.
		 */
		half = Math.max(half, 8 * Math.ulp(Math.max(Math.abs(cx), Math.abs(cy))));

		return new Envelope(cx - half, cx + half, cy - half, cy + half);
	}

	private static void validateBounds(Envelope bounds) {
		if (bounds.isNull() || !(bounds.getWidth() > 0) || !(bounds.getHeight() > 0) || !Double.isFinite(bounds.getWidth())
				|| !Double.isFinite(bounds.getHeight()) || !Double.isFinite(bounds.getMinX()) || !Double.isFinite(bounds.getMaxX())
				|| !Double.isFinite(bounds.getMinY()) || !Double.isFinite(bounds.getMaxY())) {
			throw new IllegalArgumentException("Bounds must be finite and non-empty");
		}
	}

	private static int mapCapacity(int n) {
		return (int) Math.min(Integer.MAX_VALUE - 8L, Math.max(16L, 4L * n / 3 + 1));
	}

	private static void forRange(int size, boolean parallel, IntConsumer action) {
		if (parallel) {
			IntStream.range(0, size).parallel().forEach(action);
		} else {
			for (int i = 0; i < size; i++) {
				action.accept(i);
			}
		}
	}

	private static IllegalStateException failure(String message) {
		return new IllegalStateException(message);
	}
}
