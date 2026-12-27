package micycle.pgs.commons;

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
import org.locationtech.jts.math.DD;
import org.locationtech.jts.operation.valid.IsValidOp;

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
	private static final double PI = Math.PI;
	private static final double TWO_PI = 2 * PI;
	private static final int RIGHT = -1;
	private static final int TOP = -2;
	private static final int LEFT = -3;
	private static final int BOTTOM = -4;
	private static final int LEAF_SIZE = 12;
	private static final int PARALLEL_THRESHOLD = 256;
	private static final int WORK_BLOCK = 64;
	private static final int MAX_SUBDIVISION_DEPTH = 64;

	/*
	 * Angular roundoff, not a spatial merging tolerance.
	 */
	private static final double ANG_EPS = 8 * Math.ulp(TWO_PI);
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
		defects = 0;

		if (sites == null || sites.isEmpty()) {
			return List.of();
		}

		Run run = new Run(sites, bounds, strict);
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
		final double scale;
		final double tol;
		final double xmin;
		final double xmax;
		final double ymin;
		final double ymax;
		final Envelope clip;
		final Geometry clipGeometry;
		final boolean trim;
		final boolean check;
		final SpatialIndex index;
		final HalfEdge[][] cells;
		final boolean[] rejected;
		int defectCount;

		Run(List<Coordinate> sites, Envelope bounds, boolean check) {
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

			active = deduplicate();
			clip = bounds == null ? defaultClip(data, minWeight, maxWeight) : new Envelope(bounds);

			validateBounds(clip);

			/*
			 * The polar representation requires that each focal site be strictly inside the
			 * working rectangle.
			 */
			Envelope box = new Envelope(clip);
			boolean external = false;

			for (int i : active) {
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
			scale = Math.scalb(1.0, shift);
			double scaledTolerance = Math.scalb(tolerance, shift);
			tol = scaledTolerance > 0 ? scaledTolerance : Double.MIN_VALUE;

			for (int i = 0; i < n; i++) {
				x[i] = Math.scalb(x[i], shift);
				y[i] = Math.scalb(y[i], shift);
			}

			xmin = Math.scalb(box.getMinX(), shift);
			xmax = Math.scalb(box.getMaxX(), shift);
			ymin = Math.scalb(box.getMinY(), shift);
			ymax = Math.scalb(box.getMaxY(), shift);

			if (!(xmin < xmax && ymin < ymax)) {
				throw failure("Working bounds lost numerical precision");
			}

			for (int i : active) {
				if (!(x[i] > xmin && x[i] < xmax && y[i] > ymin && y[i] < ymax)) {
					throw failure("Site not strictly inside working bounds: " + i);
				}
			}

			index = new SpatialIndex();
			cells = new HalfEdge[n][];
			rejected = new boolean[n];
		}

		List<Polygon> compute() {
			/*
			 * Stage 1: independent analytic envelopes.
			 */
			int blocks = (active.length + WORK_BLOCK - 1) / WORK_BLOCK;

			forRange(blocks, active.length >= PARALLEL_THRESHOLD, block -> {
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
			forRange(active.length, active.length >= PARALLEL_THRESHOLD, k -> flattenCellEdges(active[k]));

			/*
			 * Stage 4: assemble polygons from shared geometry.
			 */
			/*
			 * active is reordered by the KD-tree. Use ascending site order for the public
			 * result.
			 */
			IntStream output = IntStream.range(0, n);

			if (active.length >= PARALLEL_THRESHOLD) {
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

			SpatialIndex() {
				root = build(0, active.length);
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
					int i = active[k];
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
					int pivot = active[(lo + hi) >>> 1];

					while (i <= j) {
						while (compare(active[i], pivot, splitX) < 0) {
							i++;
						}

						while (compare(active[j], pivot, splitX) > 0) {
							j--;
						}

						if (i <= j) {
							int t = active[i];
							active[i] = active[j];
							active[j] = t;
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
			boolean dominated;

			HalfEdge[] build(int i) {
				site = i;
				sx = x[i];
				sy = y[i];
				sw = w[i];
				dominated = false;

				initialiseClip();

				visit(index.root);

				if (dominated) {
					return null;
				}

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

				current.add(right, 0);

				current.add(top, FastMath.atan2(t, r));

				current.add(left, FastMath.atan2(t, -l));

				current.add(bottom, FastMath.atan2(-b, -l) + TWO_PI);

				current.add(right, FastMath.atan2(-b, r) + TWO_PI);

				radius = FastMath.hypot(Math.max(l, r), Math.max(t, b));
				radius = conservativeRadius(radius);
			}

			/**
			 * Lower bound on the distance to any potentially active bisector represented by
			 * this subtree.
			 */
			private double lowerBound(Node node) {
				double dx = Math.max(Math.max(node.xmin - sx, sx - node.xmax), 0);
				double dy = Math.max(Math.max(node.ymin - sy, sy - node.ymax), 0);
				double d = FastMath.hypot(dx, dy);
				double dw = weightDifference(node.maxWeight, sw);

				if (dw == Double.POSITIVE_INFINITY) {
					return Double.NEGATIVE_INFINITY;
				}

				if (dw == Double.NEGATIVE_INFINITY) {
					return Double.POSITIVE_INFINITY;
				}

				/*
				 * Bias comparisons toward visiting ambiguous subtrees.
				 */
				double error = 16 * Math.ulp(Math.max(d, Math.abs(dw)));

				return 0.5 * (d - dw) - error;
			}

			/**
			 * Nearer weighted subtrees are visited first. This avoids a per-cell priority
			 * queue while retaining branch-and-bound pruning.
			 */
			private void visit(Node node) {
				if (dominated) {
					return;
				}

				if (node.left == null) {
					for (int k = node.lo; k < node.hi; k++) {
						int j = active[k];

						if (j != site) {
							consider(j);

							if (dominated) {
								return;
							}
						}
					}

					return;
				}

				Node first = node.left;
				Node second = node.right;
				double firstBound = lowerBound(first);
				double secondBound = lowerBound(second);

				if (secondBound < firstBound) {
					Node tmp = first;
					first = second;
					second = tmp;
					double t = firstBound;
					firstBound = secondBound;
					secondBound = t;
				}

				if (firstBound <= radius) {
					visit(first);
				}

				/*
				 * The first subtree may have substantially reduced radius.
				 */
				if (!dominated && secondBound <= radius) {
					visit(second);
				}
			}

			private void consider(int j) {
				double dx = x[j] - sx;
				double dy = y[j] - sy;
				double dw = weightDifference(w[j], sw);

				if (dw == Double.POSITIVE_INFINITY) {
					dominated = true;
					return;
				}

				if (dw == Double.NEGATIVE_INFINITY) {
					return;
				}

				double d = FastMath.hypot(dx, dy);

				if (!(d > 0)) {
					throw failure("Distinct centres lost numerical separation: " + site + ", " + j);
				}

				double adw = Math.abs(dw);
				double uncertainty = 16 * Math.ulp(Math.max(d, adw));

				/*
				 * Cheap candidate lower bound, computed before allocating a constraint.
				 */
				if (0.5 * (d - dw) - uncertainty > radius) {
					return;
				}

				double den;

				if (adw < d - uncertainty) {
					/*
					 * Factored difference of squares avoids most of the cancellation near internal
					 * tangency.
					 */
					den = 0.5 * (d - adw) * (d + adw);
				} else if (adw > d + uncertainty) {
					if (dw > 0) {
						dominated = true;
					}

					return;
				} else {
					/*
					 * Filtered double-double predicate for nearly tangent pairs.
					 */
					DD discriminant = discriminant(site, j);
					double value = discriminant.doubleValue();

					if (!(value > 0)) {
						if (dw >= 0) {
							dominated = true;
						}

						return;
					}

					den = 0.5 * value;
				}

				if (!(den > 0) || !Double.isFinite(den)) {
					throw failure("Unrepresentable site constraint: " + site + ", " + j);
				}

				Constraint candidate = new Constraint(j, dw, dx, dy, den);

				if (insert(candidate)) {
					radius = conservativeRadius(maxRadius());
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
					double lo = current.start[k];
					double hi = k + 1 < current.size ? current.start[k + 1] : TWO_PI;
					double a = differenceOfProducts(candidate.a, incumbent.den, incumbent.a, candidate.den);
					double b = differenceOfProducts(candidate.b, incumbent.den, incumbent.b, candidate.den);
					double c = differenceOfProducts(candidate.c, incumbent.den, incumbent.c, candidate.den);
					double amplitude = FastMath.hypot(b, c);

					if (!(amplitude > Math.abs(a))) {
						/*
						 * No proper crossing. A tangential equality has zero angular measure.
						 */
						if (a > 0) {
							spare.emit(candidate, lo, hi);
							changed = true;
						} else {
							spare.emit(incumbent, lo, hi);
						}

						continue;
					}

					double phi = FastMath.atan2(c, b);
					double alpha = FastMath.acos(clamp(-a / amplitude, -1, 1));
					double begin = positiveAngle(phi - alpha);
					double end = positiveAngle(phi + alpha);

					if (begin == end) {
						/*
						 * Crossing separation below angular precision.
						 */
						if (a > 0) {
							spare.emit(candidate, lo, hi);
							changed = true;
						} else {
							spare.emit(incumbent, lo, hi);
						}

						continue;
					}

					if (begin < end) {
						/*
						 * Candidate wins [begin, end].
						 */
						double u = Math.max(lo, begin);
						double v = Math.min(hi, end);

						if (v - u <= ANG_EPS) {
							spare.emit(incumbent, lo, hi);
							continue;
						}

						spare.emit(incumbent, lo, u);
						spare.emit(candidate, u, v);
						spare.emit(incumbent, v, hi);

						changed = true;
					} else {
						/*
						 * Candidate wins [0, end] and [begin, 2pi]. The incumbent wins the intervening
						 * interval.
						 */
						double u = Math.max(lo, end);
						double v = Math.min(hi, begin);

						if (v - u <= ANG_EPS) {
							spare.emit(candidate, lo, hi);
							changed = true;
							continue;
						}

						if (u - lo > ANG_EPS || hi - v > ANG_EPS) {
							changed = true;
						}

						spare.emit(candidate, lo, u);
						spare.emit(incumbent, u, v);
						spare.emit(candidate, v, hi);
					}
				}

				if (!changed || spare.size == 0) {
					return false;
				}

				spare.start[0] = 0;
				Buffer tmp = current;
				current = spare;
				spare = tmp;

				return true;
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

					double angle = current.start[k];
					double cos = FastMath.cos(angle);
					double sin = FastMath.sin(angle);
					double r0 = radialDistance(p, cos, sin);
					double r1 = radialDistance(q, cos, sin);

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
					double angle = current.start[index];
					Vertex v = resolveVertex(site, p, q, angle);
					ring[k] = new HalfEdge(site, q.id, v);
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

		private DD discriminant(int i, int j) {
			DD dx = DD.valueOf(x[j]).subtract(x[i]);
			DD dy = DD.valueOf(y[j]).subtract(y[i]);
			DD dw = DD.valueOf(w[j]).subtract(w[i]).multiply(scale);

			return dx.sqr().add(dy.sqr()).subtract(dw.sqr());
		}

		/**
		 * Resolves the intersection between two active constraints.
		 *
		 * The angular intersection already known from envelope construction supplies
		 * the initial branch. Two local Newton corrections improve coordinate
		 * consistency without solving another angular equation.
		 */
		private Vertex resolveVertex(int site, Constraint p, Constraint q, double angle) {
			int mask = clipMask(p.id) | clipMask(q.id);

			/*
			 * Rectangle corners are known exactly.
			 */
			if (p.id < 0 && q.id < 0) {
				double px = (mask & 1) != 0 ? xmax : xmin;
				double py = (mask & 4) != 0 ? ymax : ymin;

				return new Vertex(px, py, 0, mask);
			}

			double u = FastMath.cos(angle);
			double v = FastMath.sin(angle);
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
			double dx = x[b] - x[a];
			double dy = y[b] - y[a];
			double d = FastMath.hypot(dx, dy);
			double nx = -dy / d;
			double ny = dx / d;
			int ia = 0;
			int ib = 0;

			for (HalfEdge h = head; h != null; h = h.link) {
				Vertex p = h.start;
				Vertex q = h.next.start;

				/*
				 * Midpoint of the interval in the monotonic transverse parameter, not an
				 * angular midpoint.
				 */
				double s0 = projection(p.x - x[a], p.y - y[a], nx, ny);
				double s1 = projection(q.x - x[a], q.y - y[a], nx, ny);
				h.order = 0.5 * s0 + 0.5 * s1;

				if (h.site == a) {
					as[ia++] = h;
				} else {
					bs[ib++] = h;
				}
			}

			Arrays.sort(as, EDGE_ORDER);
			Arrays.sort(bs, EDGE_ORDER);

			for (int k = 0; k < na; k++) {
				pair(as[k], bs[k]);
			}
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
					line = new Hyperbola(h.site, h.other).flatten(p, q, forceInterior);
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

			Hyperbola(int i, int j) {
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
				double b2;

				if (Math.abs(d - Math.abs(dw)) <= 16 * Math.ulp(Math.max(d, Math.abs(dw)))) {
					b2 = 0.25 * discriminant(i, j).doubleValue();
				} else {
					b2 = (C - absA) * (C + absA);
				}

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

		Constraint(int id, double a, double b, double c, double den) {
			this.id = id;
			this.a = a;
			this.b = b;
			this.c = c;
			this.den = den;
		}

		double numerator(double cos, double sin) {
			return Math.fma(b, cos, Math.fma(c, sin, a));
		}
	}

	/**
	 * Piecewise-constant owner function over [0, 2pi].
	 */
	private static final class Buffer {
		Constraint[] owner;
		double[] start;
		int size;

		Buffer(int capacity) {
			owner = new Constraint[capacity];
			start = new double[capacity];
		}

		void clear() {
			/*
			 * The arrays are reused by the worker. References are overwritten on subsequent
			 * insertions.
			 */
			size = 0;
		}

		void add(Constraint constraint, double angle) {
			if (size == owner.length) {
				int capacity = size << 1;
				owner = Arrays.copyOf(owner, capacity);
				start = Arrays.copyOf(start, capacity);
			}

			owner[size] = constraint;
			start[size] = angle;
			size++;
		}

		void emit(Constraint constraint, double lo, double hi) {
			if (!(hi - lo > ANG_EPS)) {
				return;
			}

			if (size > 0 && owner[size - 1] == constraint) {
				return;
			}

			add(constraint, size == 0 ? 0 : lo);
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
		Vertex start;
		HalfEdge next;
		HalfEdge twin;

		/*
		 * Temporary linked-list and sorting fields used during stitching.
		 */
		HalfEdge link;
		double order;
		Coordinate[] line;
		boolean reverse;

		HalfEdge(int site, int other, Vertex start) {
			this.site = site;
			this.other = other;
			this.start = start;
		}
	}

	private static final Comparator<HalfEdge> EDGE_ORDER = Comparator.comparingDouble(h -> h.order);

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

	private static double radialDistance(Constraint c, double cos, double sin) {
		double numerator = c.numerator(cos, sin);

		return numerator > 0 ? c.den / numerator : Double.POSITIVE_INFINITY;
	}

	private static double conservativeRadius(double r) {
		if (!Double.isFinite(r)) {
			return Double.POSITIVE_INFINITY;
		}

		return Math.nextUp(r * (1 + 1e-12));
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

	/**
	 * Used only for atan2 +/- acos results, which already lie within [-2pi, 2pi].
	 */
	private static double positiveAngle(double angle) {
		if (angle < 0) {
			angle += TWO_PI;
		}

		if (angle >= TWO_PI) {
			angle -= TWO_PI;
		}

		return angle;
	}

	private static double clamp(double v, double lo, double hi) {
		return Math.max(lo, Math.min(hi, v));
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