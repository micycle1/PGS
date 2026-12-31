package micycle.pgs.commons;

import java.util.Arrays;
import java.util.Collection;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.Polygon;

/**
 * Approximate area-optimal polygonization using a proximity-based constructive
 * heuristic followed optionally by triangle-swap local search.
 *
 * Based on Natanael Ramos, Raí C. de Jesus, Pedro J. de Rezende, Cid C. de
 * Souza, and Fábio L. Usberti: "Triangle-Based Heuristics for Area Optimal
 * Polygonizations".
 *
 * @author Michael Carleton
 */
public final class AreaOptimalPolygonizer {

	public enum AreaObjective {
		MAXIMIZE, MINIMIZE
	}

	private AreaOptimalPolygonizer() {
	}

	private static final Comparator<Vertex> BY_X = (a, b) -> {
		int c = Double.compare(a.p.x, b.p.x);
		return c != 0 ? c : Double.compare(a.p.y, b.p.y);
	};

	private static final Comparator<Vertex> BY_Y = (a, b) -> {
		int c = Double.compare(a.p.y, b.p.y);
		return c != 0 ? c : Double.compare(a.p.x, b.p.x);
	};

	private static final Comparator<Vertex> BY_DISTANCE = (a, b) -> {
		int c = Double.compare(a.distance2, b.distance2);
		return c != 0 ? c : BY_X.compare(a, b);
	};

	/**
	 * Polygonizes the supplied points, applying triangle-swap local search.
	 */
	public static Polygon polygonize(Collection<Coordinate> inputPoints, AreaObjective objective) {
		return polygonize(inputPoints, null, objective, true, new GeometryFactory());
	}

	/**
	 * Constructs an approximate area-optimal simple polygon visiting every distinct
	 * input point.
	 */
	public static Polygon polygonize(Collection<Coordinate> inputPoints, Coordinate pivot, AreaObjective objective, boolean postOptimize, GeometryFactory gf) {
		Objects.requireNonNull(inputPoints, "inputPoints");
		Objects.requireNonNull(objective, "objective");
		Objects.requireNonNull(gf, "gf");

		final boolean maximize = objective == AreaObjective.MAXIMIZE;
		final Vertex[] vertices = prepareVertices(inputPoints, pivot);
		final int n = vertices.length;

		/*
		 * vertices[0..m) is the current polygon. vertices[m..n) is the remaining
		 * distance-sorted input.
		 *
		 * Consequently, neither a used-point set nor a second ring collection is
		 * required.
		 */
		final int initialSize = initializeRing(vertices);

		/*
		 * The spatial hierarchy has a fixed topology. Only bounding boxes change when
		 * edges are replaced.
		 */
		final boolean optimize = postOptimize && n >= 4;
		final boolean needsConstruction = initialSize < n;

		final Node root = needsConstruction || optimize ? Node.build(vertices) : null;

		if (needsConstruction) {
			for (int i = 0; i < initialSize; i++) {
				vertices[i].leaf.setEnd(vertices[i + 1 == initialSize ? 0 : i + 1].p);
			}

			construct(vertices, initialSize, maximize, root);
		}

		final Coordinate[] ring = new Coordinate[n + 1];
		for (int i = 0; i < n; i++) {
			ring[i] = vertices[i].p;
		}
		ring[n] = ring[0];
		ensureCCW(ring);

		if (optimize) {
			root.convertToPointIndex();
			new LocalSearch(ring, root, maximize).improve();
			ensureCCW(ring);
		}

		final Polygon polygon = gf.createPolygon(gf.createLinearRing(ring));
		if (!polygon.isValid() || polygon.getArea() == 0.0) {
			throw new IllegalStateException("Constructed polygon is invalid/degenerate. " + "Try a different pivot.");
		}
		return polygon;
	}

	private static final class Vertex {

		final Coordinate p;
		final double distance2;
		Node leaf;

		/*
		 * Temporary partition marker used only during hierarchy construction.
		 */
		boolean left;

		Vertex(Coordinate c, Coordinate pivot) {
			p = new Coordinate(c);

			final double dx = c.x - pivot.x;
			final double dy = c.y - pivot.y;

			distance2 = dx * dx + dy * dy;
		}
	}

	private static Vertex[] prepareVertices(Collection<Coordinate> input, Coordinate pivot) {
		final int size = input.size();
		final HashSet<Coordinate> seen = new HashSet<>(hashCapacity(size));
		final Vertex[] vertices = new Vertex[size];

		Coordinate origin = pivot;
		int count = 0;

		for (Coordinate c : input) {
			if (c == null || !seen.add(c)) {
				continue;
			}

			if (origin == null) {
				origin = c;
			}

			vertices[count++] = new Vertex(c, origin);
		}

		if (count < 3) {
			throw new IllegalArgumentException("Need at least 3 distinct points.");
		}

		final Vertex[] result = count == size ? vertices : Arrays.copyOf(vertices, count);

		Arrays.sort(result, BY_DISTANCE);

		return result;
	}

	private static int hashCapacity(int n) {
		return (int) Math.min(1L << 30, Math.max(16L, (4L * n) / 3L + 1L));
	}

	/**
	 * Orders the initial collinear prefix in place and includes the first
	 * non-collinear point.
	 */
	private static int initializeRing(Vertex[] v) {
		final Coordinate a = v[0].p;
		final Coordinate b = v[1].p;

		int i = 2;
		while (i < v.length && Orientation.index(a, b, v[i].p) == 0) {
			i++;
		}

		if (i == v.length) {
			throw new IllegalArgumentException("All points appear collinear; " + "no simple polygonization exists.");
		}

		final double dx = Math.abs(b.x - a.x);
		final double dy = Math.abs(b.y - a.y);
		Arrays.sort(v, 0, i, dx >= dy ? BY_X : BY_Y);

		return i + 1;
	}

	private static void construct(Vertex[] vertices, int initialSize, boolean maximize, Node root) {
		final int n = vertices.length;
		final Visibility visibility = new Visibility(root);

		/*
		 * Double-ended contiguous ring.
		 *
		 * ring[lo..hi) contains the polygon.
		 * ring[hi] duplicates ring[lo].
		 *
		 * Reserve sufficient space on either side for every remaining insertion.
		 */
		int lo = n - initialSize;
		int hi = n;

		final int capacity = n + lo + 1;

		final Vertex[] ring = new Vertex[capacity];
		final double[] xy = new double[capacity << 1];

		System.arraycopy(vertices, 0, ring, lo, initialSize);
		ring[hi] = ring[lo];

		for (int i = lo; i <= hi; i++) {
			final Coordinate c = ring[i].p;
			final int j = i << 1;

			xy[j] = c.x;
			xy[j + 1] = c.y;
		}

		for (int m = initialSize; m < n; m++) {
			final Vertex point = vertices[m];
			final Coordinate p = point.p;

			final double px = p.x;
			final double py = p.y;

			visibility.begin(p);

			int bestEdge = -1;
			double bestScore = maximize ? 0.0 : Double.POSITIVE_INFINITY;

			/*
			 * Only the immediately preceding right endpoint can be reused.
			 * No per-vertex visibility state is necessary.
			 */
			int knownVisible = -1;

			double ax = xy[lo << 1] - px;
			double ay = xy[(lo << 1) + 1] - py;

			for (int i = lo; i < hi; i++) {
				final int j = (i + 1) << 1;

				final double bx = xy[j] - px;
				final double by = xy[j + 1] - py;

				final double score = Math.abs(ax * by - ay * bx);

				ax = bx;
				ay = by;

				if (score == 0.0) {
					continue;
				}

				/*
				 * Preserve strict improvement and original edge ordering.
				 */
				if (bestEdge >= 0 && (maximize ? score <= bestScore : score >= bestScore)) {
					continue;
				}

				/*
				 * Test the RIGHT endpoint first.
				 *
				 * An obstructed right endpoint invalidates both:
				 *
				 *     i     -> i + 1
				 *     i + 1 -> i + 2
				 *
				 * Skip the second edge entirely, including its score calculation.
				 */
				if (!visibility.visible(ring[i + 1].p)) {
					if (++i < hi) {
						ax = xy[j + 2] - px;
						ay = xy[j + 3] - py;
					}
					continue;
				}

				/*
				 * The current right endpoint is now known to be visible,
				 * regardless of the visibility of the left endpoint.
				 */
				final boolean leftVisible = knownVisible == i || visibility.visible(ring[i].p);

				knownVisible = i + 1;

				if (leftVisible) {
					bestScore = score;
					bestEdge = i;
				}
			}

			if (bestEdge < 0) {
				throw new IllegalStateException("No valid insertion edge found for point " + p);
			}

			int insertion = bestEdge + 1;

			/*
			 * No subsequent construction query needs the final edge update.
			 * Local search rebuilds all leaf bounds from their point coordinates.
			 */
			if (m + 1 < n) {
				ring[bestEdge].leaf.setEnd(p);
				point.leaf.setEnd(ring[insertion].p);
			}

			final int prefix = insertion - lo;
			final int suffix = hi - insertion + 1;

			/*
			 * Move the shorter side of the ring.
			 *
			 * Both operations preserve the logical starting vertex and the exact
			 * candidate iteration order.
			 */
			if (prefix < suffix) {
				System.arraycopy(ring, lo, ring, lo - 1, prefix);
				System.arraycopy(xy, lo << 1, xy, (lo - 1) << 1, prefix << 1);

				lo--;
				insertion--;
			} else {
				System.arraycopy(ring, insertion, ring, insertion + 1, suffix);
				System.arraycopy(xy, insertion << 1, xy, (insertion + 1) << 1, suffix << 1);

				hi++;
			}

			ring[insertion] = point;

			final int offset = insertion << 1;
			xy[offset] = px;
			xy[offset + 1] = py;
		}

		System.arraycopy(ring, lo, vertices, 0, n);
	}

	/**
	 * Balanced spatial hierarchy.
	 *
	 * Each leaf corresponds permanently to one input point. During construction it
	 * indexes that point's outgoing polygon edge.
	 *
	 * Uninserted points have empty bounding boxes.
	 *
	 * During local search the hierarchy is converted into a point index.
	 */
	private static final class Node {

		final Node parent;
		Node left;
		Node right;
		Coordinate a;
		Coordinate b;
		double minX = Double.POSITIVE_INFINITY;
		double minY = Double.POSITIVE_INFINITY;
		double maxX = Double.NEGATIVE_INFINITY;
		double maxY = Double.NEGATIVE_INFINITY;
		double split;
		boolean splitX;
		
		static Node build(Vertex[] vertices) {
			final int n = vertices.length;

			final Vertex[] x = vertices.clone();
			final Vertex[] y = vertices.clone();
			final Vertex[] scratch = new Vertex[n];

			Arrays.sort(x, BY_X);
			Arrays.sort(y, BY_Y);

			return new Node(x, y, scratch, 0, n, null, true);
		}

		private Node(Vertex[] primary, Vertex[] secondary, Vertex[] scratch,
				int from, int to, Node parent, boolean splitX) {

			this.parent = parent;

			if (to - from == 1) {
				final Vertex vertex = primary[from];

				a = vertex.p;
				vertex.leaf = this;
				return;
			}

			this.splitX = splitX;

			final int mid = (from + to) >>> 1;
			final Coordinate median = primary[mid].p;

			split = splitX ? median.x : median.y;

			/*
			 * Identify the two halves of the primary sorted sequence.
			 *
			 * Rank-based partitioning preserves the exact median split even when
			 * numerous points share the same X or Y coordinate.
			 */
			for (int i = from; i < mid; i++) {
				primary[i].left = true;
			}

			for (int i = mid; i < to; i++) {
				primary[i].left = false;
			}

			/*
			 * Stable partition of the secondary sorted sequence.
			 *
			 * Both resulting subsequences retain their original sorted order.
			 */
			int l = from;
			int r = mid;

			for (int i = from; i < to; i++) {
				final Vertex vertex = secondary[i];

				if (vertex.left) {
					scratch[l++] = vertex;
				} else {
					scratch[r++] = vertex;
				}
			}

			/*
			 * Rotate the three buffers:
			 *
			 * scratch   -> next primary
			 * primary   -> next secondary
			 * secondary -> next scratch
			 *
			 * Child calls operate on disjoint ranges.
			 */
			left = new Node(scratch, primary, secondary, from, mid, this, !splitX);
			right = new Node(scratch, primary, secondary, mid, to, this, !splitX);
		}

		/**
		 * Updates a leaf and propagates changed bounding boxes upward.
		 */
		void setEnd(Coordinate endpoint) {
			b = endpoint;
			minX = Math.min(a.x, b.x);
			minY = Math.min(a.y, b.y);
			maxX = Math.max(a.x, b.x);
			maxY = Math.max(a.y, b.y);

			Node node = parent;
			while (node != null) {
				if (!node.refit()) {
					break;
				}
				node = node.parent;
			}
		}

		/**
		 * Returns false if the bounding box did not change.
		 */
		private boolean refit() {
			final Node l = left;
			final Node r = right;
			final double x0 = Math.min(l.minX, r.minX);
			final double y0 = Math.min(l.minY, r.minY);
			final double x1 = Math.max(l.maxX, r.maxX);
			final double y1 = Math.max(l.maxY, r.maxY);

			if (x0 == minX && y0 == minY && x1 == maxX && y1 == maxY) {
				return false;
			}

			minX = x0;
			minY = y0;
			maxX = x1;
			maxY = y1;
			return true;
		}

		/**
		 * Converts the edge hierarchy to a tighter point hierarchy.
		 */
		void convertToPointIndex() {
			if (a != null) {
				b = null;
				minX = maxX = a.x;
				minY = maxY = a.y;
				return;
			}

			left.convertToPointIndex();
			right.convertToPointIndex();
			refit();
		}
	}

	private static class QueryBounds {

		double minX;
		double minY;
		double maxX;
		double maxY;

		final boolean overlaps(Node node) {
			return minX <= node.maxX && maxX >= node.minX && minY <= node.maxY && maxY >= node.minY;
		}
	}

	private static final class Visibility extends QueryBounds {

		private final Node root;

		private Coordinate source;
		private Coordinate target;

		private Node lastBlocker;

		/*
		 * Orientation.index(lastBlocker.a, lastBlocker.b, source)
		 *
		 * Invariant until either the blocker or source changes.
		 */
		private int blockerSide;

		Visibility(Node root) {
			this.root = root;
		}

		void begin(Coordinate source) {
			this.source = source;
			lastBlocker = null;
		}

		boolean visible(Coordinate target) {
			this.target = target;

			final Coordinate source = this.source;

			minX = Math.min(source.x, target.x);
			minY = Math.min(source.y, target.y);
			maxX = Math.max(source.x, target.x);
			maxY = Math.max(source.y, target.y);

			final Node blocker = lastBlocker;

			/*
			 * Reuse the previous obstruction before descending the hierarchy.
			 */
			if (blocker != null && overlaps(blocker)) {
				final Coordinate a = blocker.a;
				final Coordinate b = blocker.b;

				if (a != target && b != target) {
					final int side = blockerSide;

					/*
					 * The source-side orientation is already known.
					 */
					if ((side == 0 || side != Orientation.index(a, b, target))
							&& straddles(source, target, a, b)) {
						return false;
					}
				}
			}

			return !blocked(root);
		}

		private boolean blocked(Node node) {
			if (!overlaps(node)) {
				return false;
			}

			final Coordinate a = node.a;

			if (a != null) {
				/*
				 * The cached blocker has already been tested by visible().
				 */
				if (node == lastBlocker || a == target) {
					return false;
				}

				final Coordinate b = node.b;

				if (b == target) {
					return false;
				}

				final Coordinate source = this.source;
				final Coordinate target = this.target;

				if (!straddles(source, target, a, b)) {
					return false;
				}

				final int side = Orientation.index(a, b, source);

				if (side != 0 && side == Orientation.index(a, b, target)) {
					return false;
				}

				lastBlocker = node;
				blockerSide = side;

				return true;
			}

			/*
			 * Visit the source-side subtree first.
			 */
			final boolean leftFirst = node.splitX
					? source.x <= node.split
					: source.y <= node.split;

			if (leftFirst) {
				return blocked(node.left) || blocked(node.right);
			}

			return blocked(node.right) || blocked(node.left);
		}
	}

	/**
	 * Returns whether c and d are on opposite sides of the supporting line
	 * through a and b, or either is collinear with it.
	 *
	 * This is one half of the robust segment-intersection predicate.
	 */
	private static boolean straddles(Coordinate a, Coordinate b, Coordinate c, Coordinate d) {
		final int side = Orientation.index(a, b, c);

		return side == 0 || side != Orientation.index(a, b, d);
	}

	private static final class LocalSearch {

		private final Coordinate[] ring;
		private final int n;
		private final boolean maximize;
		/*
		 * Signed twice-area:
		 *
		 * positive = convex negative = reflex zero = degenerate
		 */
		private final double[] area;
		/*
		 * 0 = unknown 1 = empty -1 = occupied
		 */
		private final byte[] emptiness;
		private final TriangleQuery query;

		LocalSearch(Coordinate[] ring, Node root, boolean maximize) {
			this.ring = ring;
			this.n = ring.length - 1;
			this.maximize = maximize;
			area = new double[n];
			emptiness = new byte[n];
			query = new TriangleQuery(root);

			for (int i = 0; i < n; i++) {
				refresh(i);
			}
		}

		void improve() {
			int j = 0;
			while (j < n) {
				final double center = area[j];
				if (!(center < 0.0)) {
					j++;
					continue;
				}

				final int left = previous(j);
				final int right = next(j);
				final double leftArea = area[left];
				final double rightArea = area[right];

				if (!(leftArea > 0.0 && rightArea > 0.0)) {
					j++;
					continue;
				}

				final double inserted = -center;

				/*
				 * Perform inexpensive objective comparisons before triggering spatial queries.
				 */
				final boolean leftEligible = maximize ? leftArea < inserted : leftArea > inserted;
				final boolean rightEligible = maximize ? rightArea < inserted : rightArea > inserted;

				if (!leftEligible && !rightEligible) {
					j++;
					continue;
				}
				if (!empty(j)) {
					j++;
					continue;
				}

				/*
				 * Preserve the original preferred-swap order, including left-side tie-breaking.
				 */
				final boolean preferLeft = leftEligible && (!rightEligible || (maximize ? leftArea <= rightArea : leftArea >= rightArea));
				int selected = preferLeft ? left : right;

				/*
				 * Only test the less desirable triangle if necessary.
				 */
				if (!empty(selected)) {
					if (!leftEligible || !rightEligible) {
						j++;
						continue;
					}
					selected = preferLeft ? right : left;
					if (!empty(selected)) {
						j++;
						continue;
					}
				}

				final int i = selected == left ? left : j;
				final int k = next(i);

				/*
				 * Both triangles are empty, including their boundaries, and lie on opposite
				 * sides of the shared edge.
				 *
				 * Their two new diagonals therefore cannot intersect unchanged polygon edges or
				 * one another.
				 */
				final Coordinate temp = ring[i];
				ring[i] = ring[k];
				ring[k] = temp;

				/*
				 * Only four consecutive vertex triangles changed.
				 */
				refresh(previous(i));
				refresh(i);
				refresh(k);
				refresh(next(k));

				/*
				 * A swap at i and i+1 can affect candidate centers i-2 through i+3, inclusive.
				 *
				 * Restart at the earliest affected center, preserving the original
				 * first-improvement search order.
				 */
				j = i < 2 || i + 3 >= n ? 0 : i - 2;
			}

			ring[n] = ring[0];
		}

		private void refresh(int i) {
			final Coordinate a = ring[previous(i)];
			final Coordinate b = ring[i];
			final Coordinate c = ring[next(i)];

			final double magnitude = triangleArea2(a, b, c);
			if (magnitude == 0.0) {
				area[i] = 0.0;
			} else {
				area[i] = magnitude * Orientation.index(a, b, c);
			}
			emptiness[i] = 0;
		}

		private boolean empty(int i) {
			final byte cached = emptiness[i];
			if (cached != 0) {
				return cached > 0;
			}

			final boolean result = query.empty(ring[previous(i)], ring[i], ring[next(i)], area[i] > 0.0 ? 1 : -1);
			emptiness[i] = (byte) (result ? 1 : -1);
			return result;
		}

		private int previous(int i) {
			return i == 0 ? n - 1 : i - 1;
		}

		private int next(int i) {
			return i + 1 == n ? 0 : i + 1;
		}
	}

	private static final class TriangleQuery extends QueryBounds {

		private final Node root;
		private Coordinate a;
		private Coordinate b;
		private Coordinate c;
		private int outside;

		TriangleQuery(Node root) {
			this.root = root;
		}

		/**
		 * Tests whether the triangle contains any other input point, including points
		 * on its boundary.
		 */
		boolean empty(Coordinate a, Coordinate b, Coordinate c, int orientation) {
			this.a = a;
			this.b = b;
			this.c = c;
			outside = -orientation;

			minX = Math.min(a.x, Math.min(b.x, c.x));
			minY = Math.min(a.y, Math.min(b.y, c.y));
			maxX = Math.max(a.x, Math.max(b.x, c.x));
			maxY = Math.max(a.y, Math.max(b.y, c.y));

			return !containsPoint(root);
		}

		private boolean containsPoint(Node node) {
			if (!overlaps(node)) {
				return false;
			}
			if (node.a == null) {
				return containsPoint(node.left) || containsPoint(node.right);
			}

			final Coordinate p = node.a;
			if (p == a || p == b || p == c) {
				return false;
			}

			/*
			 * The triangle orientation is known.
			 *
			 * Reject on the first edge for which the point lies strictly outside. Collinear
			 * points remain included.
			 */
			return Orientation.index(a, b, p) != outside && Orientation.index(b, c, p) != outside && Orientation.index(c, a, p) != outside;
		}
	}

	private static double triangleArea2(Coordinate a, Coordinate b, Coordinate c) {
		return Math.abs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x));
	}

	private static void ensureCCW(Coordinate[] ring) {
		if (Orientation.isCCW(ring)) {
			return;
		}

		final int n = ring.length - 1;
		for (int i = 0, j = n - 1; i < j; i++, j--) {
			final Coordinate temp = ring[i];
			ring[i] = ring[j];
			ring[j] = temp;
		}
		ring[n] = ring[0];
	}
}
