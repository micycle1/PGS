package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.Collection;
import java.util.List;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;

/**
 * Space colonisation venation using batch nearest-visible-node searches.
 */
public class Venation {

	public record Vein(LineString line, int tips) {
	}

	private static final double MIN_PROGRESS = 0.1;

	/** Maximum number of elements in a BVH leaf. */
	private static final int LEAF_SIZE = 8;

	private static final int CLEAR = 0;
	private static final int TOUCH = 1;
	private static final int CROSS = 2;

	private final GeometryFactory factory;
	private final PreparedGeometry interior;
	private final IndexedPointInAreaLocator locator;
	private final BVH<Edge> boundary;

	private final double stepSize;
	private final double killDistance;
	private final double minProgress;

	public Venation(Geometry shape, double stepSize, double killDistance) {
		if (!(stepSize > 0 && killDistance >= stepSize)) {
			throw new IllegalArgumentException(
					"Step size must be greater than 0, and no larger than the kill distance.");
		}

		this.stepSize = stepSize;
		this.killDistance = killDistance;
		this.minProgress = stepSize * MIN_PROGRESS;
		this.factory = shape.getFactory();

		// Buffer in floating precision: under a fixed precision model, a buffer this
		// small can lose holes, or collapse entirely.
		final Geometry area = new GeometryFactory().createGeometry(shape).buffer(stepSize * 1e-3);

		interior = PreparedGeometryFactory.prepare(area);
		locator = new IndexedPointInAreaLocator(area);

		// Build the boundary acceleration structure once.
		final Geometry rings = area.getBoundary();
		final List<Edge> edges = new ArrayList<>(rings.getNumPoints());

		for (int i = 0; i < rings.getNumGeometries(); i++) {
			final Coordinate[] c = rings.getGeometryN(i).getCoordinates();

			for (int j = 1; j < c.length; j++) {
				if (!c[j - 1].equals2D(c[j])) {
					edges.add(new Edge(c[j - 1], c[j]));
				}
			}
		}

		boundary = new BVH<>(edges.toArray(Edge[]::new), 0, edges.size());
	}

	public List<Vein> grow(Collection<Coordinate> attractorPoints, Collection<Coordinate> roots) {
		if (roots.isEmpty() || attractorPoints.isEmpty()) {
			return new ArrayList<>();
		}

		final Attractor[] attractors = new Attractor[attractorPoints.size()];
		int remaining = 0;

		// Outside attractors can never be visible.
		for (Coordinate p : attractorPoints) {
			if (locator.locate(p) != Location.EXTERIOR) {
				attractors[remaining++] = new Attractor(p);
			}
		}

		if (remaining == 0) {
			return new ArrayList<>();
		}

		final ArrayList<Node> nodes = new ArrayList<>(remaining);

		// Reused throughout growth.
		final Node[] frontier = new Node[Math.max(remaining, roots.size())];
		final BitSet pulled = new BitSet();
		final Search search = new Search();

		int frontierSize = 0;

		for (Coordinate root : roots) {
			final Node node = new Node(nodes.size(), root, null);
			nodes.add(node);
			frontier[frontierSize++] = node;
		}

		while (frontierSize > 0 && remaining > 0) {

			// Only newly created nodes can improve an attractor's
			// previously established nearest visible node.
			final BVH<Node> tree = new BVH<>(frontier, 0, frontierSize);

			int survivors = 0;

			for (int i = 0; i < remaining; i++) {
				final Attractor a = attractors[i];

				// The sprout that this attractor pulled may have reached it already.
				if (a.distance > killDistance && tree.distanceSquared(a.p) <= a.limit2) {
					search.visit(tree, a);
				}

				if (a.distance <= killDistance) {
					continue;
				}

				// Stable in-place compaction.
				attractors[survivors++] = a;

				final Node node = a.node;

				if (node == null) {
					continue;
				}

				// Intrusive linked list. No map, boxing or list allocation.
				a.next = null;

				if (node.head == null) {
					pulled.set(node.id);
					node.head = a;
				} else {
					node.tail.next = a;
				}

				node.tail = a;
			}

			remaining = survivors;

			if (pulled.isEmpty()) {
				break;
			}

			// Ascending ids, so that growth order is deterministic.
			frontierSize = 0;

			for (int id = pulled.nextSetBit(0); id >= 0; id = pulled.nextSetBit(id + 1)) {
				final Node parent = nodes.get(id);
				final Node child = sprout(parent, nodes.size());

				nodes.add(child);
				frontier[frontierSize++] = child;

				parent.head = null;
				parent.tail = null;
			}

			pulled.clear();
		}

		return extractVeins(nodes);
	}

	/*
	 * Growth
	 */

	private Node sprout(Node node, int id) {
		final Coordinate p = node.p;

		double dx = 0;
		double dy = 0;

		Attractor closest = node.head;

		for (Attractor a = node.head; a != null; a = a.next) {
			dx += (a.p.x - p.x) / a.distance;
			dy += (a.p.y - p.y) / a.distance;

			if (a.distance < closest.distance) {
				closest = a;
			}
		}

		final double length = Math.hypot(dx, dy);

		if (length > 1e-9) {
			final Coordinate candidate = new Coordinate(
					p.x + stepSize * dx / length,
					p.y + stepSize * dy / length);

			for (Attractor a = node.head; a != null; a = a.next) {
				final double d = candidate.distance(a.p);

				if (d >= a.distance - minProgress || !visible(candidate, a.p, a)) {
					continue;
				}

				if (!visible(p, candidate, null)) {
					// The candidate itself is invalid, regardless
					// of any other attractor's progress.
					break;
				}

				final Node child = new Node(id, candidate, node);

				// Already proven closer and visible, so the next
				// search needn't establish this again.
				a.accept(child, d);

				return child;
			}
		}

		// Guaranteed-progress fallback.
		final double t = stepSize / closest.distance;

		final Coordinate fallback = new Coordinate(
				p.x + t * (closest.p.x - p.x),
				p.y + t * (closest.p.y - p.y));

		return new Node(id, fallback, node);
	}

	/*
	 * Nearest visible node search
	 */

	private final class Search {

		// Scratch space, reused across every search.
		private final Node[] candidates = new Node[LEAF_SIZE];
		private final double[] distances = new double[LEAF_SIZE];

		private final Coordinate corner = new Coordinate();

		void visit(BVH<Node> tree, Attractor a) {
			if (tree.left == null) {
				visitLeaf(tree, a);
				return;
			}

			// A previously encountered obstruction may hide an
			// entire subtree, avoiding individual visibility tests.
			if (a.blocker != null && tree.to - tree.from >= 24 && hidden(tree, a)) {
				return;
			}

			BVH<Node> near = tree.left;
			BVH<Node> far = tree.right;

			double dNear = near.distanceSquared(a.p);
			double dFar = far.distanceSquared(a.p);

			if (dNear > dFar) {
				final BVH<Node> temp = near;
				near = far;
				far = temp;

				final double d = dNear;
				dNear = dFar;
				dFar = d;
			}

			// Visit the nearer subtree first to tighten the search radius.
			if (dNear <= a.limit2) {
				visit(near, a);
			}

			if (a.distance > killDistance && dFar <= a.limit2) {
				visit(far, a);
			}
		}

		private void visitLeaf(BVH<Node> tree, Attractor a) {
			int count = 0;

			final double x = a.p.x;
			final double y = a.p.y;

			// Sort small leaves by distance before performing the
			// considerably more expensive visibility tests.
			for (int i = tree.from; i < tree.to; i++) {
				final Node node = tree.items[i];

				final double dx = node.p.x - x;
				final double dy = node.p.y - y;
				final double d2 = dx * dx + dy * dy;

				if (d2 > a.limit2) {
					continue;
				}

				final double d = Math.sqrt(d2);

				if (!better(node, d, a.node, a.distance)) {
					continue;
				}

				int j = count++;

				while (j > 0 && better(node, d, candidates[j - 1], distances[j - 1])) {
					candidates[j] = candidates[j - 1];
					distances[j] = distances[j - 1];
					j--;
				}

				candidates[j] = node;
				distances[j] = d;
			}

			for (int i = 0; i < count; i++) {
				final Node node = candidates[i];

				if (visible(node.p, a.p, a)) {
					a.accept(node, distances[i]);
					return;
				}
			}
		}

		private boolean better(Node candidate, double d, Node current, double best) {
			// Restore original insertion-order tie breaking, even
			// though the BVH changes traversal order.
			return d < best || (d == best && current != null && candidate.id < current.id);
		}

		private boolean hidden(BVH<Node> tree, Attractor a) {
			// The shadow cast by a single segment from a fixed
			// viewpoint is convex. If all four corners are strictly
			// obscured by that segment, the whole box is obscured.
			for (int i = 0; i < 4; i++) {
				corner.x = (i & 1) == 0 ? tree.minX : tree.maxX;
				corner.y = (i & 2) == 0 ? tree.minY : tree.maxY;

				if (intersection(a.p, corner, a.blocker) != CROSS) {
					return false;
				}
			}

			return true;
		}
	}

	/*
	 * Visibility
	 */

	/**
	 * At least one endpoint is known to be covered by the polygon.
	 * Consequently, no boundary contact implies visibility, and a proper
	 * boundary crossing implies occlusion.
	 */
	private boolean visible(Coordinate p, Coordinate q, Attractor attractor) {
		// Temporal coherence: neighbouring queries frequently encounter
		// exactly the same obstruction.
		if (attractor != null && attractor.blocker != null
				&& intersection(p, q, attractor.blocker) == CROSS) {
			return false;
		}

		final int result = intersectBoundary(boundary, p, q, attractor);

		if (result == CLEAR) {
			return true;
		}

		if (result == CROSS) {
			return false;
		}

		// Vertex touches, tangencies and collinear overlaps require
		// the full topological predicate.
		return interior.covers(factory.createLineString(new Coordinate[] { p, q }));
	}

	private static int intersectBoundary(BVH<Edge> tree, Coordinate p, Coordinate q, Attractor attractor) {
		// Segment envelope vs BVH bounds, without allocating an Envelope.
		if ((p.x < tree.minX && q.x < tree.minX)
				|| (p.x > tree.maxX && q.x > tree.maxX)
				|| (p.y < tree.minY && q.y < tree.minY)
				|| (p.y > tree.maxY && q.y > tree.maxY)) {
			return CLEAR;
		}

		if (tree.left != null) {
			final int result = intersectBoundary(tree.left, p, q, attractor);

			if (result != CLEAR) {
				return result;
			}

			return intersectBoundary(tree.right, p, q, attractor);
		}

		for (int i = tree.from; i < tree.to; i++) {
			final Edge edge = tree.items[i];
			final int result = intersection(p, q, edge);

			if (result != CLEAR) {
				if (result == CROSS && attractor != null) {
					attractor.blocker = edge;
				}

				return result;
			}
		}

		return CLEAR;
	}

	private static int intersection(Coordinate p, Coordinate q, Edge edge) {
		final Coordinate a = edge.a;
		final Coordinate b = edge.b;

		if (!Envelope.intersects(p, q, a, b)) {
			return CLEAR;
		}

		// Robust JTS orientation predicates, but without constructing
		// intersection coordinates or geometry objects.
		final int s = Orientation.index(p, q, a) * Orientation.index(p, q, b);

		if (s > 0) {
			return CLEAR;
		}

		final int t = Orientation.index(a, b, p) * Orientation.index(a, b, q);

		if (t > 0) {
			return CLEAR;
		}

		return s == 0 || t == 0 ? TOUCH : CROSS;
	}

	/*
	 * Vein extraction
	 */

	private List<Vein> extractVeins(ArrayList<Node> nodes) {
		final int n = nodes.size();

		// Children always follow their parents.
		for (int i = n - 1; i >= 0; i--) {
			final Node node = nodes.get(i);

			if (node.tips == 0) {
				node.tips = 1;
			}

			if (node.parent != null) {
				node.parent.tips += node.tips;
			}
		}

		final List<Vein> veins = new ArrayList<>();

		for (int i = 0; i < n; i++) {
			final Node first = nodes.get(i);
			final Node parent = first.parent;

			if (parent == null || (parent.parent != null && parent.children == 1)) {
				continue;
			}

			int length = 2;

			for (Node node = first; node.children == 1; node = node.child) {
				length++;
			}

			final Coordinate[] line = new Coordinate[length];
			line[0] = parent.p;

			Node node = first;

			for (int j = 1; j < length; j++) {
				line[j] = node.p;
				node = node.child;
			}

			veins.add(new Vein(factory.createLineString(line), first.tips));
		}

		return veins;
	}

	/*
	 * Data structures
	 */

	private static final class Attractor {

		final Coordinate p;

		Node node;

		double distance = Double.POSITIVE_INFINITY;
		double limit2 = Double.POSITIVE_INFINITY;

		Attractor next;
		Edge blocker;

		Attractor(Coordinate p) {
			this.p = p;
		}

		/** Assigns a visible node that is nearer than the current one. */
		void accept(Node node, double distance) {
			this.node = node;
			this.distance = distance;

			// Conservative squared bound, preserving rounded
			// distance ties during spatial pruning.
			final double upper = Math.nextUp(distance);
			limit2 = upper * upper;

			blocker = null;
		}
	}

	private static final class Node implements Spatial {

		final int id;
		final Coordinate p;
		final Node parent;

		Attractor head;
		Attractor tail;

		Node child;
		int children;
		int tips;

		Node(int id, Coordinate p, Node parent) {
			this.id = id;
			this.p = p;
			this.parent = parent;

			if (parent != null) {
				parent.children++;
				parent.child = this;
			}
		}

		@Override
		public Coordinate a() {
			return p;
		}

		@Override
		public Coordinate b() {
			return p;
		}
	}

	private interface Spatial {

		Coordinate a();

		Coordinate b();
	}

	private record Edge(Coordinate a, Coordinate b) implements Spatial {
	}

	/*
	 * Bounding volume hierarchy.
	 *
	 * Used for both the static polygon edges and the dynamic generation
	 * of newly created vein nodes.
	 */
	private static final class BVH<T extends Spatial> {

		final T[] items;

		final int from;
		final int to;

		final BVH<T> left;
		final BVH<T> right;

		final double minX;
		final double minY;
		final double maxX;
		final double maxY;

		BVH(T[] items, int from, int to) {
			this.items = items;
			this.from = from;
			this.to = to;

			double x0 = Double.POSITIVE_INFINITY;
			double y0 = Double.POSITIVE_INFINITY;
			double x1 = Double.NEGATIVE_INFINITY;
			double y1 = Double.NEGATIVE_INFINITY;

			for (int i = from; i < to; i++) {
				final T item = items[i];

				final Coordinate a = item.a();
				final Coordinate b = item.b();

				x0 = Math.min(x0, Math.min(a.x, b.x));
				y0 = Math.min(y0, Math.min(a.y, b.y));
				x1 = Math.max(x1, Math.max(a.x, b.x));
				y1 = Math.max(y1, Math.max(a.y, b.y));
			}

			minX = x0;
			minY = y0;
			maxX = x1;
			maxY = y1;

			final int size = to - from;

			if (size <= LEAF_SIZE) {
				left = null;
				right = null;
				return;
			}

			// Spatial midpoint split along the longest axis.
			final boolean splitX = x1 - x0 >= y1 - y0;
			final double pivot = splitX ? x0 + x1 : y0 + y1;

			int mid = from;

			for (int i = from; i < to; i++) {
				final T item = items[i];

				final Coordinate a = item.a();
				final Coordinate b = item.b();

				final double centre = splitX ? a.x + b.x : a.y + b.y;

				if (centre < pivot) {
					items[i] = items[mid];
					items[mid++] = item;
				}
			}

			// Prevent pathological recursion for clustered or coincident
			// elements. Bounds are recomputed independently in each child.
			if (Math.min(mid - from, to - mid) <= size / 8) {
				mid = from + size / 2;
			}

			left = new BVH<>(items, from, mid);
			right = new BVH<>(items, mid, to);
		}

		double distanceSquared(Coordinate p) {
			final double dx = p.x < minX ? minX - p.x : p.x > maxX ? p.x - maxX : 0;
			final double dy = p.y < minY ? minY - p.y : p.y > maxY ? p.y - maxY : 0;

			return dx * dx + dy * dy;
		}
	}
}