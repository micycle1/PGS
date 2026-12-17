package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.function.DoublePredicate;

import org.locationtech.jts.algorithm.Centroid;
import org.locationtech.jts.algorithm.Distance;
import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.MultiLineString;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.triangulate.polygon.PolygonTriangulator;

import net.jafama.FastMath;

/**
 * Generates generalized two-dimensional meander-patterns following the
 * vertex-insertion and spiral-tree construction described in:
 *
 * <p>
 * Zarrinmehr, Akleman et al. (2017), "Kerfing with Generalized 2D
 * Meander-Patterns", CAAD Futures, pp. 276-293.
 *
 * <p>
 * Each polygonal face is subdivided into quadrilaterals by inserting
 * edge-midpoints and a face-centre. Two interlocking spiral branches are then
 * generated simultaneously in each quadrilateral.
 *
 * <p>
 * The two branches originate at diagonally opposing vertices:
 *
 * <ul>
 * <li>an original polygon vertex;</li>
 * <li>the inserted face vertex.</li>
 * </ul>
 *
 * <p>
 * No branches originate at edge-midpoints. This corresponds to the pruning
 * operation described in Section 5 of the paper.
 *
 * <p>
 * Each branch consists of segments parallel to successive sides of its
 * quadrilateral. Opposite supporting lines are advanced alternately, producing
 * interleaved spiral arms.
 *
 * <p>
 * Spacing is the perpendicular pitch between successive parallel arms. It is
 * not the physical width of a cut.
 *
 * <p>
 * Each output branch carries its root type as an {@link Integer}
 * {@link LineString#getUserData() user data}: {@link #ROOT_VERTEX} (0) or
 * {@link #ROOT_CENTRE} (1).
 *
 * <p>
 * Faces whose centroid subdivision produces non-convex quadrilaterals are
 * triangulated before processing. This changes their local topology, but avoids
 * generating inverted cells.
 *
 * @author micycle
 */
public final class MeanderKerf {

	/**
	 * {@link LineString#getUserData() User data} of a branch rooted at an original
	 * polygon vertex.
	 */
	public static final int ROOT_VERTEX = 0;
	/**
	 * {@link LineString#getUserData() User data} of a branch rooted at an inserted
	 * face centre.
	 */
	public static final int ROOT_CENTRE = 1;

	private static final int MAX_ROTATIONS = 100_000;
	private static final double PARALLEL_EPS = 1e-12;

	private MeanderKerf() {
	}

	/**
	 * Generates a meander-pattern for a single polygonal face.
	 *
	 * Only the exterior ring is considered.
	 *
	 * @param polygon input face
	 * @param spacing perpendicular spacing between adjacent spiral arms
	 * @return individual spiral branches, each tagged with its root type
	 */
	public static MultiLineString kerf(Polygon polygon, double spacing) {
		return kerf(polygon.getExteriorRing(), spacing);
	}

	/**
	 * Generates a meander-pattern for a single polygonal face.
	 *
	 * @param ring    input boundary, in either orientation
	 * @param spacing perpendicular spacing between adjacent spiral arms
	 * @return individual spiral branches, each tagged with its root type
	 */
	public static MultiLineString kerf(LinearRing ring, double spacing) {
		validateSpacing(spacing);

		GeometryFactory gf = ring.getFactory();
		List<LineString> branches = new ArrayList<>();

		if (!ring.isEmpty()) {
			processRing(ring, spacing, gf, branches);
		}

		return gf.createMultiLineString(branches.toArray(new LineString[0]));
	}

	/**
	 * Generates a meander-pattern for an entire planar polygon mesh.
	 *
	 * Adjacent faces should share identical vertices and edges. Face orientation is
	 * normalized automatically.
	 *
	 * Input faces are assumed to have disjoint interiors.
	 *
	 * @param faces   polygonal mesh
	 * @param spacing perpendicular spacing between adjacent spiral arms
	 * @return individual spiral branches of the mesh, each tagged with its root type
	 */
	public static MultiLineString kerf(Iterable<? extends Polygon> faces, double spacing) {
		validateSpacing(spacing);

		GeometryFactory gf = null;
		List<LineString> branches = new ArrayList<>();

		for (Polygon face : faces) {
			if (face == null || face.isEmpty()) {
				continue;
			}

			if (gf == null) {
				gf = face.getFactory();
			}

			processRing(face.getExteriorRing(), spacing, gf, branches);
		}

		if (gf == null) {
			gf = new GeometryFactory();
		}

		return gf.createMultiLineString(branches.toArray(new LineString[0]));
	}

	// -------------------------------------------------------------------------
	// Vertex-insertion remeshing
	// -------------------------------------------------------------------------

	private static void processRing(LinearRing ring, double spacing, GeometryFactory gf, List<LineString> branches) {
		Coordinate[] vertices = verticesCCW(ring);

		if (vertices.length < 3) {
			return;
		}

		Polygon face = gf.createPolygon(ring);

		if (!face.isValid()) {
			throw new IllegalArgumentException("Input must be a valid simple polygonal ring.");
		}

		/*
		 * Ordinary case: the face is suitable for the vertex-insertion remeshing
		 * operation in Fig. 8.
		 */
		if (quadrangulate(vertices, Centroid.getCentroid(face), spacing, gf, branches)) {
			return;
		}

		/*
		 * Fallback for concave faces or faces whose centroid produces
		 * inverted/degenerate quadrilaterals. This is an extension to the basic
		 * algorithm, not a step prescribed by the paper.
		 */
		Geometry triangles = PolygonTriangulator.triangulate(face);

		for (int i = 0; i < triangles.getNumGeometries(); i++) {
			Polygon triangle = (Polygon) triangles.getGeometryN(i);
			quadrangulate(verticesCCW(triangle.getExteriorRing()), Centroid.getCentroid(triangle), spacing, gf, branches);
		}
	}

	/**
	 * Catmull-Clark-style vertex insertion without vertex smoothing. Each original
	 * vertex produces one quadrilateral:
	 *
	 * <pre>
	 * 3 -------- 2 (face centre)
	 * |          |
	 * |          |
	 * 0 -------- 1
	 * (vertex)
	 * </pre>
	 *
	 * Corners 0 and 2 are the two spiral roots.
	 *
	 * <p>
	 * All quadrilaterals are validated before any branch is generated, so a failed
	 * subdivision emits nothing.
	 *
	 * @return false if the subdivision cannot produce exclusively strictly convex
	 *         CCW quadrilaterals
	 */
	private static boolean quadrangulate(Coordinate[] v, Coordinate centre, double spacing, GeometryFactory gf, List<LineString> branches) {
		final int n = v.length;

		if (centre == null || n < 3) {
			return false;
		}

		Coordinate[] mids = new Coordinate[n];

		for (int i = 0; i < n; i++) {
			mids[i] = midpoint(v[i], v[(i + 1) % n]);
		}

		Coordinate[][] quads = new Coordinate[n][];

		for (int i = 0; i < n; i++) {
			Coordinate[] quad = { v[i], mids[i], centre, mids[(i + n - 1) % n] };

			if (!isConvexCCW(quad[0], quad[1], quad[2], quad[3])) {
				return false;
			}

			quads[i] = quad;
		}

		for (Coordinate[] quad : quads) {
			new SpiralPair(quad, spacing).generate(gf, branches);
		}

		return true;
	}

	// -------------------------------------------------------------------------
	// Interlocking spiral construction
	// -------------------------------------------------------------------------

	/**
	 * Advances a branch until it encounters the first admissible supporting line.
	 *
	 * The encountered line may not be the immediately following side of the
	 * original quadrilateral.
	 *
	 * Sides which disappear during contraction are therefore skipped automatically.
	 */
	private static Step advance(Branch branch, Side[] sides, double[] limits, double eps) {
		final int currentIndex = branch.side;
		final Side current = sides[currentIndex];
		final Coordinate start = branch.point;
		double bestT = Double.POSITIVE_INFINITY;
		int nextIndex = -1;

		/*
		 * Intersect the forward ray with all other active half-plane boundaries.
		 */
		for (int i = 0; i < 4; i++) {
			if (i == currentIndex) {
				continue;
			}

			Side candidate = sides[i];

			/*
			 * Rate of change of signed distance to the candidate supporting line as we
			 * travel along the current side.
			 */
			double rate = candidate.nx * current.dx + candidate.ny * current.dy;
			double distance = candidate.distance(start);

			/*
			 * If rate > 0, we are travelling away from this supporting line.
			 *
			 * This includes the side on which the preceding segment was drawn.
			 */
			if (rate > PARALLEL_EPS) {
				continue;
			}

			/*
			 * A parallel constraint cannot supply a turn, but it can indicate that the
			 * strip has collapsed.
			 */
			if (rate >= -PARALLEL_EPS) {
				if (distance < limits[i] - eps) {
					return null;
				}

				continue;
			}

			/*
			 * Solve:
			 *
			 * distance(start + t * direction) = limits[i]
			 */
			double t = (limits[i] - distance) / rate;

			/*
			 * We are already on or beyond a supporting line that we are approaching.
			 */
			if (t <= eps) {
				return null;
			}

			if (t < bestT - eps) {

				bestT = t;
				nextIndex = i;

			} else if (nextIndex >= 0 && Math.abs(t - bestT) <= eps) {

				/*
				 * Two supporting lines meet at the same position.
				 *
				 * Prefer the larger forward turn, thereby skipping a side whose remaining
				 * length has collapsed to zero.
				 */
				Side previousCandidate = sides[nextIndex];

				double oldDot = current.dx * previousCandidate.dx + current.dy * previousCandidate.dy;

				double newDot = current.dx * candidate.dx + current.dy * candidate.dy;

				if (newDot < oldDot) {
					nextIndex = i;
				}

				bestT = Math.min(bestT, t);
			}
		}

		if (nextIndex < 0 || !Double.isFinite(bestT)) {
			return null;
		}

		/*
		 * Compute the endpoint directly along the current tangent. This preserves exact
		 * parallelism with the original side.
		 */
		Coordinate end = new Coordinate(start.x + bestT * current.dx, start.y + bestT * current.dy);

		if (!Double.isFinite(end.x) || !Double.isFinite(end.y)) {
			return null;
		}

		/*
		 * Check containment in the original quadrilateral.
		 *
		 * We deliberately do not require the endpoint to be inside a four-sided inset
		 * polygon.
		 */
		for (Side side : sides) {
			if (side.distance(end) < -eps) {
				return null;
			}
		}

		if (start.distance(end) <= eps) {
			return null;
		}

		return new Step(end, nextIndex);
	}

	/**
	 * Determines whether two segments separated by a short intermediate edge
	 * represent one local chamfered corner.
	 *
	 * Assumes consistently CCW-directed supporting lines.
	 *
	 * The clearance exemption is restricted to the immediate corner. The two
	 * segments must diverge sufficiently to recover the requested pitch within two
	 * pitches of travel in either direction.
	 */
	private static boolean isLocalChamfer(CutSegment incoming, Coordinate start, Coordinate end, double spacing, double eps) {

		/*
		 * Incoming segment direction.
		 */
		double ux = incoming.b.x - incoming.a.x;
		double uy = incoming.b.y - incoming.a.y;

		/*
		 * Proposed outgoing segment direction.
		 */
		double vx = end.x - start.x;
		double vy = end.y - start.y;

		double ul = FastMath.hypot(ux, uy);
		double vl = FastMath.hypot(vx, vy);

		if (ul <= eps || vl <= eps) {
			return false;
		}

		ux /= ul;
		uy /= ul;

		vx /= vl;
		vy /= vl;

		/*
		 * Vector along the intervening chamfer.
		 */
		double dx = start.x - incoming.b.x;
		double dy = start.y - incoming.b.y;

		double bridgeLength = FastMath.hypot(dx, dy);

		if (bridgeLength > 2.0 * spacing) {
			return false;
		}

		/*
		 * Positive cross product means that, for the CCW construction, the outgoing
		 * segment moves away from the incoming support.
		 *
		 * Parallel or converging return arms must retain normal clearance enforcement.
		 */
		double divergence = ux * vy - uy * vx;

		if (divergence <= PARALLEL_EPS) {
			return false;
		}

		/*
		 * Signed distances between the corner endpoints and the opposing supporting
		 * lines.
		 */
		double dIncoming = ux * dy - uy * dx;
		double dOutgoing = vy * dx - vx * dy;

		if (dIncoming < -eps || dOutgoing < -eps) {
			return false;
		}

		/*
		 * Bound the local clearance exemption.
		 *
		 * Outside this neighbourhood, both arms must already be separated by at least
		 * one pitch.
		 */
		double reach = 2.0 * spacing;

		return dIncoming + reach * divergence >= spacing - eps && dOutgoing + reach * divergence >= spacing - eps;
	}

	/**
	 * Constructs two interlocking spiral branches inside a convex CCW
	 * quadrilateral. The two branches originate at corners 0 and 2 and share a set
	 * of advancing supporting lines and a history of committed cuts.
	 *
	 * <p>
	 * Normal construction uses mutually reserved supporting lines. When the
	 * remaining region becomes too narrow for this construction, the branches are
	 * reconsidered independently and their terminal segments are shortened to
	 * maintain the requested clearance.
	 */
	private static final class SpiralPair {

		private final Side[] sides = new Side[4];
		private final List<CutSegment> history = new ArrayList<>();
		private final double spacing;
		private final double eps;

		/*
		 * The initial segments lie directly on sides 0 and 2. The other supporting
		 * lines are initially inset by one pitch to accommodate the neighbouring
		 * quadrilateral's branches.
		 */
		private final double[] limits;
		private final double[] reserved = new double[4];

		private final Branch a;
		private final Branch b;

		SpiralPair(Coordinate[] q, double spacing) {
			this.spacing = spacing;
			eps = tolerance(q, spacing);
			limits = new double[] { spacing, spacing, spacing, spacing };

			for (int i = 0; i < 4; i++) {
				sides[i] = new Side(q[i], q[(i + 1) & 3]);
			}

			a = new Branch(q[0], 0, ROOT_VERTEX);
			b = new Branch(q[2], 2, ROOT_CENTRE);
		}

		void generate(GeometryFactory gf, List<LineString> branches) {
			for (Side side : sides) {
				if (!side.valid) {
					return;
				}
			}

			if (eps >= spacing) {
				throw new IllegalArgumentException("Spacing is too small relative to coordinate precision.");
			}

			for (int i = 0; i < MAX_ROTATIONS && (a.active() || b.active()); i++) {
				/*
				 * While both branches are active they advance simultaneously, each reserving
				 * its current supporting line before its partner advances. A lone branch is not
				 * restricted by speculative reservations.
				 */
				final boolean paired = a.active() && b.active();
				double[] offsets = limits;

				if (paired) {
					System.arraycopy(limits, 0, reserved, 0, 4);
					reserve(a, reserved);
					reserve(b, reserved);
					offsets = reserved;
				}

				Step sa = propose(a, offsets);
				Step sb = propose(b, offsets);

				/*
				 * Collapsing region: a branch may have been blocked by a reservation that has
				 * not actually been committed. Reconsider both against committed geometry.
				 */
				if (paired && (sa == null || sb == null)) {
					sa = propose(a, limits);
					sb = propose(b, limits);
				}

				/*
				 * If both candidate segments cannot coexist, shorten them simultaneously rather
				 * than arbitrarily discarding one branch.
				 */
				if (sa != null && sb != null && separation(sa.end, sb.end) < spacing - eps) {
					finishPair(sa.end, sb.end);
					break;
				}

				/*
				 * Both proposals were calculated from the same state; only now are the
				 * supporting-line offsets updated.
				 */
				commit(a, sa);
				commit(b, sb);
			}

			a.emit(gf, branches);
			b.emit(gf, branches);
		}

		/**
		 * Advances the branch's current supporting line to one pitch beyond its
		 * position.
		 */
		private void reserve(Branch branch, double[] offsets) {
			int i = branch.side;
			offsets[i] = Math.max(offsets[i], sides[i].distance(branch.point) + spacing);
		}

		/**
		 * Constructs a proposed segment and clips its terminal portion against
		 * previously accepted cuts when necessary. A Step with nextSide == -1
		 * represents a terminal segment.
		 */
		private Step propose(Branch branch, double[] offsets) {
			if (!branch.active()) {
				return null;
			}

			Step step = advance(branch, sides, offsets, eps);

			if (step == null || hasClearance(branch, step.end)) {
				return step;
			}

			/*
			 * The complete segment is obstructed: find the longest admissible prefix.
			 * Clearance is monotonic because each longer segment contains every shorter
			 * prefix.
			 */
			final Coordinate start = branch.point;
			double t = maxFraction(start.distance(step.end), f -> hasClearance(branch, interpolate(start, step.end, f)));
			Coordinate end = interpolate(start, step.end, t);

			/*
			 * The shortened segment ends before its intended supporting line, so it cannot
			 * perform another rotation.
			 */
			return start.distance(end) > eps ? new Step(end, -1) : null;
		}

		/**
		 * Commits an accepted segment, or terminates the branch if there is none.
		 */
		private void commit(Branch branch, Step step) {
			if (step == null) {
				branch.side = -1;
				return;
			}

			reserve(branch, limits);

			CutSegment segment = new CutSegment(branch.point, step.end);
			history.add(segment);

			branch.penultimate = branch.previous;
			branch.previous = segment;
			branch.append(step.end);
			branch.side = step.nextSide;
		}

		/**
		 * Tests clearance against previously committed segments.
		 *
		 * <p>
		 * The immediately preceding segment shares a corner and is excluded. The
		 * penultimate segment may also be locally adjacent when a short intermediate
		 * edge forms a chamfer around a contracting corner.
		 */
		private boolean hasClearance(Branch branch, Coordinate end) {
			final Coordinate start = branch.point;
			final Envelope bounds = new Envelope(start, end);
			bounds.expandBy(spacing);

			for (CutSegment segment : history) {
				if (segment == branch.previous || !bounds.intersects(segment.bounds)) {
					continue;
				}

				double distance = Distance.segmentToSegment(start, end, segment.a, segment.b);

				if (distance >= spacing - eps) {
					continue;
				}

				// Never exempt an actual intersection.
				if (segment == branch.penultimate && distance > eps && isLocalChamfer(segment, start, end, spacing, eps)) {
					continue;
				}

				return false;
			}

			return true;
		}

		private double separation(Coordinate endA, Coordinate endB) {
			return Distance.segmentToSegment(a.point, endA, b.point, endB);
		}

		/**
		 * Terminates two approaching branches while preserving clearance. Both proposed
		 * segments are extended by the same fraction of their respective lengths until
		 * their minimum separation reaches the requested pitch.
		 */
		private void finishPair(Coordinate endA, Coordinate endB) {
			/*
			 * Existing endpoints are already too close; no further simultaneous extension
			 * is possible.
			 */
			if (a.point.distance(b.point) < spacing - eps) {
				return;
			}

			double length = Math.max(a.point.distance(endA), b.point.distance(endB));
			double t = maxFraction(length, f -> separation(interpolate(a.point, endA, f), interpolate(b.point, endB, f)) >= spacing);

			Coordinate pa = interpolate(a.point, endA, t);
			Coordinate pb = interpolate(b.point, endB, t);

			if (a.point.distance(pa) > eps) {
				a.append(pa);
			}

			if (b.point.distance(pb) > eps) {
				b.append(pb);
			}
		}

		/**
		 * Binary-searches the largest admissible fraction in [0, 1] of a segment (or
		 * pair of simultaneously growing segments) whose longest length is given.
		 */
		private double maxFraction(double length, DoublePredicate admissible) {
			double lo = 0;
			double hi = 1;

			for (int i = 0; i < 52 && (hi - lo) * length > eps; i++) {
				double mid = (lo + hi) * 0.5;

				if (admissible.test(mid)) {
					lo = mid;
				} else {
					hi = mid;
				}
			}

			return lo;
		}
	}

	// -------------------------------------------------------------------------
	// Construction state
	// -------------------------------------------------------------------------

	/**
	 * Directed supporting line of a CCW quadrilateral, with a unit tangent and an
	 * inward-facing unit normal.
	 *
	 * <p>
	 * A point p belongs to the inward offset line at distance d iff
	 * {@code n . (p - origin) = d}.
	 */
	private static final class Side {
		final Coordinate origin;
		final double dx, dy; // unit tangent
		final double nx, ny; // inward unit normal
		final boolean valid;

		Side(Coordinate a, Coordinate b) {
			origin = a;
			double vx = b.x - a.x;
			double vy = b.y - a.y;
			double length = FastMath.hypot(vx, vy);
			valid = length > 0 && Double.isFinite(length);
			dx = valid ? vx / length : 0;
			dy = valid ? vy / length : 0;
			nx = -dy;
			ny = dx;
		}

		/**
		 * Signed perpendicular distance to the original support. Positive values are
		 * inside the quadrilateral.
		 */
		double distance(Coordinate p) {
			return nx * (p.x - origin.x) + ny * (p.y - origin.y);
		}
	}

	/**
	 * A spiral branch growing from an original vertex or the face centre. A
	 * negative side index denotes a terminated branch.
	 */
	private static final class Branch {
		final List<Coordinate> points = new ArrayList<>();
		final int rootType;
		Coordinate point;
		int side;
		CutSegment previous;
		CutSegment penultimate;

		Branch(Coordinate root, int side, int rootType) {
			this.side = side;
			this.rootType = rootType;
			append(root.copy());
		}

		boolean active() {
			return side >= 0;
		}

		void append(Coordinate p) {
			points.add(p);
			point = p;
		}

		void emit(GeometryFactory gf, List<LineString> branches) {
			if (points.size() >= 2) {
				LineString line = gf.createLineString(points.toArray(new Coordinate[0]));
				line.setUserData(rootType);
				branches.add(line);
			}
		}
	}

	/**
	 * A proposed segment endpoint and the supporting line on which the next segment
	 * should be constructed. A negative nextSide denotes a terminal segment.
	 */
	private record Step(Coordinate end, int nextSide) {
	}

	/**
	 * An accepted cut segment with its cached envelope, for inexpensive clearance
	 * rejection.
	 */
	private record CutSegment(Coordinate a, Coordinate b, Envelope bounds) {
		CutSegment(Coordinate a, Coordinate b) {
			this(a, b, new Envelope(a, b));
		}
	}

	// -------------------------------------------------------------------------
	// Geometry helpers
	// -------------------------------------------------------------------------

	private static Coordinate interpolate(Coordinate a, Coordinate b, double t) {

		return new Coordinate(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
	}

	private static Coordinate midpoint(Coordinate a, Coordinate b) {
		return new Coordinate(a.x + (b.x - a.x) * 0.5, a.y + (b.y - a.y) * 0.5);
	}

	private static boolean isConvexCCW(Coordinate a, Coordinate b, Coordinate c, Coordinate d) {
		return Orientation.index(a, b, c) > 0 && Orientation.index(b, c, d) > 0 && Orientation.index(c, d, a) > 0 && Orientation.index(d, a, b) > 0;
	}

	/**
	 * Returns distinct consecutive ring vertices in CCW order, excluding the
	 * closing coordinate.
	 */
	private static Coordinate[] verticesCCW(LinearRing ring) {
		Coordinate[] coordinates = ring.getCoordinates();
		List<Coordinate> vertices = new ArrayList<>(coordinates.length);

		for (int i = 0; i < coordinates.length - 1; i++) {
			Coordinate p = coordinates[i];

			if (!Double.isFinite(p.x) || !Double.isFinite(p.y)) {
				throw new IllegalArgumentException("Coordinates must be finite.");
			}

			if (vertices.isEmpty() || !p.equals2D(vertices.get(vertices.size() - 1))) {
				vertices.add(p.copy());
			}
		}

		if (vertices.size() > 1 && vertices.get(0).equals2D(vertices.get(vertices.size() - 1))) {
			vertices.remove(vertices.size() - 1);
		}

		if (vertices.size() < 3) {
			return new Coordinate[0];
		}

		if (!Orientation.isCCW(coordinates)) {
			Collections.reverse(vertices);
		}

		return vertices.toArray(new Coordinate[0]);
	}

	private static double tolerance(Coordinate[] q, double spacing) {
		double scale = 0.0;

		for (Coordinate p : q) {
			scale = Math.max(scale, Math.abs(p.x));
			scale = Math.max(scale, Math.abs(p.y));
		}

		return Math.max(spacing * 1e-9, Math.ulp(scale) * 32.0);
	}

	private static void validateSpacing(double spacing) {
		if (!(spacing > 0.0) || !Double.isFinite(spacing)) {
			throw new IllegalArgumentException("spacing must be finite and positive.");
		}
	}
}