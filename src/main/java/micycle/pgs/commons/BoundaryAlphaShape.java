package micycle.pgs.commons;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Set;
import java.util.stream.IntStream;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Polygon;
import org.tinfour.common.IQuadEdge;
import org.tinfour.common.Vertex;
import org.tinfour.standard.IncrementalTin;
import org.tinfour.utils.HilbertSort;
import org.tinfour.utils.TriangleCollector;

/**
 * Reconstructs polygons from an unstructured point set using the parameter-free
 * <i>Boundary α-shape</i> method. The output may have holes and several
 * disconnected components.
 * <p>
 * Two kinds of input are supported: points sampled from the outline of a shape
 * ({@link SamplingMode#BOUNDARY_SAMPLE}), and points that fill its interior
 * ({@link SamplingMode#DOT_PATTERN}). The kind is inferred from the point set
 * unless given. The inference is a heuristic that can be wrong (such as for
 * outlines having long, parallel sides), so give the mode if it's known.
 * <p>
 * The method starts with the Delaunay triangulation of the points, and removes
 * triangles in three stages:
 * <ol>
 * <li><b>Exterior refinement</b>. The convex hull is eroded inwards, longest
 * edge first. A triangle is peeled if its frontier edge is long relative to its
 * other two edges (boundary samples only), or if its area is an outlier. A
 * triangle whose third vertex is already on the frontier is never peeled, so
 * the frontier remains a simple cycle.</li>
 * <li><b>Component separation</b>. Triangles that lie in the gaps between
 * regions are removed.</li>
 * <li><b>Hole detection</b>. Voids are found within each component, using
 * statistics local to that component.</li>
 * </ol>
 * Runs in <code>O(n log n)</code> time.
 *
 * <h2>Differences from the paper</h2>
 * <ul>
 * <li>For dot patterns, lengths and areas are measured relative to the local
 * spacing of the points, rather than absolutely. Hence density may vary within
 * the pattern.</li>
 * <li>For dot patterns, triangles are also peeled if their frontier edge is an
 * outlier in length. Area alone doesn't identify the slivers that lie along the
 * convex hull, which would otherwise stop the erosion before it starts.</li>
 * <li>Component separation is reworked. The paper removes a pair of triangles at
 * each overly-long frontier edge, judging this by the mean and standard deviation
 * of frontier edge length. But the edges between components inflate those
 * statistics (which can hide them), and a break in the sampling of one outline
 * looks the same as a bridge. Here, robust statistics are used; an edge must join
 * separate clusters of points to be a bridge; and the whole gap beyond it is then
 * cleared.</li>
 * </ul>
 * Hole detection is largely original, since the paper doesn't specify how a hole
 * is first located, only how one is refined:
 * <ul>
 * <li>For dot patterns, a void is an empty circle that's much wider than its
 * widest route of escape (between the points) to a larger void or to the exterior.
 * This difference is its <i>topological persistence</i>. Each void then grows
 * outwards, using the peeling rules.</li>
 * <li>For boundary samples, a void is a region that can't be reached from the
 * component's outline by crossing only edges that are longer than the sample
 * spacing. It must also contain an empty circle wider than that spacing. This
 * replaces the paper's refinement of holes too. An island within a hole is
 * considered part of the hole.</li>
 * </ul>
 *
 * <h2>Limitations</h2> For dot patterns, a bay whose mouth is hardly wider than
 * the spacing of the points may become a hole. For boundary samples, components
 * are joined if the gap between them is similar to the sample spacing.
 *
 * @see <a href="https://ssrn.com/abstract=6604225">Boundary α-Shape: A novel way
 *      to generate complex polygons from planar point sets</a> (preprint)
 * @author Michael Carleton
 */
public class BoundaryAlphaShape {

	/** Describes how a point set represents its underlying shape. */
	public enum SamplingMode {
		/** Points lie along the outline(s) of the shape. */
		BOUNDARY_SAMPLE,
		/** Points are distributed throughout the interior of the shape. */
		DOT_PATTERN
	}

	/** An edge this many times longer than a companion edge is a shortcut. */
	private static final double EDGE_RATIO = 1.5;
	/** Area z-score above which a triangle is an outlier (boundary samples). */
	private static final double AREA_Z_BOUNDARY = 6;
	/** Area z-score above which a triangle is an outlier (dot patterns). */
	private static final double AREA_Z_DOT = 1;
	/** Standard deviations above the mean at which an edge overspans. */
	private static final double OVERSPAN_SIGMAS = 3;
	/**
	 * Minimum radius of the largest empty circle in a hole, relative to the mean
	 * edge length of the outline (boundary samples; not from the paper).
	 */
	private static final double HOLE_RADIUS = 1;
	/**
	 * Minimum persistence of a hole, relative to median edge length (dot patterns;
	 * not from the paper). The gaps that occur by chance in uniformly random points
	 * very rarely exceed this (once among two million points, when tested).
	 */
	private static final double HOLE_PERSISTENCE = 1.7;
	/** Number of times that estimates of local spacing are averaged with neighbors. */
	private static final int SMOOTHING_ROUNDS = 5;

	private final GeometryFactory factory;
	private SamplingMode mode;

	/*
	 * Triangulation. Triangle t has half-edges 3t, 3t+1 and 3t+2, in
	 * counter-clockwise order. Vertices and triangles are identified by index.
	 */
	private Coordinate[] vertices = new Coordinate[0];
	private int nTriangles;
	/** Origin vertex of each half-edge. */
	private int[] origin;
	/** Opposite half-edge of each half-edge, or -1 on the convex hull. */
	private int[] twin;
	private double[] length;
	private double[] area;
	/** Length of the second shortest edge at each vertex. */
	private double[] spacing;
	/**
	 * Local scale at each vertex, with length and area relative to it. These are
	 * absolute (i.e. the scale is 1) for boundary samples, where the few edges that
	 * follow the curve give too noisy an estimate.
	 */
	private double[] scale;
	private double[] relativeLength;
	private double[] relativeArea;

	/** Whether each triangle has been removed from the shape. */
	private boolean[] removed;
	/** Whether each vertex lies on a boundary. */
	private boolean[] onBoundary;

	private final Geometry shape;

	/**
	 * Reconstructs a shape from points, inferring how they were sampled.
	 *
	 * @param points the point set. Duplicate points are ignored
	 */
	public BoundaryAlphaShape(Collection<Coordinate> points) {
		this(points, null);
	}

	/**
	 * Reconstructs a shape from points.
	 *
	 * @param points the point set. Duplicate points are ignored
	 * @param mode   how the points were sampled, or <code>null</code> to infer this
	 *               from the points
	 */
	public BoundaryAlphaShape(Collection<Coordinate> points, @Nullable SamplingMode mode) {
		this.factory = new GeometryFactory();
		this.mode = mode;

		triangulate(points);
		if (nTriangles == 0) {
			this.mode = mode == null ? SamplingMode.BOUNDARY_SAMPLE : mode;
			this.shape = factory.createPolygon();
			return;
		}

		if (mode == null) {
			this.mode = inferMode();
		}
		computeRelativeSizes();
		final Outliers outliers = new Outliers(allTriangles());
		refineExterior(outliers);
		separateComponents(outliers);
		if (this.mode == SamplingMode.DOT_PATTERN) {
			final double[] persistence = voidPersistence();
			for (int[] component : components()) {
				growHoles(component, persistence);
			}
		} else {
			final boolean[] seen = new boolean[nTriangles]; // shared, since components are disjoint
			for (int[] component : components()) {
				removeEnclosedRegions(component, seen);
			}
		}
		this.shape = buildShape();
	}

	/**
	 * Returns the reconstructed shape: a valid <code>Polygon</code>, or a
	 * <code>MultiPolygon</code> if there is more than one component. It's empty if
	 * the input has fewer than three points, or if they're all collinear.
	 */
	public Geometry getShape() {
		return shape;
	}

	/**
	 * Returns how the points were taken to be sampled: the given mode, or otherwise
	 * the inferred one.
	 */
	public SamplingMode getSamplingMode() {
		return mode;
	}

	// --- Triangulation ---

	private void triangulate(Collection<Coordinate> points) {
		final Set<Coordinate> unique = new LinkedHashSet<>(points); // Coordinate equality is 2D
		if (unique.size() < 3) {
			return;
		}

		final Envelope envelope = new Envelope();
		final List<Vertex> tinVertices = new ArrayList<>(unique.size());
		for (Coordinate c : unique) {
			envelope.expandToInclude(c);
			tinVertices.add(new Vertex(c.x, c.y, 0, tinVertices.size()));
		}
		new HilbertSort().sort(tinVertices);
		// tinfour derives its numerical tolerances from the nominal point spacing
		final IncrementalTin tin = new IncrementalTin(envelope.getDiameter() / Math.sqrt(unique.size()));
		tin.add(tinVertices, null);
		if (!tin.isBootstrapped()) {
			return; // collinear
		}

		final List<IQuadEdge> edges = new ArrayList<>(unique.size() * 6);
		TriangleCollector.visitSimpleTriangles(tin, t -> {
			final IQuadEdge e = t.getEdgeA();
			edges.add(e);
			edges.add(e.getForward());
			edges.add(e.getReverse());
		});

		final int n = edges.size();
		nTriangles = n / 3;
		origin = new int[n];
		twin = new int[n];
		length = new double[n];
		area = new double[nTriangles];
		removed = new boolean[nTriangles];

		final Map<Vertex, Integer> vertexIds = new IdentityHashMap<>();
		final List<Coordinate> coords = new ArrayList<>();
		final int[] halfEdges = new int[tin.getMaximumEdgeAllocationIndex() + 2]; // tin edge index -> half-edge
		Arrays.fill(halfEdges, -1);
		for (int h = 0; h < n; h++) {
			final IQuadEdge e = edges.get(h);
			halfEdges[e.getIndex()] = h;
			length[h] = e.getLength();
			origin[h] = vertexIds.computeIfAbsent(e.getA(), v -> {
				coords.add(new Coordinate(v.getX(), v.getY()));
				return coords.size() - 1;
			});
		}
		for (int h = 0; h < n; h++) {
			twin[h] = halfEdges[edges.get(h).getDual().getIndex()];
		}

		vertices = coords.toArray(new Coordinate[0]);
		onBoundary = new boolean[vertices.length];
		spacing = localSpacing();
		for (int t = 0; t < nTriangles; t++) {
			final Coordinate a = vertices[origin[3 * t]];
			final Coordinate b = vertices[origin[3 * t + 1]];
			final Coordinate c = vertices[origin[3 * t + 2]];
			area[t] = Math.abs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)) / 2;
		}
	}

	/** Finds the length of the second shortest edge at each vertex. */
	private double[] localSpacing() {
		final double[] first = new double[vertices.length];
		final double[] second = new double[vertices.length];
		Arrays.fill(first, Double.POSITIVE_INFINITY);
		Arrays.fill(second, Double.POSITIVE_INFINITY);
		for (int h = 0; h < twin.length; h++) {
			if (twin[h] > h) {
				continue; // visit each edge once
			}
			for (int v : new int[] { origin[h], origin[next(h)] }) {
				if (length[h] < first[v]) {
					second[v] = first[v];
					first[v] = length[h];
				} else if (length[h] < second[v]) {
					second[v] = length[h];
				}
			}
		}
		return second;
	}

	private static int next(int h) {
		return h % 3 == 2 ? h - 2 : h + 1;
	}

	private static int prev(int h) {
		return h % 3 == 0 ? h + 2 : h - 1;
	}

	/** The vertex opposite a half-edge, within its triangle. */
	private int apex(int h) {
		return origin[prev(h)];
	}

	/** Whether the triangle on the other side of a half-edge exists. */
	private boolean hasNeighbor(int h) {
		return twin[h] >= 0 && !removed[twin[h] / 3];
	}

	private int[] allTriangles() {
		return IntStream.range(0, nTriangles).toArray();
	}

	/**
	 * Whether a triangle contains its circumcenter (i.e. isn't obtuse). The largest
	 * empty circle of a void is always that of such a triangle. An obtuse triangle's
	 * circle is centered elsewhere, and may be arbitrarily large.
	 */
	private boolean isWellCentered(int t) {
		final double a = length[3 * t] * length[3 * t];
		final double b = length[3 * t + 1] * length[3 * t + 1];
		final double c = length[3 * t + 2] * length[3 * t + 2];
		// tolerance admits right triangles (as when the points form a grid)
		return 2 * Math.max(a, Math.max(b, c)) <= (a + b + c) * (1 + 1e-9);
	}

	private double circumradius(int t) {
		return length[3 * t] * length[3 * t + 1] * length[3 * t + 2] / (4 * area[t]);
	}

	// --- Stage 1: sampling mode ---

	/**
	 * Infers the sampling mode. Four indicators each cast a vote for the points
	 * being a boundary sample, which is taken to be the case given at least two
	 * votes.
	 */
	private SamplingMode inferMode() {
		final int n = vertices.length;
		final int[] degree = new int[n];
		// anisotropy tensor of each vertex: the sum of outer products of the unit
		// vectors along its edges
		final double[] xx = new double[n];
		final double[] xy = new double[n];
		final double[] yy = new double[n];
		int nEdges = 0;
		int nHullEdges = 0;

		for (int h = 0; h < twin.length; h++) {
			if (twin[h] > h) {
				continue; // visit each edge once
			}
			nEdges++;
			if (twin[h] < 0) {
				nHullEdges++;
			}
			final int a = origin[h];
			final int b = origin[next(h)];
			final double ux = (vertices[b].x - vertices[a].x) / length[h];
			final double uy = (vertices[b].y - vertices[a].y) / length[h];
			for (int v : new int[] { a, b }) {
				degree[v]++;
				xx[v] += ux * ux;
				xy[v] += ux * uy;
				yy[v] += uy * uy;
			}
		}

		int nLowDegree = 0;
		final double[] anisotropy = new double[n];
		for (int v = 0; v < n; v++) {
			if (degree[v] <= 4) {
				nLowDegree++;
			}
			// ratio of the tensor's eigenvalues
			final double mean = (xx[v] + yy[v]) / 2;
			final double spread = Math.hypot((xx[v] - yy[v]) / 2, xy[v]);
			final double min = mean - spread;
			anisotropy[v] = min > 0 ? (mean + spread) / min : Double.POSITIVE_INFINITY;
		}

		final double[] skinniness = new double[nTriangles];
		for (int t = 0; t < nTriangles; t++) {
			final double a = length[3 * t];
			final double b = length[3 * t + 1];
			final double c = length[3 * t + 2];
			skinniness[t] = a * b * c * (a + b + c) / (16 * area[t] * area[t]);
		}

		Arrays.sort(anisotropy);
		Arrays.sort(skinniness);
		int votes = 0;
		if (percentile(anisotropy, 0.5) > 3 || percentile(anisotropy, 0.9) > 5) {
			votes++;
		}
		if (percentile(skinniness, 0.5) > 8 || percentile(skinniness, 0.9) > 20) {
			votes++;
		}
		if (nHullEdges > 0.22 * nEdges) {
			votes++;
		}
		if (nLowDegree > 0.1 * n) {
			votes++;
		}
		return votes >= 2 ? SamplingMode.BOUNDARY_SAMPLE : SamplingMode.DOT_PATTERN;
	}

	private static double percentile(double[] sorted, double p) {
		return sorted[(int) Math.round(p * (sorted.length - 1))];
	}

	// --- Local scale ---

	/**
	 * Measures lengths and areas relative to local point spacing (dot patterns
	 * only).
	 */
	private void computeRelativeSizes() {
		if (mode == SamplingMode.BOUNDARY_SAMPLE) {
			scale = new double[vertices.length];
			Arrays.fill(scale, 1);
			relativeLength = length;
			relativeArea = area;
			return;
		}

		scale = localScale();
		relativeLength = new double[length.length];
		for (int h = 0; h < length.length; h++) {
			relativeLength[h] = length[h] / Math.max(scale[origin[h]], scale[origin[next(h)]]);
		}
		relativeArea = new double[nTriangles];
		for (int t = 0; t < nTriangles; t++) {
			relativeArea[t] = area[t] / (scale(t) * scale(t));
		}
	}

	/** Local scale at a triangle. */
	private double scale(int t) {
		return (scale[origin[3 * t]] + scale[origin[3 * t + 1]] + scale[origin[3 * t + 2]]) / 3;
	}

	/**
	 * Estimates the spacing of points around each vertex, from its shortest edges.
	 * Unlike its other edges, these don't span gaps.
	 */
	private double[] localScale() {
		final int k = 4;
		final int n = vertices.length;
		final double[][] shortest = new double[n][k]; // ascending
		final int[][] nearest = new int[n][k];
		for (double[] lengths : shortest) {
			Arrays.fill(lengths, Double.POSITIVE_INFINITY);
		}
		for (int h = 0; h < twin.length; h++) {
			if (twin[h] < h) { // visit each edge once
				insert(shortest[origin[h]], nearest[origin[h]], length[h], origin[next(h)]);
				insert(shortest[origin[next(h)]], nearest[origin[next(h)]], length[h], origin[h]);
			}
		}

		double[] estimate = new double[n];
		for (int v = 0; v < n; v++) {
			// median of the shortest four, though a hull vertex may have just two edges
			final double third = shortest[v][2];
			estimate[v] = Double.isInfinite(third) ? shortest[v][1] : (shortest[v][1] + third) / 2;
		}
		for (int i = 0; i < SMOOTHING_ROUNDS; i++) {
			final double[] smoothed = new double[n];
			for (int v = 0; v < n; v++) {
				double sum = estimate[v];
				int count = 1;
				for (int j = 0; j < k && !Double.isInfinite(shortest[v][j]); j++) {
					sum += estimate[nearest[v][j]];
					count++;
				}
				smoothed[v] = sum / count;
			}
			estimate = smoothed;
		}
		return estimate;
	}

	/** Inserts an edge into a list of the shortest edges, if it's short enough. */
	private static void insert(double[] lengths, int[] neighbors, double length, int neighbor) {
		int i = lengths.length - 1;
		if (length >= lengths[i]) {
			return;
		}
		for (; i > 0 && lengths[i - 1] > length; i--) {
			lengths[i] = lengths[i - 1];
			neighbors[i] = neighbors[i - 1];
		}
		lengths[i] = length;
		neighbors[i] = neighbor;
	}

	// --- Stage 2: exterior refinement ---

	/**
	 * Erodes the convex hull inwards.
	 */
	private void refineExterior(Outliers outliers) {
		final PriorityQueue<Integer> queue = longestFirst();
		for (int h = 0; h < twin.length; h++) {
			if (twin[h] < 0) {
				queue.add(h);
				onBoundary[origin[h]] = true;
			}
		}
		peel(queue, outliers);
	}

	/**
	 * Advances a frontier through the triangulation until no more triangles can be
	 * peeled.
	 *
	 * @param queue    half-edges on the frontier, belonging to the triangles that
	 *                 may be peeled
	 * @param outliers limits against which to test triangles
	 */
	private void peel(PriorityQueue<Integer> queue, Outliers outliers) {
		while (!queue.isEmpty()) {
			final int h = queue.poll();
			final int apex = apex(h);
			/*
			 * If the apex is on the boundary, peeling would pinch the frontier. This also
			 * covers the case of another edge of the triangle being on the frontier.
			 */
			if (removed[h / 3] || onBoundary[apex] || !isPeelable(h, outliers)) {
				continue;
			}
			removed[h / 3] = true;
			onBoundary[apex] = true;
			for (int side : new int[] { next(h), prev(h) }) {
				if (hasNeighbor(side)) {
					queue.add(twin[side]);
				}
			}
		}
	}

	/**
	 * Determines whether a half-edge's triangle should be removed when that edge is
	 * exposed.
	 */
	private boolean isPeelable(int h, Outliers outliers) {
		final boolean large = relativeArea[h / 3] > outliers.area;
		if (mode == SamplingMode.DOT_PATTERN) {
			// a sliver may have a long edge but little area, so length is tested too
			return large || relativeLength[h] > outliers.length;
		}
		return isLongest(h) || length[h] > EDGE_RATIO * Math.min(length[next(h)], length[prev(h)]) || large;
	}

	/** Orders half-edges by decreasing length (ties by index, for determinism). */
	private PriorityQueue<Integer> longestFirst() {
		return new PriorityQueue<>((a, b) -> {
			final int c = Double.compare(length[b], length[a]);
			return c != 0 ? c : Integer.compare(a, b);
		});
	}

	// --- Stage 3: component separation ---

	/**
	 * Removes the triangles that lie in the gaps between separate components.
	 */
	private void separateComponents(Outliers outliers) {
		final IntStream frontier = IntStream.range(0, twin.length).filter(h -> !removed[h / 3] && !hasNeighbor(h));
		final int[] edges = frontier.toArray();
		// all edges of a dot pattern reflect its spacing, but only the frontier's do otherwise
		final double overspan = mode == SamplingMode.DOT_PATTERN ? outliers.length
				: new LengthScale(Arrays.stream(edges).mapToDouble(h -> length[h]).toArray()).outlier;
		final int[] clusters = clusterVertices(overspan);

		/*
		 * A gap is entered via a frontier edge that joins different clusters. An edge
		 * that joins a cluster to itself isn't a bridge, but likely spans a break in the
		 * sampling of an outline (entering there would clear the shape's interior).
		 */
		final ArrayDeque<Integer> gap = new ArrayDeque<>();
		for (int h : edges) {
			if (isGapEdge(h, overspan) && find(clusters, origin[h]) != find(clusters, origin[next(h)])) {
				gap.push(h);
			}
		}

		// clear each gap until met by edges that belong to a component
		final PriorityQueue<Integer> exposed = longestFirst();
		while (!gap.isEmpty()) {
			final int h = gap.pop();
			if (removed[h / 3]) {
				continue;
			}
			removed[h / 3] = true;
			onBoundary[apex(h)] = true;
			for (int side : new int[] { next(h), prev(h) }) {
				if (hasNeighbor(side)) {
					(isGapEdge(side, overspan) ? gap : exposed).add(twin[side]);
				}
			}
		}
		// refine the outlines that the exterior frontier couldn't reach
		peel(exposed, outliers);
	}

	/**
	 * Whether an edge is too long to belong to a component. An edge that's one of
	 * the two shortest at either of its vertices plausibly joins consecutive samples
	 * of a curve, so is never too long (however sparse the sampling is there).
	 */
	private boolean isGapEdge(int h, double overspan) {
		return relativeLength[h] > overspan && length[h] > Math.max(spacing[origin[h]], spacing[origin[next(h)]]);
	}

	/**
	 * Clusters the vertices that are connected without crossing a gap.
	 *
	 * @return a disjoint-set forest: the parent of each vertex
	 */
	private int[] clusterVertices(double overspan) {
		final int[] parents = IntStream.range(0, vertices.length).toArray();
		for (int h = 0; h < twin.length; h++) {
			if (twin[h] < h && !isGapEdge(h, overspan)) {
				parents[find(parents, origin[h])] = find(parents, origin[next(h)]);
			}
		}
		return parents;
	}

	private static int find(int[] parents, int v) {
		while (parents[v] != v) {
			parents[v] = parents[parents[v]]; // path halving
			v = parents[v];
		}
		return v;
	}

	/**
	 * Groups the remaining triangles into edge-connected components.
	 */
	private List<int[]> components() {
		final List<int[]> components = new ArrayList<>();
		final boolean[] seen = new boolean[nTriangles];
		final ArrayDeque<Integer> stack = new ArrayDeque<>();
		for (int s = 0; s < nTriangles; s++) {
			if (removed[s] || seen[s]) {
				continue;
			}
			final List<Integer> component = new ArrayList<>();
			seen[s] = true;
			stack.push(s);
			while (!stack.isEmpty()) {
				final int t = stack.pop();
				component.add(t);
				for (int h = 3 * t; h < 3 * t + 3; h++) {
					visit(h, seen, stack);
				}
			}
			components.add(component.stream().mapToInt(Integer::intValue).toArray());
		}
		return components;
	}

	// --- Stage 4: holes ---

	/**
	 * Computes the persistence of each void between the points: the amount by which
	 * its radius exceeds the clearance of its widest escape to a larger void, or to
	 * the exterior.
	 * <p>
	 * Voids are maximal empty circles, centered on Voronoi vertices (i.e. the
	 * circumcenters of triangles). Escapes follow Voronoi edges, crossing between
	 * triangles. These are traversed widest-first, such that voids merge as if the
	 * points were shrinking discs.
	 *
	 * @return persistence for each triangle; 0 if its circle isn't a maximal one
	 */
	private double[] voidPersistence() {
		final int exterior = nTriangles;
		final double[] radius = new double[nTriangles + 1];
		final int[] parents = new int[nTriangles + 1];
		for (int t = 0; t <= nTriangles; t++) {
			final boolean isExterior = t == exterior || removed[t];
			radius[t] = isExterior ? Double.POSITIVE_INFINITY : circumradius(t);
			parents[t] = isExterior ? exterior : t;
		}

		final double[] clearance = new double[twin.length];
		final List<Integer> escapes = new ArrayList<>();
		for (int h = 0; h < twin.length; h++) {
			if (removed[h / 3] || (hasNeighbor(h) && twin[h] > h)) {
				continue; // visit each edge once
			}
			/*
			 * The narrowest point of a Voronoi edge is where it crosses the Delaunay edge.
			 * If it doesn't, then it's at the end having the smaller circle.
			 */
			final double r = Math.min(radius[h / 3], hasNeighbor(h) ? radius[twin[h] / 3] : Double.POSITIVE_INFINITY);
			clearance[h] = isCenterBeyond(h) || (hasNeighbor(h) && isCenterBeyond(twin[h])) ? r : length[h] / 2;
			escapes.add(h);
		}
		escapes.sort((a, b) -> Double.compare(clearance[b], clearance[a]));

		final double[] persistence = new double[nTriangles];
		for (int h : escapes) {
			int smaller = find(parents, h / 3);
			int larger = find(parents, twin[h] < 0 ? exterior : twin[h] / 3);
			if (smaller == larger) {
				continue;
			}
			if (radius[smaller] > radius[larger]) {
				final int swap = smaller;
				smaller = larger;
				larger = swap;
			}
			persistence[smaller] = radius[smaller] - clearance[h];
			parents[smaller] = larger;
		}
		return persistence;
	}

	/** Whether a triangle's circumcenter lies on the far side of a half-edge. */
	private boolean isCenterBeyond(int h) {
		final double a = length[next(h)];
		final double b = length[prev(h)];
		return length[h] * length[h] > a * a + b * b;
	}

	/**
	 * Grows holes outwards from the persistent voids of a component.
	 */
	private void growHoles(int[] component, double[] persistence) {
		final Outliers outliers = new Outliers(component);
		final double minPersistence = HOLE_PERSISTENCE * outliers.medianLength;
		final int[] seeds = Arrays.stream(component).filter(t -> persistence[t] > minPersistence * scale(t)).boxed()
				.sorted((a, b) -> Double.compare(persistence[b], persistence[a])).mapToInt(Integer::intValue).toArray();
		for (int t : seeds) {
			final int a = origin[3 * t];
			final int b = origin[3 * t + 1];
			final int c = origin[3 * t + 2];
			if (removed[t] || onBoundary[a] || onBoundary[b] || onBoundary[c]) {
				continue; // a hole may not touch another boundary
			}
			removed[t] = true;
			onBoundary[a] = onBoundary[b] = onBoundary[c] = true;
			final PriorityQueue<Integer> queue = longestFirst();
			for (int h = 3 * t; h < 3 * t + 3; h++) {
				queue.add(twin[h]); // exists, since the triangle has no boundary vertices
			}
			peel(queue, outliers);
		}
	}

	/**
	 * Removes the regions of a component that are fully enclosed by sampled curves.
	 *
	 * @param seen which triangles have been visited; those of this component must
	 *             not have been
	 */
	private void removeEnclosedRegions(int[] component, boolean[] seen) {
		int n = 0;
		double sum = 0;
		double sumSquares = 0;
		for (int t : component) {
			for (int h = 3 * t; h < 3 * t + 3; h++) {
				if (!hasNeighbor(h)) {
					n++;
					sum += length[h];
					sumSquares += length[h] * length[h];
				}
			}
		}
		final double mean = sum / n;
		final double sd = Math.sqrt(Math.max(0, sumSquares / n - mean * mean));
		/*
		 * Not a robust estimate here, since a limit that's too low lets the flood leak
		 * into holes. Evenly spaced samples have almost no deviation, hence the lower
		 * bound.
		 */
		final double maxLength = Math.max(mean + OVERSPAN_SIGMAS * sd, EDGE_RATIO * mean);
		final double minRadius = HOLE_RADIUS * mean;

		// flood inwards from the outline; whatever isn't reached is enclosed
		final ArrayDeque<Integer> stack = new ArrayDeque<>();
		for (int t : component) {
			if (!hasNeighbor(3 * t) || !hasNeighbor(3 * t + 1) || !hasNeighbor(3 * t + 2)) {
				seen[t] = true;
				stack.push(t);
			}
		}
		while (!stack.isEmpty()) {
			final int t = stack.pop();
			for (int h = 3 * t; h < 3 * t + 3; h++) {
				if (isGapEdge(h, maxLength)) {
					visit(h, seen, stack);
				}
			}
		}

		// group enclosed triangles into holes
		for (int s : component) {
			if (seen[s]) {
				continue;
			}
			final List<Integer> region = new ArrayList<>();
			double radius = 0;
			seen[s] = true;
			stack.push(s);
			while (!stack.isEmpty()) {
				final int t = stack.pop();
				region.add(t);
				if (isWellCentered(t)) {
					radius = Math.max(radius, circumradius(t));
				}
				for (int h = 3 * t; h < 3 * t + 3; h++) {
					// crossing dominant edges too lets a hole reach into its own corners
					if (isGapEdge(h, maxLength) || isLongest(h) || (twin[h] >= 0 && isLongest(twin[h]))) {
						visit(h, seen, stack);
					}
				}
			}
			if (radius > minRadius) {
				region.forEach(t -> removed[t] = true);
			}
		}
	}

	/** Crosses a half-edge, if the triangle beyond it hasn't been seen. */
	private void visit(int h, boolean[] seen, ArrayDeque<Integer> stack) {
		if (hasNeighbor(h) && !seen[twin[h] / 3]) {
			seen[twin[h] / 3] = true;
			stack.push(twin[h] / 3);
		}
	}

	/** Whether a half-edge is strictly the longest of its triangle. */
	private boolean isLongest(int h) {
		return length[h] > Math.max(length[next(h)], length[prev(h)]);
	}

	// --- Output ---

	/**
	 * Converts the remaining triangles to polygons, by tracing the boundary of each
	 * edge-connected component.
	 */
	private Geometry buildShape() {
		final List<Polygon> polygons = new ArrayList<>();
		final boolean[] traced = new boolean[twin.length];
		for (int[] component : components()) {
			LinearRing shell = null;
			final List<LinearRing> holes = new ArrayList<>();
			for (int t : component) {
				for (int h = 3 * t; h < 3 * t + 3; h++) {
					if (hasNeighbor(h) || traced[h]) {
						continue;
					}
					for (LinearRing ring : trace(h, traced)) {
						if (Orientation.isCCW(ring.getCoordinates())) {
							shell = ring;
						} else {
							holes.add(ring);
						}
					}
				}
			}
			polygons.add(factory.createPolygon(shell, holes.toArray(new LinearRing[0])));
		}
		if (polygons.isEmpty()) {
			return factory.createPolygon();
		}
		return polygons.size() == 1 ? polygons.get(0) : factory.createMultiPolygon(polygons.toArray(new Polygon[0]));
	}

	/**
	 * Traces the boundary cycle that a half-edge belongs to. A cycle that touches
	 * itself at a vertex is split there, such that the rings returned are simple.
	 */
	private List<LinearRing> trace(int start, boolean[] traced) {
		final List<LinearRing> rings = new ArrayList<>();
		final List<Integer> path = new ArrayList<>(); // vertices
		final Map<Integer, Integer> position = new HashMap<>(); // vertex -> index in path
		int h = start;
		do {
			traced[h] = true;
			final int v = origin[h];
			final Integer i = position.get(v);
			if (i != null) { // been here before: split off the loop
				final List<Integer> loop = path.subList(i, path.size());
				rings.add(ring(loop));
				loop.forEach(position::remove);
				loop.clear();
			}
			position.put(v, path.size());
			path.add(v);
			// pivot about the end vertex, to the next boundary half-edge
			h = next(h);
			while (hasNeighbor(h)) {
				h = next(twin[h]);
			}
		} while (h != start);
		rings.add(ring(path));
		return rings;
	}

	private LinearRing ring(List<Integer> loop) {
		final Coordinate[] coords = new Coordinate[loop.size() + 1];
		for (int i = 0; i < coords.length; i++) {
			coords[i] = vertices[loop.get(i % loop.size())].copy();
		}
		return factory.createLinearRing(coords);
	}

	/** Limits (of relative size) above which triangles are considered outliers. */
	private final class Outliers {

		final double area;
		/** Edge length limit and median (dot patterns only). */
		final double length;
		final double medianLength;

		Outliers(int[] triangles) {
			final double[] areas = Arrays.stream(triangles).mapToDouble(t -> relativeArea[t]).toArray();
			final double mean = Arrays.stream(areas).average().orElse(0);
			final double variance = Arrays.stream(areas).map(a -> (a - mean) * (a - mean)).average().orElse(0);
			final boolean dots = mode == SamplingMode.DOT_PATTERN;
			// the margin prevents rounding error from being significant when areas are equal
			area = mean + (dots ? AREA_Z_DOT : AREA_Z_BOUNDARY) * Math.sqrt(variance) + 1e-6 * mean;
			if (dots) {
				final double[] lengths = new double[3 * triangles.length];
				for (int i = 0; i < lengths.length; i++) {
					lengths[i] = relativeLength[3 * triangles[i / 3] + i % 3];
				}
				final LengthScale scale = new LengthScale(lengths);
				length = scale.outlier;
				medianLength = scale.median;
			} else {
				length = medianLength = Double.NaN;
			}
		}
	}

	/**
	 * The typical length of a set of edges, and the length above which they're
	 * outliers: mean + 3σ, estimated via the median and median absolute deviation.
	 * The actual mean and deviation are inflated by the very edges being sought,
	 * which can hide them.
	 */
	private static final class LengthScale {

		final double median;
		final double outlier;

		LengthScale(double[] lengths) {
			Arrays.sort(lengths);
			median = percentile(lengths, 0.5);
			final double[] deviations = Arrays.stream(lengths).map(l -> Math.abs(l - median)).sorted().toArray();
			// evenly spaced points have almost no deviation, hence the lower bound
			outlier = Math.max(median + OVERSPAN_SIGMAS * 1.4826 * percentile(deviations, 0.5), EDGE_RATIO * median);
		}
	}

}
