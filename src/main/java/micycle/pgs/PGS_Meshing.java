package micycle.pgs;

import static micycle.pgs.PGS_Conversion.fromPShape;
import static micycle.pgs.PGS_Conversion.getChildren;
import static micycle.pgs.PGS_Conversion.toPShape;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import org.apache.commons.lang3.tuple.Pair;
import org.apache.commons.math3.random.RandomGenerator;
import org.jgrapht.alg.connectivity.ConnectivityInspector;
import org.jgrapht.alg.interfaces.MatchingAlgorithm;
import org.jgrapht.alg.matching.blossom.v5.KolmogorovWeightedMatching;
import org.jgrapht.alg.matching.blossom.v5.KolmogorovWeightedPerfectMatching;
import org.jgrapht.alg.matching.blossom.v5.ObjectiveSense;
import org.jgrapht.alg.util.NeighborCache;
import org.jgrapht.graph.DefaultEdge;
import org.jgrapht.graph.SimpleGraph;
import org.locationtech.jts.coverage.CoverageCleaner;
import org.locationtech.jts.coverage.CoverageSimplifier;
import org.locationtech.jts.coverage.CoverageValidator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.noding.SegmentString;
import org.locationtech.jts.operation.polygonize.Polygonizer;
import org.tinfour.common.IConstraint;
import org.tinfour.common.IIncrementalTin;
import org.tinfour.common.IQuadEdge;
import org.tinfour.common.SimpleTriangle;
import org.tinfour.common.Vertex;
import org.tinfour.utils.TriangleCollector;

import com.github.micycle1.geoblitz.EndpointSnapper;

import it.unimi.dsi.util.XoRoShiRo128PlusRandomGenerator;
import micycle.pgs.PGS_Conversion.PShapeData;
import micycle.pgs.color.Colors;
import micycle.pgs.commons.AreaMerge;
import micycle.pgs.commons.EdgePrunedFaces;
import micycle.pgs.commons.HodgeOptimizedTriangulation;
import micycle.pgs.commons.IncrementalTinDual;
import micycle.pgs.commons.PEdge;
import micycle.pgs.commons.PMesh;
import micycle.pgs.commons.SpiralQuadrangulation;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * Mesh generation and mesh processing utilities (excluding triangulation).
 *
 * <p>
 * This class contains algorithms that operate on mesh-like representations
 * derived from shapes (most commonly a Delaunay triangulation), producing
 * alternative adjacency structures (graphs/faces), quad meshes, and cleaned or
 * simplified meshes. In contrast to polygon-focused operations, these methods
 * work with <em>connectivity</em> (vertices/edges/faces) as a first-class
 * concern.
 *
 * <p>
 * Many methods expect an {@link IIncrementalTin} (a Delaunay TIN) or a
 * {@link PShape} that encodes a mesh (often a GROUP of faces/edges). A typical
 * workflow is:
 * <ol>
 * <li>Generate a triangulation via {@link PGS_Triangulation}.</li>
 * <li>Derive or transform connectivity (Gabriel / RNG / Urquhart / spanners /
 * duals).</li>
 * <li>Optionally quadrangulate, smooth, simplify, subdivide, or repair the
 * mesh.</li>
 * </ol>
 *
 * @author Michael Carleton
 * @since 1.2.0
 */
public class PGS_Meshing {

	private PGS_Meshing() {
	}

	/**
	 * Generates a shape consisting of polygonal faces of an <i>Urquhart graph</i>.
	 * An Urquhart graph is obtained by removing the longest edge from each triangle
	 * in a triangulation.
	 * <p>
	 * In practice this is a way to tessellate a shape into polygons (with the
	 * resulting tessellation being in between a
	 * {@link PGS_Triangulation#delaunayTriangulation(PShape) triangulation} and a
	 * {@link micycle.pgs.PGS_Processing#convexPartition(PShape) partition}).
	 * <p>
	 * Note that this method processes a Delaunay triangulation. Process a shape
	 * using
	 * {@link PGS_Triangulation#delaunayTriangulationMesh(PShape, Collection, boolean, int, boolean)
	 * delaunayTriangulationMesh()} first and then feed it to this method.
	 * <p>
	 * The <i>Urquhart graph</i> is a good approximation to the
	 * {@link #relativeNeighborFaces(IIncrementalTin, boolean) <i>relative
	 * neighborhood</i>} graph (having only about 2% additional edges).
	 * 
	 * @param triangulation     a triangulation mesh
	 * @param preservePerimeter whether to retain/preserve edges on the perimeter
	 *                          even if they should be removed according to the
	 *                          urquhart condition
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 1.1.0
	 * @see #gabrielFaces(IIncrementalTin, boolean)
	 */
	public static PShape urquhartFaces(final IIncrementalTin triangulation, final boolean preservePerimeter) {
		return EdgePrunedFaces.urquhartFaces(triangulation, preservePerimeter);
	}

	/**
	 * Generates a shape consisting of polygonal faces of a <i>Gabriel graph</i>. A
	 * Gabriel graph is obtained by removing each edge E from a triangulation if a
	 * vertex lies within a circle of diameter = length(E), centered on the midpoint
	 * of E.
	 * <p>
	 * In practice this is a way to tessellate a shape into polygons (with the
	 * resulting tessellation being reminiscent of shattering the shape as if it
	 * were glass).
	 * <p>
	 * Note that this method processes a Delaunay triangulation. Process a shape
	 * using
	 * {@link PGS_Triangulation#delaunayTriangulationMesh(PShape, Collection, boolean, int, boolean)
	 * delaunayTriangulationMesh()} first and then feed it to this method.
	 * 
	 * @param triangulation     a triangulation mesh
	 * @param preservePerimeter whether to retain/preserve edges on the perimeter
	 *                          even if they should be removed according to the
	 *                          gabriel condition
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 1.1.0
	 * @see #urquhartFaces(IIncrementalTin, boolean)
	 */
	public static PShape gabrielFaces(final IIncrementalTin triangulation, final boolean preservePerimeter) {
		return EdgePrunedFaces.gabrielFaces(triangulation, preservePerimeter);
	}

	/**
	 * Generates a shape consisting of polygonal faces of a <i>Relative neighborhood
	 * graph</i> (RNG).
	 * <p>
	 * An RNG is obtained by removing each edge E from a triangulation if any vertex
	 * is nearer to both vertices of E than the length of E.
	 * <p>
	 * The RNG is a subgraph of the {@link #urquhartFaces(IIncrementalTin, boolean)
	 * urquhart} graph, having only slightly fewer edges.
	 * 
	 * @param triangulation     a triangulation mesh
	 * @param preservePerimeter whether to retain/preserve edges on the perimeter
	 *                          even if they should be removed according to the
	 *                          relative neighbor condition
	 * @since 1.3.0
	 */
	public static PShape relativeNeighborFaces(final IIncrementalTin triangulation, final boolean preservePerimeter) {
		return EdgePrunedFaces.relativeNeighborFaces(triangulation, preservePerimeter);
	}

	/**
	 * Generates a shape consisting of polygonal faces formed by edges returned by a
	 * greedy sparse spanner applied to a triangulation.
	 * 
	 * @param triangulation     a triangulation mesh
	 * @param k                 the order of the spanner. Should be at least 2
	 *                          (smaller values are treated as 2). Higher numbers
	 *                          collapse more edges resulting in larger faces, until
	 *                          a single face remains
	 * @param preservePerimeter whether to retain/preserve edges on the perimeter
	 *                          even if they should be removed according to the
	 *                          spanner condition
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 1.3.0
	 */
	public static PShape spannerFaces(final IIncrementalTin triangulation, int k, final boolean preservePerimeter) {
		return EdgePrunedFaces.spannerFaces(triangulation, k, preservePerimeter);
	}

	/**
	 * Generates a (mesh-like) shape consisting of polygonal faces of the dual graph
	 * of the given triangulation.
	 * <p>
	 * In practice, the resulting dual mesh has hexagonal-like cells.
	 * <p>
	 * Note that this method processes a Delaunay triangulation. Process a shape
	 * using
	 * {@link PGS_Triangulation#delaunayTriangulationMesh(PShape, Collection, boolean, int, boolean)
	 * delaunayTriangulationMesh()} first and then feed it to this method.
	 * <p>
	 * If the input has been generated from a PShape, consider generating the
	 * triangulation with <code>refinements > 1</code> for better dual mesh results.
	 * 
	 * @param triangulation a triangulation mesh
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 1.2.0
	 * @see #hotFaces(IIncrementalTin, int)
	 */
	public static PShape dualFaces(final IIncrementalTin triangulation) {
		final IncrementalTinDual dual = new IncrementalTinDual(triangulation);
		final PShape dualMesh = dual.getMesh();
		PGS_Conversion.setAllFillColor(dualMesh, Colors.WHITE);
		PGS_Conversion.setAllStrokeColor(dualMesh, Colors.PINK, 2);
		return dualMesh;
	}

	/**
	 * Generates a mesh of polygonal faces that are the optimised dual of the given
	 * triangulation, using <i>Hodge-Optimized Triangulations</i> (HOT), with up to
	 * 30 optimisation iterations.
	 * <p>
	 * Unlike those of {@link #dualFaces(IIncrementalTin) dualFaces()} (which joins
	 * triangle centroids), the faces cover the whole triangulation, right up to its
	 * perimeter, and their edges are perpendicular to the triangulation edges they
	 * cross.
	 * 
	 * @param triangulation a triangulation mesh
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 2.3
	 * @see #hotFaces(IIncrementalTin, int)
	 */
	public static PShape hotFaces(final IIncrementalTin triangulation) {
		return hotFaces(triangulation, 30);
	}

	/**
	 * Generates a mesh of polygonal faces that are the optimised dual of the given
	 * triangulation, using <i>Hodge-Optimized Triangulations</i> (HOT).
	 * <p>
	 * Unlike those of {@link #dualFaces(IIncrementalTin) dualFaces()} (which joins
	 * triangle centroids), the faces cover the whole triangulation, right up to its
	 * perimeter, and their edges are perpendicular to the triangulation edges they
	 * cross.
	 * <p>
	 * Each vertex of the triangulation is given a weight, and has one face (its
	 * cell in the {@link PGS_Voronoi#powerDiagram(Collection) power diagram}). The
	 * weights are optimised to draw each face vertex towards the centre of its
	 * triangle, which lengthens the very short edges that Voronoi cells often have.
	 * <p>
	 * The positions and connectivity of the triangulation are preserved (though
	 * line constraints in its interior may be crossed by faces), so the regularity
	 * of the faces is limited by that of the triangulation. To have vertices move
	 * too, use {@link #hotFaces(Collection, int)} or
	 * {@link #hotFaces(PShape, int, int)}.
	 * 
	 * @param triangulation a triangulation mesh. It is not modified
	 * @param iterations    maximum number of optimisation iterations. Typically
	 *                      10-50; 0 gives the ordinary Voronoi dual
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 2.3
	 * @see #dualFaces(IIncrementalTin)
	 */
	public static PShape hotFaces(final IIncrementalTin triangulation, final int iterations) {
		return styleFaces(HodgeOptimizedTriangulation.fromTin(triangulation, iterations));
	}

	/**
	 * Generates a mesh of well-shaped polygonal faces from a collection of points,
	 * using a barrier-based variant of <i>Hodge-Optimized Triangulations</i> (HOT).
	 * <p>
	 * The points are first spread out a little, then their positions and weights are
	 * optimised together. The resulting faces are mostly hexagon-like with few short
	 * edges, and cover the convex hull of the original points. Faces are smaller
	 * where the points were denser, though less so than originally. Points at sharp
	 * corners of the hull do not move, while others on (or very near to) the hull
	 * slide along it.
	 * <p>
	 * Unlike {@link #dualFaces(IIncrementalTin) dualFaces()}, which takes a fixed
	 * triangulation, points may move, which gives much more regular faces.
	 * 
	 * @param points     initial points; one per face. They are not modified
	 * @param iterations maximum number of optimisation iterations. Typically 10-50
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 2.3
	 * @see #hotFaces(PShape, int, int)
	 */
	public static PShape hotFaces(final Collection<PVector> points, final int iterations) {
		return styleFaces(HodgeOptimizedTriangulation.fromPoints(points, iterations));
	}

	/**
	 * Fills a shape with a mesh of well-shaped polygonal faces, using a
	 * barrier-based variant of <i>Hodge-Optimized Triangulations</i> (HOT).
	 * <p>
	 * The faces are mostly hexagons, of similar size and with few short edges.
	 * Those along the boundary of the shape are cut in half by it, and are centred
	 * on it.
	 * <p>
	 * Compared to triangulating the shape and using
	 * {@link #dualFaces(IIncrementalTin) dualFaces()}, the faces are much more
	 * regular, and fill the shape right up to its boundary.
	 * 
	 * @param shape      a polygonal shape; it may have holes
	 * @param nPoints    number of points to generate, each of which has a face. The
	 *                   number of faces may differ slightly: sharp corners of the
	 *                   shape always have a point, and faces may be split where the
	 *                   shape is narrow
	 * @param iterations maximum number of optimisation iterations. Typically 10-50
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 2.3
	 * @see #hotFaces(PShape, int, int, long)
	 */
	public static PShape hotFaces(final PShape shape, final int nPoints, final int iterations) {
		return hotFaces(shape, nPoints, iterations, System.nanoTime());
	}

	/**
	 * Fills a shape with a mesh of well-shaped polygonal faces, using a
	 * barrier-based variant of <i>Hodge-Optimized Triangulations</i> (HOT), with a
	 * given random seed.
	 * <p>
	 * The faces are mostly hexagons, of similar size and with few short edges.
	 * Those along the boundary of the shape are cut in half by it, and are centred
	 * on it.
	 * <p>
	 * Compared to triangulating the shape and using
	 * {@link #dualFaces(IIncrementalTin) dualFaces()}, the faces are much more
	 * regular, and fill the shape right up to its boundary.
	 * 
	 * @param shape      a polygonal shape; it may have holes
	 * @param nPoints    number of points to generate, each of which has a face. The
	 *                   number of faces may differ slightly: sharp corners of the
	 *                   shape always have a point, and faces may be split where the
	 *                   shape is narrow
	 * @param iterations maximum number of optimisation iterations. Typically 10-50
	 * @param seed       random seed
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 2.3
	 * @see #hotFaces(PShape, int, int)
	 */
	public static PShape hotFaces(final PShape shape, final int nPoints, final int iterations, final long seed) {
		return styleFaces(HodgeOptimizedTriangulation.fromPolygon(shape, nPoints, iterations, seed));
	}

	private static PShape styleFaces(final PShape mesh) {
		PGS_Conversion.setAllFillColor(mesh, Colors.WHITE);
		PGS_Conversion.setAllStrokeColor(mesh, Colors.PINK, 2);
		return mesh;
	}

	/**
	 * Produces a quadrangulation from a triangulation, by splitting each triangle
	 * into three quadrangles (using the <i>Catmull and Clark</i> technique). A
	 * quadrangulation is a mesh where every face is a quadrangle.
	 * <p>
	 * Since this method employs a very simple technique to produce a
	 * quadrangulation, the result is poor-quality, containing many helix-like
	 * structures (it's not at all "regular").
	 * <p>
	 * Note that this method processes a Delaunay triangulation. Process a shape
	 * using
	 * {@link PGS_Triangulation#delaunayTriangulationMesh(PShape, Collection, boolean, int, boolean)
	 * delaunayTriangulationMesh()} first and then feed it to this method.
	 * 
	 * @param triangulation a triangulation mesh
	 * @return a GROUP PShape, where each child shape is one quadrangle
	 * @since 1.2.0
	 */
	public static PShape splitQuadrangulation(final IIncrementalTin triangulation) {
		// https://www.cs.mcgill.ca/~cs507/projects/1998/rachelp/welcome.html
		final PShape quads = new PShape(PConstants.GROUP);

		/*-
		 * 1. Insert a Steiner point along the interior of every edge of each 
		 * triangle.
		 * 2. Insert an extra Steiner point in the interior of each triangle.
		 * 3. Connect the Steiner point inside each triangle to the Steiner points on the
		 * edges of that triangle.
		 * Each triangle is converted into three quadrangles.
		 */
		final boolean unconstrained = triangulation.getConstraints().isEmpty();

		TriangleCollector.visitSimpleTriangles(triangulation, t -> {
			final IConstraint constraint = t.getContainingRegion();
			if (unconstrained || (constraint != null && constraint.definesConstrainedRegion())) {
				final PVector p1 = PGS_Triangulation.toPVector(t.getVertexA());
				final PVector p2 = PGS_Triangulation.toPVector(t.getVertexB());
				final PVector p3 = PGS_Triangulation.toPVector(t.getVertexC());
				final PVector sA = PVector.add(p1, p2).div(2); // steiner point p1-p2
				final PVector sB = PVector.add(p2, p3).div(2); // steiner point p2-p3
				final PVector sC = PVector.add(p3, p1).div(2); // steiner point p3-p1

				// compute ?barycenter? of triangle = interior steiner point
				final PVector cSeg = PVector.add(sA, sB).div(2);
				final PVector sI = PVector.add(cSeg, sC).div(2); // interior steiner point

				// anti-clockwise, starting at original vertex
				quads.addChild(PGS_Conversion.fromPVector(p1, sC, sI, sA, p1));
				quads.addChild(PGS_Conversion.fromPVector(p2, sA, sI, sB, p2));
				quads.addChild(PGS_Conversion.fromPVector(p3, sB, sI, sC, p3));
			}
		});

		/*-
		 * Now ideally "regularize" the mesh using techniques explored here:
		 * Towards Fully Regular Quad Mesh Generation - 
		 * https://acdl.mit.edu/ESP/Publications/AIAApaper2019-1988.pdf
		 * A REGULARIZATION APPROACH FOR AUTOMATIC QUAD MESH GENERATION - 
		 * https://acdl.mit.edu/ESP/Publications/IMR28.pdf
		 */

		PGS_Conversion.setAllFillColor(quads, Colors.WHITE);
		PGS_Conversion.setAllStrokeColor(quads, Colors.PINK, 2);

		return quads;
	}

	/**
	 * Generates a quadrangulation from a triangulation by selectively removing (or
	 * "collapsing") the edges shared by neighboring triangles (via edge coloring).
	 * <p>
	 * This method may be slow on large inputs (as measured by vertex count), owing
	 * to the graph coloring it performs.
	 * 
	 * @param triangulation     a triangulation mesh
	 * @param preservePerimeter whether to preserve the perimeter of the input
	 *                          triangulation; when true, retains edges that lie on
	 *                          the perimeter of the triangulation mesh that would
	 *                          have otherwise been removed (this results in some
	 *                          triangles being included in the output).
	 * @return a GROUP PShape, where each child shape is one quadrangle
	 * @since 1.2.0
	 * @see #matchingQuadrangulation(IIncrementalTin) matchingQuadrangulation() -- a
	 *      similar approach, but faster
	 */
	public static PShape edgeCollapseQuadrangulation(final IIncrementalTin triangulation, final boolean preservePerimeter) {
		return EdgePrunedFaces.edgeCollapseQuadrangulation(triangulation, preservePerimeter);
	}

	/**
	 * Generates a quadrangulation from a triangulation by "inverting" triangles
	 * (for each triangle, create edges joining its centroid to each of its
	 * vertices).
	 * <p>
	 * This approach tends to create a denser quad mesh than
	 * {@link #edgeCollapseQuadrangulation(IIncrementalTin, boolean)
	 * <code>edgeCollapseQuadrangulation()</code>} on the same input.
	 * 
	 * @param tin               a triangulation mesh
	 * @param preservePerimeter whether to preserve the perimeter of the input
	 *                          triangulation; when true, retains edges that lie on
	 *                          the perimeter of the triangulation mesh that would
	 *                          have otherwise been removed (this results in some
	 *                          triangles being included in the output).
	 * @return a GROUP PShape, where each child shape is one quadrangle
	 * @since 1.2.0
	 */
	public static PShape centroidQuadrangulation(final IIncrementalTin tin, final boolean preservePerimeter) {
		final boolean unconstrained = tin.getConstraints().isEmpty();
		final var gf = PGS.GEOM_FACTORY;

		// Collect accepted triangles: centroids + base-edge adjacency
		final List<double[]> centroids = new ArrayList<>();
		final Map<IQuadEdge, int[]> edgeAdj = new IdentityHashMap<>();

		TriangleCollector.visitSimpleTriangles(tin, t -> {
			final IConstraint c = t.getContainingRegion();
			if (!(unconstrained || (c != null && c.definesConstrainedRegion()))) {
				return;
			}

			final int tid = centroids.size();
			centroids.add(new double[] { (t.getVertexA().x + t.getVertexB().x + t.getVertexC().x) / 3.0,
					(t.getVertexA().y + t.getVertexB().y + t.getVertexC().y) / 3.0 });

			addAdj(edgeAdj, t.getEdgeA().getBaseReference(), tid);
			addAdj(edgeAdj, t.getEdgeB().getBaseReference(), tid);
			addAdj(edgeAdj, t.getEdgeC().getBaseReference(), tid);
		});

		if (centroids.isEmpty()) {
			return new PShape();
		}

		final List<PShape> out = new ArrayList<>();
		for (Map.Entry<IQuadEdge, int[]> en : edgeAdj.entrySet()) {
			final IQuadEdge e = en.getKey();
			final int[] inc = en.getValue();
			final Vertex A = e.getA(), B = e.getB();

			if (inc[0] >= 0 && inc[1] >= 0) {
				// Interior edge -> quad [A, c0, B, c1, A]
				final double[] c0 = centroids.get(inc[0]);
				final double[] c1 = centroids.get(inc[1]);
				final Coordinate[] ring = new Coordinate[] { new Coordinate(A.x, A.y), new Coordinate(c0[0], c0[1]), new Coordinate(B.x, B.y),
						new Coordinate(c1[0], c1[1]), new Coordinate(A.x, A.y) };
				out.add(PGS_Conversion.toPShape(gf.createPolygon(ring)));
			} else if (preservePerimeter) {
				// Boundary edge -> triangle [A, c, B, A]
				final int tid = inc[0] >= 0 ? inc[0] : inc[1];
				final double[] c = centroids.get(tid);
				final Coordinate[] tri = new Coordinate[] { new Coordinate(A.x, A.y), new Coordinate(c[0], c[1]), new Coordinate(B.x, B.y),
						new Coordinate(A.x, A.y) };
				out.add(PGS_Conversion.toPShape(gf.createPolygon(tri)));
			}
		}

		final PShape quads = PGS_Conversion.flatten(out);
		return quads;
	}

	private static void addAdj(Map<IQuadEdge, int[]> adj, IQuadEdge base, int tid) {
		int[] a = adj.get(base);
		if (a == null) {
			a = new int[] { -1, -1 };
			adj.put(base, a);
		}
		if (a[0] < 0) {
			a[0] = tid;
		} else {
			a[1] = tid;
		}
	}

	/**
	 * Converts a triangulation into a quadrangulation, by pairing up ("matching")
	 * triangles and merging them into quads. (This is the first step of the
	 * <i>Blossom-Quad algorithm</i>.)
	 * <p>
	 * The method tries to maximise the quality of the quads of the output, meaning
	 * it aims to create quadrilaterals that are as regular and well-shaped
	 * (square-like) as possible.
	 * <p>
	 * Sometimes, it’s not possible to pair all triangles perfectly (such as when
	 * there is not an even number of triangles). In those cases, the result will
	 * include some leftover triangles along with the quads.
	 * <p>
	 * This method follows a similar principle to
	 * {@link #edgeCollapseQuadrangulation(IIncrementalTin, boolean)
	 * edgeCollapseQuadrangulation()}, but instead of using graph coloring to
	 * identify triangle pairs, it uses the Kolmogorov algorithm to find pairings.
	 *
	 * @param triangulation The input mesh made of triangles. This is the starting
	 *                      point for creating the quadrangulation.
	 * @return A GROUP PShape made of quadrilaterals (and possibly some triangles if
	 *         pairing wasn’t perfect).
	 *
	 * @since 2.1
	 */
	public static PShape matchingQuadrangulation(final IIncrementalTin triangulation) {
		var g = PGS_Triangulation.toDualGraph(triangulation);
		MatchingAlgorithm<SimpleTriangle, DefaultEdge> m;

		/*
		 * A perfect matching is not always possible, so fall back to regular matching.
		 * When this happens not all edges can be collapsed, so the output will contain
		 * some triangles alongside the quads.
		 */
		try {
			m = new KolmogorovWeightedPerfectMatching<>(g, ObjectiveSense.MAXIMIZE);
			m.getMatching();
		} catch (Exception e2) {
			m = new KolmogorovWeightedMatching<>(g, ObjectiveSense.MAXIMIZE);
		}
		var collapsedEdges = m.getMatching().getEdges();

		Set<SimpleTriangle> seen = new HashSet<>(g.vertexSet());
		var quads = collapsedEdges.stream().map(e -> {
			var t1 = g.getEdgeSource(e);
			var f1 = triToPShape(t1);
			var t2 = g.getEdgeTarget(e);
			var f2 = triToPShape(t2);

			seen.remove(t1);
			seen.remove(t2);
			// unionMesh() doesn't round coordinates, so quads conform with leftover triangles
			var quad = PGS_ShapeBoolean.unionMesh(Arrays.asList(f1, f2));
			return quad;
		}).collect(Collectors.toList()); // modifiable list

		// include uncollapsed triangles (if any)
		seen.forEach(t -> {
			quads.add(triToPShape(t));
		});

		// sort faces so that output is structurally deterministic
		return PGS_Optimisation.centroidSortFaces(PGS_Conversion.flatten(quads));
	}

	/**
	 * Produces a quadrangulation from a point set. The resulting quadrangulation
	 * has a characteristic spiral pattern.
	 * 
	 * @param points
	 * @return a GROUP PShape where each child shape is a single face
	 * @since 1.2.0
	 */
	public static PShape spiralQuadrangulation(Collection<PVector> points) {
		SpiralQuadrangulation sq = new SpiralQuadrangulation(points);
		return PGS.polygonizeNodedEdges(sq.getQuadrangulationEdges());
	}

	/**
	 * Transforms a non-conforming mesh shape into a <i>conforming mesh</i> by
	 * performing a "noding" operation. "noding" refers to the process of splitting
	 * edges into two at points where they intersect or touch another edge. It is a
	 * way of ensuring consistency and accuracy in the spatial topology of the mesh.
	 * 
	 * @param shape a GROUP PShape which represents a mesh-like shape, but one that
	 *              isn't conforming (i.e. adjacent edges do not necessarily have
	 *              identical start and end coordinates)
	 * @return the input shape, having been noded and polygonized
	 * @since <code>public</code> since 1.4.0
	 */
	public static PShape nodeNonMesh(PShape shape) {
		final List<SegmentString> segmentStrings = new ArrayList<>(shape.getChildCount() * 3);

		PGS_Processing.apply(shape, face -> {
			for (int i = 0; i < face.getVertexCount(); i++) {
				final PVector a = face.getVertex(i);
				final PVector b = face.getVertex((i + 1) % face.getVertexCount());
				if (!a.equals(b)) {
					segmentStrings.add(PGS.createSegmentString(a, b));
				}
			}
		});
		return PGS.polygonizeSegments(segmentStrings, true);
//		return PGS.polygonizeSegments(SegmentStringUtil.extractSegmentStrings(fromPShape(shape)), true);
	}

	/**
	 * Randomly merges together / dissolves adjacent faces of a mesh.
	 * <p>
	 * The procedure randomly assigns a integer ID to each face and then groups of
	 * mutually adjacent faces that share an ID (i.e. belong to the same group) are
	 * merged into one.
	 * 
	 * @param mesh     the conforming mesh shape to perform the operation on
	 * @param nClasses the number of classes to assign to mesh faces; fewer classes
	 *                 means adjacent faces are more likely to share a class and be
	 *                 merged.
	 * @param seed     the seed for the random number generator
	 * @return a new GROUP PShape representing the result of the operation
	 * @since 1.4.0
	 */
	public static PShape stochasticMerge(PShape mesh, int nClasses, long seed) {
		if (nClasses < 2) {
			return PGS_ShapeBoolean.unionMesh(mesh);
		}
		final RandomGenerator random = new XoRoShiRo128PlusRandomGenerator(seed);
		SimpleGraph<PShape, DefaultEdge> graph = PGS_Conversion.toDualGraph(mesh);
		Map<PShape, Integer> classes = new HashMap<>();
		graph.vertexSet().forEach(v -> classes.put(v, random.nextInt(Math.max(nClasses, 1))));

		/*
		 * Handle and reassign "island" faces: faces with a different class from all of
		 * their neighboring faces.
		 */
		NeighborCache<PShape, DefaultEdge> cache = new NeighborCache<>(graph);
		graph.vertexSet().forEach(face -> {
			final int faceClass = classes.get(face);
			List<PShape> neighbours = cache.neighborListOf(face);
			if (neighbours.isEmpty()) {
				// this face is disconnected (the graph has sub-graphs)
				return;
			}
			// quick test using first neighbour
			final int neighbourClass = classes.get(neighbours.get(0));
			if (faceClass == neighbourClass) {
				return; // certainly not an island
			}
			// more thorough test
			neighbours.removeIf(n -> classes.get(n) == neighbourClass);
			if (neighbours.isEmpty()) {
				classes.put(face, neighbourClass); // reassign face class
			}
		});

		List<DefaultEdge> toRemove = new ArrayList<>();
		graph.edgeSet().forEach(e -> {
			PShape a = graph.getEdgeSource(e);
			PShape b = graph.getEdgeTarget(e);
			if (!classes.get(a).equals(classes.get(b))) {
				toRemove.add(e);
			}
		});
		graph.removeAllEdges(toRemove);
		ConnectivityInspector<PShape, DefaultEdge> ci = new ConnectivityInspector<>(graph);

		List<PShape> blobs = ci.connectedSets().stream().map(group -> {
			var blob = PGS_ShapeBoolean.unionMesh(PGS_Conversion.flatten(group));
			return PGS_Processing.normalise(blob); // ensure constant vertex order
		}).toList();

		return applyOriginalStyling(PGS_Conversion.flatten(blobs), mesh);
	}

	/**
	 * Smoothes a mesh via iterative weighted <i>Laplacian smoothing</i>. The
	 * general effect of which is mesh faces become more uniform in size and shape
	 * (isotropic).
	 * <p>
	 * In Laplacian smoothing, vertices are replaced with the (weighted) average of
	 * the positions of their adjacent vertices; it is computationally inexpensive
	 * and fairly effective (faces become more isotropic), but it does not guarantee
	 * improvement in element quality.
	 * <p>
	 * Meshes with more faces take more iterations to converge to stable point.
	 * Meshes with highly convex faces may result in issues.
	 * 
	 * @param mesh              a GROUP PShape where each child shape is a single
	 *                          face comprising a conforming mesh
	 * @param iterations        number of smoothing passes to perform. Most meshes
	 *                          will converge very well by around 50-100 passes.
	 * @param preservePerimeter boolean flag to exclude the boundary vertices from
	 *                          being smoothed (thus preserving the mesh perimeter).
	 *                          Generally this should be set to true, otherwise the
	 *                          mesh will shrink as it is smoothed.
	 * @return The smoothed mesh. Input face styling is preserved.
	 * @since 1.4.0
	 */
	public static PShape smoothMesh(PShape mesh, int iterations, boolean preservePerimeter) {
		// TODO smooth with enum for smoothing?
		PMesh m = new PMesh(mesh);
		for (int i = 0; i < iterations; i++) {
			m.smoothTaubin(0.25, -0.251, preservePerimeter);
			// m.smoothHC(0.33, 0.33, 0.33, preservePerimeter);
			// m.smoothCotanWeighted(preservePerimeter);
		}
		return m.getMesh();
	}

	/**
	 * Smoothes a mesh via iterative weighted <i>Laplacian smoothing</i>. The
	 * general effect of which is mesh faces become more uniform in size and shape
	 * (isotropic).
	 * <p>
	 * This particular method iteratively smoothes the mesh until the displacement
	 * value of the most displaced vertex in the prior iteration is less than
	 * <code>displacementCutoff</code>.
	 * <p>
	 * In Laplacian smoothing, vertices are replaced with the (weighted) average of
	 * the positions of their adjacent vertices; it is computationally inexpensive
	 * and fairly effective (faces become more isotropic), but it does not guarantee
	 * improvement in element quality.
	 * <p>
	 * Meshes with more faces take more iterations to converge to stable point.
	 * Meshes with highly convex faces may result in issues.
	 * 
	 * @param mesh               a GROUP PShape where each child shape is a single
	 *                           face comprising a conforming mesh.
	 * @param displacementCutoff the displacement threshold of the most displaced
	 *                           vertex in a single iteration to stop the iterative
	 *                           smoothing.
	 * @param preservePerimeter  boolean flag to exclude the boundary vertices from
	 *                           being smoothed (thus preserving the mesh
	 *                           perimeter). Generally this should be set to true,
	 *                           otherwise the mesh will shrink as it is smoothed.
	 * @return The smoothed mesh. Input face styling is preserved.
	 * @since 1.4.0
	 */
	public static PShape smoothMesh(PShape mesh, double displacementCutoff, boolean preservePerimeter) {
		displacementCutoff = Math.max(displacementCutoff, 1e-3);
		PMesh m = new PMesh(mesh);

		int iteration = 0;
		int maxIterations = 10000;
		double displacement;
		do {
			displacement = m.smoothTaubin(0.25, -0.251, preservePerimeter);
		} while (displacement > displacementCutoff && iteration++ < maxIterations);
		return m.getMesh();
	}

	/**
	 * Simplifies the boundaries of the faces in a mesh while preserving the
	 * original mesh topology.
	 * 
	 * @param mesh              GROUP shape comprising the faces of a conforming
	 *                          mesh
	 * @param tolerance         the simplification tolerance for area-based
	 *                          simplification. Roughly equal to the maximum
	 *                          distance by which a simplified line can change from
	 *                          the original.
	 * @param preservePerimeter whether to only simplify inner-boundaries and
	 *                          leaving outer boundary edges unchanged.
	 * @return GROUP shape comprising the simplified mesh faces
	 * @since 1.4.0
	 */
	public static PShape simplifyMesh(PShape mesh, double tolerance, boolean preservePerimeter) {
		Geometry[] geometries = PGS_Processing.forEachShape(mesh, PGS_Conversion::fromPShape).toArray(Geometry[]::new);
		CoverageSimplifier simplifier = new CoverageSimplifier(geometries);
		Geometry[] output;
		if (preservePerimeter) {
			output = CoverageSimplifier.simplifyInner(geometries, tolerance);
		} else {
			output = simplifier.simplify(tolerance);
		}
		return applyOriginalStyling(PGS_Conversion.toPShape(Arrays.asList(output)), mesh);
	}

	/**
	 * Subdivides the faces of a mesh using the Catmull-Clark split approach,
	 * wherein each face is divided into N parts, where N is the number of vertices
	 * in the shape. Each edge is split according to <code>edgeSplitRatio</code> and
	 * connected to the face centroid.
	 * <p>
	 * This subdivision method is most effective on meshes whose faces are convex
	 * and have a low vertex count (i.e., less than 6), where edge division points
	 * correspond between adjacent faces.
	 * <p>
	 * <b>Note</b>: This method may fail on meshes with highly concave faces because
	 * centroid-vertex visibility is not guaranteed.
	 * 
	 * @param mesh           The mesh containing faces to subdivide.
	 * @param edgeSplitRatio The distance ratio [0...1] along each edge where the
	 *                       faces are subdivided. A value of 0.5 is mid-edge
	 *                       division (recommended value for a simple subdivision).
	 * @return A new GROUP PShape representing the subdivided mesh.
	 * @since 1.4.0
	 */
	public static PShape subdivideMesh(PShape mesh, double edgeSplitRatio) {
		double modEdgeSplitRatio = edgeSplitRatio % 1;

		return getChildren(mesh).parallelStream().<PShape>flatMap(face -> {
			List<PVector> vertices = PGS_Conversion.toPVector(face);
			List<PVector> midPoints = new ArrayList<>();
			PVector centroid = new PVector();

			// Calculate midpoints and centroid
			for (int i = 0; i < vertices.size(); i++) {
				PVector a = vertices.get(i);
				PVector b = vertices.get((i + 1) % vertices.size());
				midPoints.add(PVector.lerp(a, b, (float) modEdgeSplitRatio));
				centroid.add(a);
			}
			centroid.div(vertices.size());

			// Generate and yield new faces
			return IntStream.range(0, vertices.size()).mapToObj(i -> {
				PVector a = vertices.get(i);
				PVector b = midPoints.get(i);
				PVector c = centroid.copy();
				PVector d = midPoints.get(i - 1 < 0 ? vertices.size() - 1 : i - 1);
				return PGS_Conversion.fromPVector(a, b, c, d, a);
			});
		}).collect(Collectors.collectingAndThen(Collectors.toList(), PGS_Conversion::flatten));
	}

	/**
	 * Extracts all inner edges from a mesh. Inner edges consist only of edges that
	 * are shared by adjacent faces, and not edges comprising the mesh boundary nor
	 * edges comprising holes within faces.
	 * 
	 * @param mesh The conforming mesh shape to extract inner edges from.
	 * @return A shape representing the linework of inner mesh edges.
	 * @since 1.4.0
	 */
	public static PShape extractInnerEdges(PShape mesh) {
		List<PEdge> edges = PGS_SegmentSet.fromPShape(mesh);
		Set<PEdge> seenEdges = new HashSet<>(edges.size());
		Set<PEdge> innerEdges = new HashSet<>();

		for (PEdge edge : edges) {
			if (!seenEdges.add(edge)) { // add() returns false if edge is already present
				innerEdges.add(edge);
			}
		}

		return PGS_SegmentSet.toPShape(new ArrayList<>(innerEdges));
	}

	/**
	 * Extracts the inner vertices from a mesh. Inner vertices are defined as
	 * vertices that are not part of the perimeter (nor holes) of the mesh.
	 * 
	 * @param mesh The mesh shape to extract inner vertices from.
	 * @return A PShape object containing only the inner vertices of the original
	 *         mesh.
	 * @since 2.0
	 */
	public static List<PVector> extractInnerVertices(PShape mesh) {
		List<PVector> allVertices = PGS_Conversion.toPVector(mesh);
		Set<PVector> perimeterVertices = new HashSet<>(PGS_Conversion.toPVector(PGS_ShapeBoolean.unionMesh(mesh)));

		// Create a new list of only those vertices not in the perimeter.
		return allVertices.stream().filter(vertex -> !perimeterVertices.contains(vertex)).collect(Collectors.toList());
	}

	/**
	 * Extracts inner edges and vertices of a mesh. Faster than calling both
	 * extractInnerVertices() and extractInnerEdges() in tandem.
	 */
	static Pair<List<PEdge>, List<PVector>> extractInnerEdgesAndVertices(PShape mesh) {
		// 1) Get all (undirected) edges
		List<PEdge> edges = PGS_SegmentSet.fromPShape(mesh);
		int n = edges.size();

		// 2) Classify edges:
		// - 'single' holds edges seen exactly once so far
		// - 'inner' holds edges seen ≥2 times
		// Using a LinkedHashSet for 'inner' preserves insertion order (if you care)
		Set<PEdge> single = new HashSet<>((int) (n / 0.75f) + 1);
		Set<PEdge> inner = new HashSet<>((int) (n / 0.75f) + 1);

		for (PEdge e : edges) {
			if (single.contains(e)) {
				// second time we see it → move to inner
				single.remove(e);
				inner.add(e);
			} else if (!inner.contains(e)) {
				// first time → keep in single
				single.add(e);
			}
			// otherwise: already in 'inner', do nothing
		}

		// 3) Collect boundary vertices from the edges that remained 'single'
		Set<PVector> boundary = new HashSet<>(single.size() * 2);
		for (PEdge e : single) {
			boundary.add(e.a);
			boundary.add(e.b);
		}

		// 4) Finally, collect inner‐vertices from the 'inner' edges
		// but only those not in 'boundary' and avoid duplicates
		List<PVector> innerVerts = new ArrayList<>();
		Set<PVector> seenVertices = new HashSet<>();
		for (PEdge e : inner) {
			PVector a = e.a, b = e.b;
			if (!boundary.contains(a) && seenVertices.add(a)) {
				innerVerts.add(a);
			}
			if (!boundary.contains(b) && seenVertices.add(b)) {
				innerVerts.add(b);
			}
		}

		// 5) Return!
		return Pair.of(new ArrayList<>(inner), innerVerts);
	}

	/**
	 * Convenience overload of {@link #fixBrokenFaces(PShape, double, boolean)} that
	 * performs endpoint-only snapping within {@code tolerance} and then polygonises
	 * the result ({@code polygonise = true}).
	 *
	 * @param coverage  input coverage as a {@link PShape}; may include polygons and
	 *                  broken boundary lines
	 * @param tolerance maximum distance within which endpoints may be
	 *                  clustered/snapped
	 * @return a flattened {@link PShape} containing polygonal faces, and any
	 *         remaining linework
	 * @see #fixBrokenFaces(PShape, double, boolean)
	 * @since 2.2
	 */
	public static PShape fixBrokenFaces(PShape coverage, double tolerance) {
		return fixBrokenFaces(coverage, tolerance, true);
	}

	/**
	 * Repairs broken faces in near-coverage linework using endpoint-only snapping,
	 * then polygonises the result.
	 * <p>
	 * Targets face-level defects in a line arrangement that is intended to form a
	 * valid coverage but doesn’t quite join exactly (e.g., near-misses, tiny
	 * endpoint gaps, unclosed rings). It performs endpoint-only snapping within
	 * {@code tolerance} and then polygonises the result.
	 * </p>
	 * <ul>
	 * <li>Performs Endpoint-only snapping (not general vertex snapping):
	 * <ul>
	 * <li>Only line endpoints move; interior vertices are not adjusted, and polygon
	 * vertices are never moved.</li>
	 * <li>Endpoints (and polygon vertices) within {@code tolerance} form transitive
	 * clusters.</li>
	 * <li>If a cluster contains any polygon vertex, endpoints snap to that vertex
	 * (polygons act as fixed anchors).</li>
	 * <li>If a cluster contains only endpoints, they snap mutually to the cluster
	 * mean, closing gaps where no valid nodes exist yet.</li>
	 * <li>Closed LineStrings are treated as polygons and ignored for snapping.</li>
	 * </ul>
	 * </li>
	 * <li>Polygonisation:
	 * <ul>
	 * <li>If {@code polygonise} is true, builds faces from the snapped linework and
	 * returns a flattened shape containing faces, cut edges, and dangles.</li>
	 * </ul>
	 * </li>
	 * </ul>
	 * <p>
	 * Outcome: This focuses on repairing faces from near-coverage linework. As a
	 * side effect, it often yields a valid or more valid coverage, but it is not a
	 * general cleaner for inter-face gaps/overlaps.
	 * </p>
	 * <p>
	 * For cleaning breaks between faces (gaps, overlaps, slivers, misaligned shared
	 * edges) in an existing coverage, use {@link #fixBreaks(PShape, double)
	 * fixBreaks()}.
	 * </p>
	 *
	 * @param coverage   input coverage as a {@link PShape}; may include polygons
	 *                   and broken boundary lines
	 * @param tolerance  maximum distance within which endpoints may be
	 *                   clustered/snapped
	 * @param polygonise whether to build faces from the snapped linework. If false,
	 *                   the polygonisation step is skipped and the snapped input is
	 *                   returned
	 * @return a flattened {@link PShape} containing polygonal faces, and any
	 *         remaining linework
	 * @see #fixBreaks(PShape, double)
	 * @since 2.2
	 */
	@SuppressWarnings("unchecked")
	public static PShape fixBrokenFaces(PShape coverage, double tolerance, boolean polygonise) {
		var g = fromPShape(coverage);
		EndpointSnapper snapper = new EndpointSnapper(tolerance);
		var fixed = snapper.snapEndpoints(g, true);

		if (!polygonise) {
			return toPShape(fixed);
		}

		Polygonizer p = new Polygonizer(false);
		p.add(fixed);
		var polys = toPShape(p.getPolygons());
		var cuts = toPShape(p.getCutEdges());
		var dangles = toPShape(p.getDangles());

		return PGS_Conversion.flatten(polys, cuts, dangles);
	}

	/**
	 * Removes gaps and overlaps from meshes/polygon collections that are intended
	 * to satisfy the following conditions:
	 * <ul>
	 * <li>Vector-clean — edges between neighbouring polygons must either be
	 * identical or intersect only at endpoints.</li>
	 * <li>Non-overlapping — no two polygons may overlap (polygons are
	 * interior-disjoint).</li>
	 * </ul>
	 * <p>
	 * Note: This operates on breaks <b>between</b> faces (inter-polygon gaps,
	 * overlaps, slivers, and misaligned shared edges), not on “broken” faces / line
	 * arrangements with unclosed lines or endpoint gaps. For repairing broken faces
	 * via endpoint-only snapping, see {@link #fixBrokenFaces(PShape, double)
	 * fixBrokenFaces()}.
	 * </p>
	 * <p>
	 * It may not always be possible to perfectly clean the input. While this method
	 * is intended for malformed coverages, it can also snap collections of
	 * disparate polygons together.
	 * </p>
	 *
	 * @param coverage    a GROUP shape consisting of the polygonal faces to clean
	 * @param maxGapWidth the maximum width of the gaps that will be filled and
	 *                    merged
	 * @return GROUP shape whose child polygons satisfy a (hopefully) valid coverage
	 * @since 1.3.0
	 * @see #findBreaks(PShape)
	 * @see #fixBrokenFaces(PShape, double)
	 */
	public static PShape fixBreaks(PShape coverage, double maxGapWidth) {
		var geoms = PGS_Processing.forEachShape(coverage, PGS_Conversion::fromPShape);

		var clean = fixBreaks(geoms, maxGapWidth);

		final PShape out = PGS_Conversion.toPShape(clean);
		PGS_Conversion.setAllStrokeColor(out, Colors.PINK, 2);
		return out;
	}

	/**
	 * Fixes breaks using JTS CoverageCleaner.
	 */
	static List<Geometry> fixBreaks(List<? extends Geometry> geoms, double maxGapWidth) {
		Geometry[] geomsIn = geoms.toArray(Geometry[]::new);
		CoverageCleaner cleaner = new CoverageCleaner(geomsIn);
		cleaner.setGapMaximumWidth(maxGapWidth);
		cleaner.clean();

		// ring start vertices vary between calls, so normalise for repeatable output
		return Arrays.stream(cleaner.getResult()).map(Geometry::norm).toList();
	}

	/**
	 * Returns the locations of invalid mesh face boundary segments if found. This
	 * can be used to identify small gaps between faces that are meant to form a
	 * valid mesh.
	 * 
	 * @param faultyMesh mesh-like GROUP whose faces may have small gaps between
	 *                   them
	 * @since 2.0
	 * @see #fixBreaks(PShape, double)
	 */
	public static PShape findBreaks(PShape faultyMesh) {
		Geometry[] geoms = PGS_Processing.forEachShape(faultyMesh, PGS_Conversion::fromPShape).toArray(Geometry[]::new);
		var invalids = CoverageValidator.validate(geoms);
		return PGS_Conversion.toPShape(Arrays.stream(invalids).filter(q -> q != null).toList());
	}

	/**
	 * Finds the single face from the mesh that contains the query point.
	 * 
	 * @param mesh     GROUP shape
	 * @param position PVector of the query coordinate
	 * @return the containing face, or null if no face contains the query coordinate
	 * @since 2.0
	 */
	public static PShape findContainingFace(PShape mesh, PVector position) {
		return PGS_Conversion.getChildren(mesh).stream().filter(face -> PGS_ShapePredicates.containsPoint(face, position)).findFirst() // breaks early
				.orElse(null);
	}

	/**
	 * Identifies disconnected groups of faces (islands) within a mesh by analysing
	 * face adjacency relationships.
	 * <p>
	 * The returned islands are sorted by the number of faces they contain in
	 * descending order, with the island containing the most faces appearing first.
	 *
	 * @param mesh a PShape of type GROUP representing the input mesh
	 * @return a list of PShape GROUP objects, each containing one connected island
	 *         of faces, sorted from largest to smallest by face count. Returns an
	 *         empty list if the mesh is empty or cannot be converted to a dual
	 *         graph.
	 * @since 2.2
	 */
	public static List<PShape> findIslands(PShape mesh) {
		var dual = PGS_Conversion.toDualGraph(mesh);

		if (dual == null || dual.vertexSet().isEmpty()) {
			return List.of();
		}

		var inspector = new ConnectivityInspector<>(dual);
		var components = inspector.connectedSets();

		return components.stream().map(PGS_Conversion::flatten).sorted(Comparator.comparingInt(PShape::getChildCount).reversed()).toList();
	}

	/**
	 * Merges all faces in the given mesh that are smaller than a specified area
	 * threshold into their smallest adjacent face, and repeats this process until
	 * no face remains below the threshold.
	 * <p>
	 * Holes in the original mesh are preserved; only small faces are absorbed into
	 * adjacent faces.
	 *
	 * @param mesh          a PShape of type GROUP representing the input mesh. May
	 *                      contain holes, which will be carried through.
	 * @param areaThreshold the minimum allowed area for any face. Any face whose
	 *                      area is strictly less than this value will be merged
	 *                      into one of its adjacent faces.
	 * @return a new PShape containing the merged mesh, with original styling
	 *         applied, in which every face has area ≥ areaThreshold.
	 * @since 1.4.0
	 */
	public static PShape areaMerge(PShape mesh, double areaThreshold) {
		PShape merged = AreaMerge.areaMerge(mesh, areaThreshold);
		return applyOriginalStyling(merged, mesh);
	}

	/**
	 * Merges the <b>smallest faces</b> (by area) in the given mesh into their
	 * adjacent neighbors until the mesh has no more than a specified number of
	 * faces.
	 * <p>
	 * If the input mesh has more faces than {@code remainingFaces}, the smallest
	 * faces are iteratively merged into their smallest adjacent face until the
	 * total face count is ≤ {@code remainingFaces}. Holes in the mesh are
	 * preserved.
	 *
	 * @param mesh           a PShape of type GROUP representing the input mesh. May
	 *                       contain holes, which will be carried through.
	 * @param remainingFaces the target maximum number of faces. The algorithm will
	 *                       merge the smallest faces until the mesh has at most
	 *                       this many faces.
	 * @return a new PShape containing the merged mesh, with original styling
	 *         applied, in which the total number of faces is ≤ remainingFaces.
	 * @since 2.1
	 */
	public static PShape areaMerge(PShape mesh, int remainingFaces) {
		PShape merged = AreaMerge.areaMerge(mesh, remainingFaces);
		return applyOriginalStyling(merged, mesh);
	}

	/**
	 * Splits each edge of a given mesh shape into a specified number of
	 * equal-length parts and creates a new shape from the resulting smaller edges.
	 * This method preserves the overall topology of the original mesh.
	 * 
	 * @param split The PShape representing a polygon to be split into smaller
	 *              edges.
	 * @param parts The number of equal parts each edge of the polygon should be
	 *              split into. Should be a positive integer, but if less than 1,
	 *              it's reset to 1.
	 * @return A new mesh PShape created from the split edges.
	 * @since 1.4.0
	 */
	public static PShape splitEdges(PShape split, int parts) {
		parts = Math.max(1, parts);
		HashSet<PEdge> edges = new HashSet<>(PGS_SegmentSet.fromPShape(split));
		List<PEdge> splitEdges = new ArrayList<>(edges.size() * parts);

		for (PEdge edge : edges) {
			double from = 0;
			double step = 1.0 / parts;
			for (int i = 0; i < parts; i++) {
				double to = from + step;
				PEdge subEdge = edge.slice(from, to);
				splitEdges.add(subEdge);
				from = to;
			}
		}

		return PGS.polygonizeNodedEdges(splitEdges);
	}

	/**
	 * Applies the styling properties of oldMesh to newMesh.
	 */
	private static PShape applyOriginalStyling(final PShape newMesh, final PShape oldMesh) {
		final PShapeData data = new PShapeData(oldMesh.getChildCount() > 0 ? oldMesh.getChild(0) : oldMesh); // note use first child
		return PGS_Processing.apply(newMesh, data::applyTo); // NOTE newMesh isn't a GROUP if it has a single face
	}

	private static PShape triToPShape(SimpleTriangle t) {
		PVector vertexA = new PVector((float) t.getVertexA().x, (float) t.getVertexA().y);
		PVector vertexB = new PVector((float) t.getVertexB().x, (float) t.getVertexB().y);
		PVector vertexC = new PVector((float) t.getVertexC().x, (float) t.getVertexC().y);
		return PGS_Conversion.fromPVector(Arrays.asList(vertexA, vertexB, vertexC, vertexA));
	}

}
