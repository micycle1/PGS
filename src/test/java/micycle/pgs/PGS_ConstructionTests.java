package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Polygon;

import micycle.hobbycurves.HobbyNetwork;
import micycle.pgs.commons.PEdge;
import processing.core.PShape;
import processing.core.PVector;

class PGS_ConstructionTests {

	private static final double EPSILON = 1E-5;

	@Test
	void testCreateRegularPolygonVertexCount() {
		// A hexagon should have 6 vertices
		PShape hex = PGS_Construction.createRegularPolygon(6, 50, 50, 20);
		assertEquals(6, PGS_ShapePredicates.vertexCount(hex));
	}

	@Test
	void testCreateRegularPolygonIsConvex() {
		PShape hex = PGS_Construction.createRegularPolygon(6, 50, 50, 20);
		assertTrue(PGS_ShapePredicates.isConvex(hex));
		assertTrue(PGS_ShapePredicates.isValid(hex));
	}

	@Test
	void testCreateRegularPolygonSquare() {
		// A 4-sided "regular polygon" should have 4 vertices
		PShape sq = PGS_Construction.createRegularPolygon(4, 0, 0, 10);
		assertEquals(4, PGS_ShapePredicates.vertexCount(sq));
		assertTrue(PGS_ShapePredicates.isConvex(sq));
	}

	@Test
	void testCreateRegularPolygonTriangle() {
		PShape tri = PGS_Construction.createRegularPolygon(3, 0, 0, 10);
		assertEquals(3, PGS_ShapePredicates.vertexCount(tri));
		assertTrue(PGS_ShapePredicates.isConvex(tri));
	}

	@Test
	void testCreateRandomPolygonVertexCount() {
		PShape poly = PGS_Construction.createRandomPolygon(7, 100, 100, 42);
		assertEquals(7, PGS_ShapePredicates.vertexCount(poly));
		assertTrue(PGS_ShapePredicates.isConvex(poly)); // random polygon is convex
		assertTrue(PGS_ShapePredicates.isValid(poly));
	}

	@Test
	void testCreateRandomPolygonDeterministic() {
		// Two calls with the same seed should produce the same polygon
		PShape a = PGS_Construction.createRandomPolygon(5, 100, 100, 42);
		PShape b = PGS_Construction.createRandomPolygon(5, 100, 100, 42);
		assertTrue(PGS_ShapePredicates.equalsExact(a, b));
	}

	@Test
	void testCreateRandomPolygonExactDimensions() {
		PShape poly = PGS_Construction.createRandomPolygonExact(6, 50, 80, 99);
		assertEquals(50, PGS_ShapePredicates.width(poly), EPSILON);
		assertEquals(80, PGS_ShapePredicates.height(poly), EPSILON);
	}

	@Test
	void testCreateStarNotConvex() {
		// Stars are concave
		PShape star = PGS_Construction.createStar(50, 50, 5, 10, 30, 0);
		assertTrue(!PGS_ShapePredicates.isConvex(star));
	}

	@Test
	void testCreateStarValid() {
		PShape star = PGS_Construction.createStar(50, 50, 5, 10, 30, 0);
		assertTrue(PGS_ShapePredicates.isValid(star));
	}

	@Test
	void testCreateRingHasHole() {
		PShape ring = PGS_Construction.createRing(50, 50, 30, 10);
		assertNotNull(ring);
		assertEquals(1, PGS_ShapePredicates.holes(ring));
	}

	@Test
	void testCreateRingArea() {
		// Area of ring = pi*(R² - r²) ≈ pi*(30² - 10²) = pi*800 ≈ 2513.27
		PShape ring = PGS_Construction.createRing(50, 50, 30, 10);
		double expectedArea = Math.PI * (30 * 30 - 10 * 10);
		assertEquals(expectedArea, PGS_ShapePredicates.area(ring), expectedArea * 0.02); // within 2%
	}

	@Test
	void testCreateHeartValid() {
		PShape heart = PGS_Construction.createHeart(50, 50, 40);
		assertNotNull(heart);
		assertTrue(PGS_ShapePredicates.area(heart) > 0);
		assertTrue(PGS_ShapePredicates.isValid(heart));
	}

	@Test
	void testCreateGearValid() {
		PShape gear = PGS_Construction.createGear(50, 50, 30, 8);
		assertNotNull(gear);
		assertTrue(PGS_ShapePredicates.area(gear) > 0);
		assertTrue(PGS_ShapePredicates.isValid(gear));
		assertTrue(!PGS_ShapePredicates.isConvex(gear)); // gears are concave
	}

	@Test
	void testCreateSupercircleSquarish() {
		// power=1 produces a diamond/rhombus shape (Lamé with p=1)
		PShape sc = PGS_Construction.createSupercircle(0, 0, 20, 1);
		assertNotNull(sc);
		assertTrue(PGS_ShapePredicates.area(sc) > 0);
	}

	@Test
	void testCreateSuperShapeIsPolygonWithMaxRadius() {
		double[][] params = { { 5, 1, 1, 1 }, { 3, 4.5, 10, 10 }, { 8, 0.5, 0.5, 8 } };
		for (double[] p : params) {
			PShape s = PGS_Construction.createSuperShape(500, 500, 200, p[0], p[1], p[2], p[3]);
			var g = PGS_Conversion.fromPShape(s);
			assertTrue(g instanceof Polygon, "not a polygon: " + g.getGeometryType());
			assertTrue(g.isValid());
			assertTrue(g.getArea() > 0);
			double maxR = 0;
			for (var c : g.getCoordinates()) {
				maxR = Math.max(maxR, Math.hypot(c.x - 500, c.y - 500));
			}
			assertEquals(200, maxR, 1e-3); // radius is the outermost point
		}
	}

	@Test
	void testCreateHobbyNetworkFromMST() {
		List<PVector> points = PGS_PointSet.random(0, 0, 1000, 1000, 200, 1337);
		PShape mst = PGS_PointSet.minimumSpanningTree(points);
		List<PEdge> edges = PGS_SegmentSet.fromPShape(mst);

		PShape network = PGS_Construction.createHobbyNetwork(mst, 0.5, 0.75);

		// one curve per edge, in order, still joined at exactly the same vertices
		assertEquals(points.size() - 1, network.getChildCount());
		int curved = 0;
		for (int i = 0; i < edges.size(); i++) {
			PShape curve = network.getChild(i);
			assertEquals(edges.get(i), new PEdge(curve.getVertex(0), curve.getVertex(curve.getVertexCount() - 1)));
			assertTrue(PGS_Conversion.fromPShape(curve) instanceof LineString);
			if (curve.getVertexCount() > 2) {
				curved++;
			}
		}
		assertTrue(curved > edges.size() / 2, "only " + curved + " edges are curved");
	}

	@Test
	void testCreateHobbyNetworkMatchesLibrary() {
		// same network, given as LINES and as a GROUP of paths
		double[][] knots = { { 0, 0 }, { 100, 20 }, { 180, -40 }, { -90, 30 }, { 10, -120 } };
		int[][] edges = { { 0, 1 }, { 1, 2 }, { 0, 3 }, { 0, 4 } };
		PVector[] p = Arrays.stream(knots).map(k -> new PVector((float) k[0], (float) k[1])).toArray(PVector[]::new);
		PShape lines = PGS_SegmentSet.toPShape(Arrays.stream(edges).map(e -> new PEdge(p[e[0]], p[e[1]])).toList());
		PShape paths = PGS_Conversion.fromChildren(List.of(PGS_Conversion.fromPVector(p[0], p[1], p[2]), PGS_Conversion.fromPVector(p[3], p[0], p[4])));

		double[][] beziers = new HobbyNetwork(knots, edges, 0.5, 0.75).getBeziers();
		PShape expected = PGS_Conversion.fromChildren(Arrays.stream(beziers).map(b -> PGS_Conversion.fromCubicBezier( //
				new PVector((float) b[0], (float) b[1]), new PVector((float) b[2], (float) b[3]), //
				new PVector((float) b[4], (float) b[5]), new PVector((float) b[6], (float) b[7]))).toList());

		assertTrue(PGS_ShapePredicates.equalsExact(expected, PGS_Construction.createHobbyNetwork(lines, 0.5, 0.75)));
		PShape fromPaths = PGS_Construction.createHobbyNetwork(paths, 0.5, 0.75);
		assertEquals(4, fromPaths.getChildCount());
		assertEquals(PGS_ShapePredicates.length(expected), PGS_ShapePredicates.length(fromPaths), 0.1);
	}

	@Test
	void testCreateHobbyNetworkRepeatedAndDegenerateEdges() {
		PVector a = new PVector(0, 0), b = new PVector(100, 0), c = new PVector(100, 100);
		PShape lines = PGS_SegmentSet.toPShape(List.of(new PEdge(a, b), new PEdge(b, a), new PEdge(b, b), new PEdge(b, c)));
		assertEquals(2, PGS_Construction.createHobbyNetwork(lines, 0.5, 0).getChildCount());

		assertEquals(0, PGS_Construction.createHobbyNetwork(PGS_SegmentSet.toPShape(List.of()), 0.5, 0).getChildCount());
	}

	@Test
	void testCreateHobbyNetworkMesh() {
		// has cycles, and faces share edges
		PShape mesh = PGS_Triangulation.delaunayTriangulation(PGS_PointSet.random(0, 0, 500, 500, 30, 1337));
		int uniqueEdges = new HashSet<>(PGS_SegmentSet.fromPShape(mesh)).size();
		assertEquals(uniqueEdges, PGS_Construction.createHobbyNetwork(mesh, 0.5, 0.5).getChildCount());
	}

	@Test
	void testCreateHobbyNetworkInvalidParameters() {
		PShape line = PGS_SegmentSet.toPShape(List.of(new PEdge(0, 0, 100, 0)));
		assertThrows(IllegalArgumentException.class, () -> PGS_Construction.createHobbyNetwork(line, 1.1, 0));
		assertThrows(IllegalArgumentException.class, () -> PGS_Construction.createHobbyNetwork(line, 0.5, -0.1));
	}

}
