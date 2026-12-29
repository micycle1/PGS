package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.noding.BasicSegmentString;
import org.locationtech.jts.noding.SegmentString;

import processing.core.PShape;
import processing.core.PVector;

class PGS_ProcessingTests {

	@Test
	void extractPerimeter() {
		var r = PGS_Construction.createRect(0, 0, 1, 1, 0);
		var b1 = PGS_Processing.extractPerimeter(r, 0, 0.5);
		assertEquals(2, PGS_ShapePredicates.length(b1), 1e-6);

		var b2 = PGS_Processing.extractPerimeter(r, 0, 2);
		assertEquals(4, PGS_ShapePredicates.length(b2), 1e-6);

		// todo
//		var b3 = PGS_Processing.extractPerimeter(r, 1, 0);
//		assertEquals(4, PGS_ShapePredicates.length(b3), 1e-6);
//		assertFalse(boundary.isClosed());
	}

	@Test
	void intersectionPoints() {
		// Bow / X-shaped polyline in a single PATH - cross at (5,5)
		PShape path = new PShape(PShape.PATH);
		path.beginShape();
		path.vertex(0, 0);
		path.vertex(10, 10);
		path.vertex(0, 10);
		path.vertex(10, 0);
		path.endShape();

		List<PVector> hits = PGS_Processing.intersectionPoints(path);

		assertEquals(1, hits.size());
		assertContainsPoint(hits, 5, 5);
	}

	@Test
	void intersections() {
		// 1) Proper crossing (interior-interior) -> always included
		{
			SegmentString a = seg(0, 0, 10, 10);
			SegmentString b = seg(0, 10, 10, 0);

			List<PVector> hits = PGS_Processing.intersections(List.of(a, b), false);

			assertEquals(1, hits.size());
			assertContainsPoint(hits, 5, 5);
		}

		// 2) Endpoint touch (T-junction): endpoint of one hits interior of other
		// excluded when countEndpointTouches=false; included when true
		{
			SegmentString a = seg(0, 0, 10, 0); // horizontal
			SegmentString b = seg(5, 0, 5, 10); // vertical starting at (5,0) (endpoint touch)

			List<PVector> hitsNoTouches = PGS_Processing.intersections(List.of(a, b), false);
			assertEquals(0, hitsNoTouches.size());

			List<PVector> hitsWithTouches = PGS_Processing.intersections(List.of(a, b), true);
			assertEquals(1, hitsWithTouches.size());
			assertContainsPoint(hitsWithTouches, 5, 0);
		}

		// 3) Collinear overlap -> should return overlap endpoints
		{
			SegmentString a = seg(0, 0, 10, 0);
			SegmentString b = seg(5, 0, 15, 0);

			List<PVector> hits = PGS_Processing.intersections(List.of(a, b), false);

			assertEquals(2, hits.size());
			assertContainsPoint(hits, 5, 0);
			assertContainsPoint(hits, 10, 0);
		}

		// 4) De-duplication: multiple segments crossing at same point -> only one
		// output point
		{
			SegmentString a = seg(0, 0, 10, 10);
			SegmentString b = seg(0, 10, 10, 0);
			SegmentString c = seg(5, -10, 5, 20); // also passes through (5,5)

			List<PVector> hits = PGS_Processing.intersections(List.of(a, b, c), false);

			assertEquals(1, hits.size());
			assertContainsPoint(hits, 5, 5);
		}

		// 5) Endpoint touch (standalone)
		{
			SegmentString a = seg(0, 0, 1, 1);
			SegmentString b = seg(1, 1, 2, 2);

			List<PVector> hits = PGS_Processing.intersections(List.of(a, b), false);

			assertEquals(0, hits.size());

			hits = PGS_Processing.intersections(List.of(a, b), true);

			assertEquals(1, hits.size());
			assertContainsPoint(hits, 1, 1);
		}
	}

	private static SegmentString seg(double x0, double y0, double x1, double y1) {
		return new BasicSegmentString(new Coordinate[] { new Coordinate(x0, y0), new Coordinate(x1, y1) }, null);
	}

	@Test
	void testConvexPartitionWithCollinearVertices() {
		// a 12-ray star whose every edge has an exactly collinear midpoint; these used
		// to make the Keil-Snoeyink solution recovery fail
		final GeometryFactory gf = new GeometryFactory();
		final int rays = 12;
		final Coordinate[] corners = new Coordinate[rays * 2];
		for (int i = 0; i < corners.length; i++) {
			final double r = i % 2 == 0 ? 25 : 10;
			final double t = Math.PI * i / rays;
			corners[i] = new Coordinate(Math.round(r * Math.cos(t) * 4) / 4.0 * 2, Math.round(r * Math.sin(t) * 4) / 4.0 * 2);
		}
		final Coordinate[] ring = new Coordinate[corners.length * 2 + 1];
		for (int i = 0; i < corners.length; i++) {
			final Coordinate a = corners[i], b = corners[(i + 1) % corners.length];
			ring[2 * i] = a;
			ring[2 * i + 1] = new Coordinate((a.x + b.x) / 2, (a.y + b.y) / 2); // exact: even coordinates
		}
		ring[ring.length - 1] = ring[0].copy();
		final Polygon star = gf.createPolygon(ring);
		assertTrue(star.isValid());

		final PShape parts = PGS_Processing.convexPartition(PGS_Conversion.toPShape(star));
		assertEquals(rays + 1, parts.getChildCount()); // 12 ray triangles + centre
		double area = 0;
		for (PShape p : parts.getChildren()) {
			assertTrue(PGS_ShapePredicates.isConvex(p));
			area += PGS_ShapePredicates.area(p);
		}
		assertEquals(star.getArea(), area, 1e-6 * star.getArea());
	}

	@Test
	void testConvexPartitionPiecesAreConvex() {
		// solution recovery used to pick the wrong one of several equal-cost diagonals
		final PShape shape = PGS_Conversion.fromPVector(new PVector(720, 840), new PVector(500, 920), new PVector(460, 920), new PVector(220, 500),
				new PVector(420, 400), new PVector(400, 340), new PVector(640, 380), new PVector(980, 400), new PVector(820, 460), new PVector(720, 840));

		final PShape parts = PGS_Processing.convexPartition(shape);
		assertEquals(3, parts.getChildCount());
		double area = 0;
		for (PShape p : parts.getChildren()) {
			assertTrue(PGS_ShapePredicates.isConvex(p));
			area += PGS_ShapePredicates.area(p);
		}
		assertEquals(PGS_ShapePredicates.area(shape), area, 1e-3);
	}

	@Test
	void testSegmentsOnExteriorOpenPathNoWrap() {
		// open L-shaped path: length 150; start (0,0) and end (100,50) far apart
		final PShape path = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(100, 0), new PVector(100, 50));
		final double len = 8, gap = 5;
		for (double offset : new double[] { 0, 0.3, 0.77, -0.2 }) {
			assertDashesLocal(PGS_Processing.segmentsOnExterior(path, len, gap, offset), 150, len, gap);
		}
		// zero gap used to wrap the last dash back to the start even at offset 0
		assertDashesLocal(PGS_Processing.segmentsOnExterior(path, len, 0, 0), 150, len, 0);
	}

	@Test
	void testSegmentsOnExteriorOpenPathCount() {
		final PShape line = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(80, 0));
		final PShape dashes = PGS_Processing.segmentsOnExterior(line, 8.9, 8.9, 0);
		assertEquals(4, dashes.getChildCount()); // floor(80 / 17.8)
		for (PShape d : dashes.getChildren()) {
			assertEquals(10, dashLength(d), 1e-4); // stretched by 80 / 71.2
		}
	}

	@Test
	void testSegmentsOnExteriorClosedRingWraps() {
		final PShape square = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(100, 0), new PVector(100, 100), new PVector(0, 100),
				new PVector(0, 0));
		final double len = 10, gap = 7;
		final PShape dashes = PGS_Processing.segmentsOnExterior(square, len, gap, 0.37);
		final int n = (int) Math.floor(400 / (len + gap));
		assertEquals(n, dashes.getChildCount());
		final double adj = len * 400 / (n * (len + gap));
		for (PShape d : dashes.getChildren()) {
			assertEquals(adj, dashLength(d), 1e-4); // incl. the dash crossing the ring start
		}
	}

	/**
	 * Each dash must be a short, local piece of the path: no longer than a
	 * (stretched) dash, and spatially compact (no jump across the path).
	 */
	private static void assertDashesLocal(PShape dashes, double pathLength, double len, double gap) {
		final int n = Math.max(1, (int) Math.floor(pathLength / (len + gap)));
		final double adj = len * pathLength / (n * (len + gap));
		assertTrue(dashes.getChildCount() > 0);
		double total = 0;
		for (PShape d : dashes.getChildren()) {
			final double l = dashLength(d);
			assertTrue(l <= adj + 1e-4, "dash too long: " + l); // PVector coords are float
			for (int i = 0; i < d.getVertexCount(); i++) {
				assertTrue(d.getVertex(i).dist(d.getVertex(0)) <= adj + 1e-4, "dash vertex jumps away from dash start");
			}
			total += l;
		}
		assertEquals(n * adj, total, 1e-3); // dash coverage is preserved, just clipped
	}

	private static double dashLength(PShape dash) {
		double l = 0;
		for (int i = 1; i < dash.getVertexCount(); i++) {
			l += dash.getVertex(i).dist(dash.getVertex(i - 1));
		}
		return l;
	}

	private static void assertContainsPoint(List<PVector> pts, float x, float y) {
		final float eps = 1e-6f;
		for (PVector p : pts) {
			if (Math.abs(p.x - x) < eps && Math.abs(p.y - y) < eps) {
				return;
			}
		}
		assertTrue(false, "Expected point (" + x + ", " + y + ") not found in " + pts);
	}

	@Test
	void polygonizeAcrossShapes() {
		// four crossing lines, none of which encloses anything on its own
		var top = PGS_Conversion.fromPVector(new PVector(-1, 0), new PVector(11, 0));
		var bottom = PGS_Conversion.fromPVector(new PVector(-1, 10), new PVector(11, 10));
		var left = PGS_Conversion.fromPVector(new PVector(0, -1), new PVector(0, 11));
		var right = PGS_Conversion.fromPVector(new PVector(10, -1), new PVector(10, 11));

		var face = PGS_Processing.polygonize(top, bottom, left, right);

		assertEquals(100, PGS_ShapePredicates.area(face), 1e-6);
	}

	@Test
	void pointsHaveZeroZ() {
		var square = PGS_Construction.createRect(0, 0, 100, 100, 0);
		List<List<PVector>> pointLists = List.of(PGS_Processing.pointsOnExterior(square, 4, 0), PGS_Processing.pointsOnExterior(square, 25.0, 0),
				PGS_Processing.generateRandomGridPoints(square, 16, false, 0.8));
		for (List<PVector> points : pointLists) {
			assertTrue(points.size() > 1);
			for (PVector p : points) {
				assertEquals(0, p.z);
				assertEquals(p, p.copy()); // is false if z is NaN
			}
			assertTrue(Float.isFinite(points.get(0).dist(points.get(1))));
		}
	}

}
