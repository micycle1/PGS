package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Arrays;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;

import micycle.pgs.commons.MinimumBoundingEllipse;

import processing.core.PShape;
import processing.core.PVector;

class PGS_OptimisationTests {

	@Test
	void testMaximumInscribedAARectangleNegativeCoordinates() {
		PShape positive = PGS_Optimisation.maximumInscribedAARectangle(PGS_Construction.createCircle(500, 500, 100), false);
		PShape origin = PGS_Optimisation.maximumInscribedAARectangle(PGS_Construction.createCircle(0, 0, 100), false);
		PShape negative = PGS_Optimisation.maximumInscribedAARectangle(PGS_Construction.createCircle(-700, -300, 100), true);

		double area = PGS_ShapePredicates.area(positive);
		assertTrue(area > 0);
		assertEquals(area, PGS_ShapePredicates.area(origin), area * 0.05);

		// the result lies inside its input (to within one grid cell; fast uses a 5px
		// grid)
		Geometry circle = PGS_Conversion.fromPShape(PGS_Morphology.buffer(PGS_Construction.createCircle(-700, -300, 100), 5));
		assertTrue(circle.contains(PGS_Conversion.fromPShape(negative)));
		assertTrue(PGS_ShapePredicates.area(negative) > 0);
	}

	@Test
	void testMaximumInscribedAARectangleVerticalLeftEdge() {
		// vertical left edge followed by slanted edges
		PShape octagon = PGS_Conversion.fromPVector(new PVector(0, 80), new PVector(0, 120), new PVector(80, 200), new PVector(120, 200),
				new PVector(200, 120), new PVector(200, 80), new PVector(120, 0), new PVector(80, 0), new PVector(0, 80));
		assertAARectangle(octagon, 120 * 120); // at least the square at (40, 40)

		PShape slanted = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(0, 100), new PVector(200, 400), new PVector(400, 400),
				new PVector(400, 0), new PVector(0, 0));
		assertAARectangle(slanted, 200 * 400);

		for (int r : new int[] { 50, 100, 200 }) {
			assertAARectangle(PGS_Construction.createCircle(0, 0, r), 2 * r * r);
		}
	}

	private static void assertAARectangle(PShape shape, double optimalArea) {
		PShape rectangle = PGS_Optimisation.maximumInscribedAARectangle(shape, false);
		assertTrue(PGS_ShapePredicates.area(rectangle) >= optimalArea * 0.9, PGS_ShapePredicates.area(rectangle) + " vs " + optimalArea);
		// inside to within one (2px) grid cell
		Geometry buffered = PGS_Conversion.fromPShape(PGS_Morphology.buffer(shape, 3));
		assertTrue(buffered.contains(PGS_Conversion.fromPShape(rectangle)));
	}

	@Test
	void testCentroidSortFacesKeepsAllFaces() {
		// two halves of a square share a bounding box centre
		PShape a = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(100, 0), new PVector(0, 100), new PVector(0, 0));
		PShape b = PGS_Conversion.fromPVector(new PVector(100, 0), new PVector(100, 100), new PVector(0, 100), new PVector(100, 0));
		PShape left = PGS_Construction.createRect(-50, 0, 10, 10, 0);
		PShape sorted = PGS_Optimisation.centroidSortFaces(PGS_Conversion.flatten(a, b, left));
		assertEquals(3, sorted.getChildCount());
		assertEquals(10000 + 100, PGS_ShapePredicates.area(sorted), 1e-3);
		assertEquals(100, PGS_ShapePredicates.area(sorted.getChild(0)), 1e-3); // leftmost first
	}

	@Test
	void testHilbertSortFacesKeepsAllFaces() {
		// pairs of identical faces share a centroid
		for (int n : new int[] { 3, 40 }) { // hilbertSort() doesn't sort fewer than 24 points
			PShape mesh = new PShape(PShape.GROUP);
			for (int i = 0; i < n; i++) {
				mesh.addChild(PGS_Construction.createRect((i / 2) * 50, 0, 20, 20, 0));
				mesh.getChild(i).setName("" + i);
			}
			PShape sorted = PGS_Optimisation.hilbertSortFaces(mesh);
			assertEquals(n, sorted.getChildCount());
			assertEquals(n, Arrays.stream(sorted.getChildren()).map(PShape::getName).distinct().count());
		}
	}

	@Test
	void testMinimumBoundingEllipseEncloses() {
		// rounding used to turn some ellipses into circles that missed the points
		final Random r = new Random(7);
		for (int k = 0; k < 200; k++) {
			final double a = 200, b = 20 + r.nextDouble() * 170, theta = r.nextDouble() * Math.PI;
			final Coordinate[] c = new Coordinate[40];
			for (int i = 0; i < c.length; i++) {
				final double t = Math.PI * 2 * (i + r.nextDouble() * 0.5) / c.length;
				final double x = a * Math.cos(t), y = b * Math.sin(t);
				c[i] = new Coordinate(500 + x * Math.cos(theta) - y * Math.sin(theta), 500 + x * Math.sin(theta) + y * Math.cos(theta));
			}
			final Geometry hull = new GeometryFactory().createMultiPointFromCoords(c).convexHull();
			final double tolerance = k % 2 == 0 ? 0.001 : 0.01;
			final PShape ellipse = PGS_Optimisation.minimumBoundingEllipse(PGS_Conversion.toPShape(hull), tolerance);

			assertTrue(ellipse.isClosed());
			final Geometry g = PGS_Conversion.fromPShape(ellipse);
			assertTrue(g.buffer(1e-3).covers(hull));
			final double area = Math.PI * a * b;
			assertEquals(area, g.getArea(), area * 0.05);
		}
	}

	@Test
	void testMinimumBoundingEllipseCollinear() {
		final PShape line = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(100, 100));
		assertThrows(IllegalArgumentException.class, () -> PGS_Optimisation.minimumBoundingEllipse(line, 0.001));
	}

	@Test
	void testMinimumBoundingEllipseMatrix() {
		final double[][] points = { { 0, 0 }, { 300, 40 }, { 260, 160 }, { 20, 90 }, { 0, 0 } };
		final MinimumBoundingEllipse e = new MinimumBoundingEllipse(points, 0.001);
		final double[][] m = e.getMatrix();
		final double[] c = e.getCenter();
		assertEquals(m[0][1], m[1][0], 1e-12);
		double max = 0;
		for (double[] p : points) {
			final double x = p[0] - c[0], y = p[1] - c[1];
			max = Math.max(max, m[0][0] * x * x + 2 * m[0][1] * x * y + m[1][1] * y * y);
		}
		assertEquals(1, max, 1e-9); // furthest point lies on the ellipse
	}
}
