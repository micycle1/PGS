package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Geometry;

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
			assertEquals(n, java.util.Arrays.stream(sorted.getChildren()).map(PShape::getName).distinct().count());
		}
	}

}
