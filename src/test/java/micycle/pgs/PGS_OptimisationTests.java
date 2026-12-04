package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Geometry;

import processing.core.PShape;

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
}
