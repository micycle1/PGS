package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.locationtech.jts.geom.Geometry;

import processing.core.PShape;

class PGS_TilingTests {

	@ParameterizedTest
	@CsvSource({ "1000, 1000, 1", "1600, 900, 2", "200, 200, 3" })
	void testNoiseFieldDivision(double width, double height, long seed) {
		PShape division = PGS_Tiling.noiseFieldDivision(width, height, seed);

		// scale-invariant: a few hundred cells at any size
		assertTrue(division.getChildCount() > 150, "too few cells: " + division.getChildCount());

		double area = 0;
		for (int i = 0; i < division.getChildCount(); i++) {
			Geometry cell = PGS_Conversion.fromPShape(division.getChild(i));
			assertTrue(cell.isValid(), "invalid cell " + i);
			area += cell.getArea();
		}
		// cells exactly cover the plane
		assertEquals(width * height, area, width * height * 1e-6);

		// reproducible
		PShape again = PGS_Tiling.noiseFieldDivision(width, height, seed);
		assertTrue(PGS_Conversion.fromPShape(division).equalsExact(PGS_Conversion.fromPShape(again)));
	}

	@ParameterizedTest
	@CsvSource({ "0", "4", "9" })
	void testNoiseFieldDivisionMaxDepth(int maxDepth) {
		PShape division = PGS_Tiling.noiseFieldDivision(800, 600, 300, 2, maxDepth, 18, 3, 1);
		int cells = division.getChildCount() == 0 ? 1 : division.getChildCount();
		// at most 2^depth cells (pinched cells split into lobes may add a few)
		assertTrue(cells <= (1 << maxDepth) * 1.05 + 1, "too many cells: " + cells);
		assertEquals(800 * 600, PGS_ShapePredicates.area(division), 800 * 600 * 1e-6);
	}

	@Test
	void testNoiseFieldDivisionInvalidArguments() {
		assertThrows(IllegalArgumentException.class, () -> PGS_Tiling.noiseFieldDivision(500, 500, 0, 2, 10, 18, 3, 1));
		assertThrows(IllegalArgumentException.class, () -> PGS_Tiling.noiseFieldDivision(500, 500, 200, 0, 10, 18, 3, 1));
	}
}
