package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

import processing.core.PShape;
import processing.core.PVector;

class PGS_CirclePackingTests {

	@Test
	void testRepulsionPackEqualRadii() {
		PShape square = PGS_Construction.createRect(0, 0, 200, 200, 0);
		List<PVector> equal = PGS_CirclePacking.repulsionPack(square, 10, 10, 1);
		equal.forEach(c -> assertEquals(10, c.z));

		// should be similar to a packing having almost equal radii
		int expected = PGS_CirclePacking.repulsionPack(square, 10, 10.01, 1).size();
		assertTrue(expected > 0);
		assertEquals(expected, equal.size(), expected * 0.1);
	}

}
