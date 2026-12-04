package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

import processing.core.PShape;
import processing.core.PVector;

class PGS_ContourTests {

	@Test
	void testMedialAxisRectangle() {
		// all disks share the root's centre, so the library has no furthest node
		PShape rect = PGS_Construction.createRect(100, 100, 600, 400, 0);
		assertDoesNotThrow(() -> PGS_Contour.medialAxis(rect, 0, 0, 0));
		assertDoesNotThrow(() -> PGS_Contour.medialAxis(rect, 0.5, 0.5, 0.5));
	}

	@Test
	void testMedialAxisEllipse() {
		// cocircular vertices give NaN axial gradients, which previously pruned
		// everything
		PShape ellipse = PGS_Transformation.scale(PGS_Construction.createCircle(500, 500, 150), 2, 1);
		double length = PGS_Conversion.fromPShape(PGS_Contour.medialAxis(ellipse, 0, 0, 0)).getLength();
		// medial axis of an ellipse with semi-axes 300, 150 has length 2(a - b^2/a)
		assertEquals(450, length, 10);
	}

	@Test
	void testDistanceTreeDisconnectedMesh() {
		PShape mesh = PGS_Conversion.flatten(PGS_Construction.createRect(0, 0, 100, 100, 0), PGS_Construction.createRect(300, 0, 100, 100, 0));
		PShape flat = PGS_Contour.distanceTree(mesh, new PVector(0, 0), true);
		// spanning tree of the source's square only: 3 edges of length 100
		assertEquals(300, PGS_Conversion.fromPShape(flat).getLength(), 1e-6);
		PShape paths = PGS_Contour.distanceTree(mesh, new PVector(0, 0), false);
		assertEquals(3, paths.getChildCount());
	}

	@Test
	void testDistanceTreeConnectedMesh() {
		PShape mesh = PGS_Conversion.flatten(PGS_Construction.createRect(0, 0, 100, 100, 0), PGS_Construction.createRect(100, 0, 100, 100, 0));
		PShape paths = PGS_Contour.distanceTree(mesh, new PVector(0, 0), false);
		assertTrue(paths.getChildCount() == 5); // 6 vertices, minus the source
	}
}
