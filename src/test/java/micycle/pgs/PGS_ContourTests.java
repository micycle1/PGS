package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Set;
import java.util.function.DoubleBinaryOperator;

import org.jgrapht.GraphTests;
import org.jgrapht.alg.connectivity.ConnectivityInspector;
import org.jgrapht.graph.SimpleGraph;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Geometry;

import micycle.pgs.commons.MarchingSquares;
import micycle.pgs.commons.PEdge;
import processing.core.PConstants;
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

	@Test
	void testVenation() {
		// has a hole and is concave
		PShape shape = PGS_ShapeBoolean.subtract(PGS_Construction.createHeart(300, 300, 500), PGS_Construction.createCircle(300, 300, 80));
		List<PVector> roots = List.of(new PVector(300, 600), new PVector(-100, 200)); // both outside
		double spacing = 25;
		PShape veins = PGS_Contour.venation(shape, roots, spacing, 1);
		Geometry g = PGS_Conversion.fromPShape(veins);

		assertTrue(PGS_Conversion.fromPShape(shape).buffer(0.1).covers(g), "veins leave the shape");
		Geometry region = PGS_Conversion.fromPShape(shape);
		for (PVector p : PGS_PointSet.random(50, 50, 550, 550, 2000, 1)) {
			if (!region.intersects(PGS.pointFromPVector(p))) {
				continue;
			}
			assertTrue(g.isWithinDistance(PGS.pointFromPVector(p), spacing * 2), "unfilled area around " + p);
		}

		// one tree per root
		SimpleGraph<PVector, PEdge> graph = PGS_Conversion.toGraph(veins);
		assertEquals(2, new ConnectivityInspector<>(graph).connectedSets().size());
		assertTrue(GraphTests.isForest(graph));

		PShape again = PGS_Contour.venation(shape, roots, spacing, 1);
		assertTrue(g.equalsExact(PGS_Conversion.fromPShape(again)));
	}

	@Test
	void testVenationBalancedAttractors() {
		// opposing pulls cancel out exactly
		PShape shape = PGS_Construction.createRect(0, 0, 200, 200, 0);
		List<PVector> attractors = List.of(new PVector(20, 100), new PVector(180, 100));
		PShape veins = PGS_Contour.venation(shape, attractors, List.of(new PVector(100, 100)), 5, 10);
		assertEquals(2, veins.getChildCount());
		assertEquals(140, PGS_ShapePredicates.length(veins), 5.01);
	}

	@Test
	void testVenationInvalidParameters() {
		PShape shape = PGS_Construction.createRect(0, 0, 200, 200, 0);
		List<PVector> roots = List.of(new PVector(0, 0));
		assertThrows(IllegalArgumentException.class, () -> PGS_Contour.venation(shape, roots, 0, 1));
		assertThrows(IllegalArgumentException.class, () -> PGS_Contour.venation(shape, roots, roots, 10, 5));
		assertEquals(0, PGS_Contour.venation(shape, List.of(), 20, 1).getChildCount());
	}

	@Test
	void testVenationFromVertices() {
		PShape shape = PGS_ShapeBoolean.subtract(PGS_Construction.createRect(0, 0, 400, 400, 0), PGS_Construction.createRect(150, 150, 100, 100, 0));
		// spacing 2 makes for a tolerance smaller than the precision model's grid
		assertTrue(PGS_Contour.venation(shape, 2, 1).getChildCount() > 0);
		PShape veins = PGS_Contour.venation(shape, 20, 1);
		Geometry g = PGS_Conversion.fromPShape(veins);
		assertTrue(PGS_Conversion.fromPShape(shape).buffer(0.1).covers(g), "veins leave the shape");

		// each tree grows from exactly one vertex, including those of the hole
		SimpleGraph<PVector, PEdge> graph = PGS_Conversion.toGraph(veins);
		assertTrue(GraphTests.isForest(graph));
		List<PVector> vertices = PGS_Conversion.toPVector(shape).stream().distinct().toList();
		assertEquals(8, vertices.size());
		List<Set<PVector>> trees = new ConnectivityInspector<>(graph).connectedSets();
		assertEquals(8, trees.size());
		for (Set<PVector> tree : trees) {
			assertEquals(1, vertices.stream().filter(tree::contains).count());
		}

		assertThrows(IllegalArgumentException.class, () -> PGS_Contour.venation(shape, 0, 1));
		assertEquals(0, PGS_Contour.venation(new PShape(PConstants.GROUP), 20, 1).getChildCount());
	}

	@Test
	void testIsolineZeroGridMatchesFunction() {
		// not square, so that swapped axes are caught
		double[] bounds = { -8, 4, 24, 20 };
		double spacing = 0.5;
		int nx = 65;
		int ny = 33;
		DoubleBinaryOperator f = (x, y) -> Math.sin(x * 0.7) + Math.cos(y * 0.9) * 0.8;
		float[] z = new float[nx * ny];
		for (int iy = 0; iy < ny; iy++) {
			for (int ix = 0; ix < nx; ix++) {
				z[iy * nx + ix] = (float) f.applyAsDouble(bounds[0] + ix * spacing, bounds[1] + iy * spacing);
			}
		}

		List<PVector> expected = vertices(MarchingSquares.isolineZero(bounds, spacing, f).keySet());
		assertFalse(expected.isEmpty());
		assertEquals(expected, vertices(MarchingSquares.isolineZero(z, nx, ny, bounds).keySet()));
	}

	@Test
	void testIsolineZeroGridInvalid() {
		double[] bounds = { 0, 0, 10, 10 };
		assertThrows(IllegalArgumentException.class, () -> MarchingSquares.isolineZero(new float[5], 5, 1, bounds));
		assertThrows(IllegalArgumentException.class, () -> MarchingSquares.isolineZero(new float[8], 3, 3, bounds));
		assertThrows(IllegalArgumentException.class, () -> MarchingSquares.isolineZero(new float[9], 3, 3, new double[2]));
	}

	@Test
	void testChladniVerticesLieOnNodalLines() {
		double size = 1000, n = 3, m = 5, a = 0.5, pN = 0.3, pM = 0.7;
		List<PVector> vertices = vertices(PGS_Conversion.getChildren(PGS_Contour.chladni(size, n, m, a, pN, pM, 4)));
		assertFalse(vertices.isEmpty());
		double kN = n * Math.PI / size;
		double kM = m * Math.PI / size;
		for (PVector v : vertices) {
			double x = v.x - size / 2;
			double y = v.y - size / 2;
			double f = Math.cos(kN * x + pN) * Math.cos(kM * y + pM) + a * Math.cos(kM * x + pM) * Math.cos(kN * y + pN);
			assertEquals(0, f, 0.005);
		}
	}

	@Test
	void testChladniSpansSize() {
		// neither size is a multiple of the sample spacing. The diagonals are always
		// nodal lines, so the figure should reach every corner.
		assertSpans(1000, PGS_Contour.chladni(1000, 3, 8.3));
		assertSpans(100, PGS_Contour.chladni(100, 1, 2, 30));
	}

	private static void assertSpans(double size, PShape shape) {
		List<PVector> vertices = vertices(PGS_Conversion.getChildren(shape));
		assertEquals(0, vertices.stream().mapToDouble(v -> v.x).min().orElseThrow(), 1e-3);
		assertEquals(0, vertices.stream().mapToDouble(v -> v.y).min().orElseThrow(), 1e-3);
		assertEquals(size, vertices.stream().mapToDouble(v -> v.x).max().orElseThrow(), 1e-3);
		assertEquals(size, vertices.stream().mapToDouble(v -> v.y).max().orElseThrow(), 1e-3);
	}

	private static List<PVector> vertices(Collection<PShape> paths) {
		List<PVector> vertices = new ArrayList<>();
		for (PShape path : paths) {
			for (int i = 0; i < path.getVertexCount(); i++) {
				vertices.add(path.getVertex(i));
			}
		}
		return vertices;
	}
}
