package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;

import org.junit.jupiter.api.Test;

import processing.core.PShape;
import processing.core.PVector;

class PGS_MeshingTests {

	@Test
	void testAreaMerge() {
		PShape mesh = PGS_Triangulation.delaunayTriangulation(PGS_PointSet.random(0, 0, 1000, 1000, 1111, 0));
		List<PShape> faces = PGS_Conversion.getChildren(mesh);
		faces.sort((a, b) -> Double.compare(PGS_ShapePredicates.area(a), PGS_ShapePredicates.area(b)));
		double areaThreshold = PGS_ShapePredicates.area(faces.get(faces.size() / 2));

		PShape mergedMesh = PGS_Meshing.areaMerge(mesh, areaThreshold);
		assertTrue(PGS_Conversion.getChildren(mergedMesh).stream().allMatch(f -> PGS_ShapePredicates.area(f) >= areaThreshold));
		assertTrue(faces.size() >= mergedMesh.getChildCount());
		assertEquals(PGS_ShapePredicates.area(mesh), PGS_ShapePredicates.area(mergedMesh), 1e-6);

		System.out.println(mesh.getChildCount());
		mergedMesh = PGS_Meshing.areaMerge(mesh, 20); // test remaining faces constructor
		assertEquals(20, mergedMesh.getChildCount());
		assertEquals(PGS_ShapePredicates.area(mesh), PGS_ShapePredicates.area(mergedMesh), 1e-6);
	}

	@Test
	void testNodeNonMeshSingleShape() {
		PShape noded = PGS_Meshing.nodeNonMesh(createSquare(0, 0, 10)); // not a GROUP
		assertEquals(1, PGS_Conversion.getChildren(noded).size());
		assertEquals(100, PGS_ShapePredicates.area(noded), 1e-6);
	}

	@Test
	void testNodeNonMeshNestedGroup() {
		PShape group = PGS_Conversion.fromChildren(List.of(createSquare(0, 0, 10), createSquare(20, 0, 10)));
		PShape noded = PGS_Meshing.nodeNonMesh(PGS_Conversion.fromChildren(List.of(group)));
		assertEquals(2, PGS_Conversion.getChildren(noded).size());
		assertEquals(200, PGS_ShapePredicates.area(noded), 1e-6);
	}

	@Test
	void testSingleFaceMeshKeepsStyling() {
		final int fill = 0xff112233;
		PShape mesh = PGS_Conversion.fromChildren(List.of(createSquare(0, 0, 10)));
		PGS_Conversion.setAllFillColor(mesh, fill);

		PShape simplified = PGS_Meshing.simplifyMesh(mesh, 1, false);
		assertEquals(1, PGS_Conversion.getChildren(simplified).size());
		assertEquals(fill, PGS_Conversion.getFillColor(PGS_Conversion.getChildren(simplified).get(0)));
	}

	@Test
	void testMatchingQuadrangulationLeftoverTriangleConformity() {
		// 3 triangles, so one is always left unmatched
		List<PVector> points = List.of(new PVector(100.1f, 0.3f), new PVector(195.3f, 69.4f), new PVector(158.9f, 181.2f), new PVector(41.3f, 180.7f),
				new PVector(5.1f, 69.2f));
		PShape quads = PGS_Meshing.matchingQuadrangulation(PGS_Triangulation.delaunayTriangulationMesh(points));
		assertEquals(2, quads.getChildCount());
		assertTrue(PGS_ShapePredicates.isConformingMesh(quads));
	}

	private static PShape createSquare(float x, float y, float size) {
		return PGS_Conversion.fromPVector(new PVector(x, y), new PVector(x + size, y), new PVector(x + size, y + size), new PVector(x, y + size),
				new PVector(x, y));
	}

}
