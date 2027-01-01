package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.junit.jupiter.api.Test;
import org.tinfour.common.IIncrementalTin;

import micycle.pgs.commons.PEdge;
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

	@Test
	void testHotFacesShape() {
		PShape shape = PGS_ShapeBoolean.subtract(createSquare(0, 0, 800), createSquare(300, 300, 250)); // has hole
		PShape mesh = PGS_Meshing.hotFaces(shape, 250, 30, 1);
		assertEquals(250, mesh.getChildCount());
		assertCovers(shape, mesh);

		// optimisation removes the short edges of the initial voronoi-like mesh
		PShape initial = PGS_Meshing.hotFaces(shape, 250, 0, 1);
		assertTrue(shortEdge(mesh) > 1.5 * shortEdge(initial));
		assertTrue(shortEdge(mesh) > 0.6);
		assertTrue(hexagons(mesh) > 0.65);
	}

	@Test
	void testHotFacesClusteredPoints() {
		for (int seed = 0; seed < 5; seed++) {
			List<PVector> points = PGS_PointSet.gaussian(0, 0, 200, 300, seed);
			PShape mesh = PGS_Meshing.hotFaces(points, 200);
			assertEquals(300, mesh.getChildCount()); // no point collapses or is hidden by another
			assertCovers(PGS_Hull.convexHull(points), mesh);
			assertTrue(shortEdge(mesh) > 0.3);
		}
	}

	@Test
	void testHotFacesIsRepeatable() {
		PShape a = PGS_Meshing.hotFaces(createSquare(0, 0, 100), 80, 20, 7);
		PShape b = PGS_Meshing.hotFaces(createSquare(0, 0, 100), 80, 20, 7);
		assertEquals(PGS_Conversion.toPVector(a), PGS_Conversion.toPVector(b));
	}

	@Test
	void testHotFacesAwkwardShapes() {
		PShape comb = createSquare(0, 0, 400);
		for (int i = 0; i < 8; i++) { // teeth much narrower than the point spacing
			comb = PGS_ShapeBoolean.subtract(comb, PGS_Conversion.fromPVector(new PVector(20 + i * 48, -1), new PVector(60 + i * 48, -1),
					new PVector(60 + i * 48, 350), new PVector(20 + i * 48, 350), new PVector(20 + i * 48, -1)));
		}
		PShape parts = PGS_Conversion.fromChildren(List.of(createSquare(0, 0, 100), createSquare(300, 50, 200)));
		PShape star = PGS_Construction.createStar(500, 500, 7, 100, 400, 0);
		for (PShape shape : List.of(comb, parts, star, createSquare(-5000, 7000, 1000))) {
			for (int n : new int[] { 1, 10, 60, 300 }) {
				PShape mesh = PGS_Meshing.hotFaces(shape, n, 20, n);
				assertTrue(mesh.getChildCount() > 0);
				assertCovers(shape, mesh);
			}
		}
	}

	@Test
	void testHotFacesPoints() {
		for (int seed = 0; seed < 10; seed++) {
			List<PVector> points = PGS_PointSet.random(0, 0, 1000, 1000, 200, seed);
			PShape mesh = PGS_Meshing.hotFaces(points, 30);
			assertEquals(200, mesh.getChildCount());
			assertCovers(PGS_Hull.convexHull(points), mesh);
		}
	}

	@Test
	void testHotFacesDegeneratePoints() {
		assertEquals(0, PGS_Meshing.hotFaces(List.of(), 10).getChildCount());
		assertEquals(0, PGS_Meshing.hotFaces(List.of(new PVector(0, 0), new PVector(1, 1), new PVector(2, 2)), 10).getChildCount());

		// cocircular and duplicate points
		List<PVector> grid = new ArrayList<>(PGS_PointSet.squareGrid(0, 0, 100, 100, 10));
		int n = grid.size();
		grid.addAll(PGS_PointSet.squareGrid(0, 0, 100, 100, 10));
		PShape mesh = PGS_Meshing.hotFaces(grid, 30);
		assertEquals(n, mesh.getChildCount());
		assertCovers(PGS_Hull.convexHull(grid), mesh);
	}

	@Test
	void testHotFacesTriangulation() {
		List<PVector> points = PGS_PointSet.poissonN(0, 0, 900, 900, 500, 1);
		IIncrementalTin tin = PGS_Triangulation.delaunayTriangulationMesh(points);
		PShape voronoi = PGS_Meshing.hotFaces(tin, 0);
		PShape mesh = PGS_Meshing.hotFaces(tin);

		assertEquals(points.size(), mesh.getChildCount()); // one face per vertex
		assertCovers(PGS_Hull.convexHull(points), mesh);
		assertTrue(shortEdge(mesh) > 1.5 * shortEdge(voronoi));
	}

	@Test
	void testHotFacesTriangulationKeepsAllFaces() {
		for (int seed = 0; seed < 5; seed++) { // random points, so many thin triangles
			List<PVector> points = PGS_PointSet.random(0, 0, 1000, 1000, 200, seed);
			PShape mesh = PGS_Meshing.hotFaces(PGS_Triangulation.delaunayTriangulationMesh(points), 50);
			assertEquals(200, mesh.getChildCount());
			assertCovers(PGS_Hull.convexHull(points), mesh);
		}
	}

	@Test
	void testHotFacesConstrainedTriangulation() {
		PShape shape = PGS_ShapeBoolean.subtract(createSquare(0, 0, 800), createSquare(300, 300, 250));
		IIncrementalTin tin = PGS_Triangulation.delaunayTriangulationMesh(shape, null, true, 3, true);
		assertCovers(shape, PGS_Meshing.hotFaces(tin, 30));
	}

	/** Asserts that a mesh is conforming, and exactly fills a shape. */
	private static void assertCovers(PShape shape, PShape mesh) {
		assertTrue(PGS_ShapePredicates.isConformingMesh(mesh));
		double area = PGS_ShapePredicates.area(shape);
		assertEquals(area, PGS_Conversion.getChildren(mesh).stream().mapToDouble(PGS_ShapePredicates::area).sum(), area * 1e-5);
		assertEquals(area, PGS_ShapePredicates.area(PGS_ShapeBoolean.intersect(shape, PGS_ShapeBoolean.unionMesh(mesh))), area * 1e-5);
	}

	/** Fraction of interior faces that have 6 sides. */
	private static double hexagons(PShape mesh) {
		return interiorFaces(mesh).stream().filter(f -> f.size() == 6).count() / (double) interiorFaces(mesh).size();
	}

	/** Length of the 2nd percentile edge of interior faces, relative to the median. */
	private static double shortEdge(PShape mesh) {
		double[] lengths = interiorFaces(mesh).stream().flatMap(Set::stream).distinct().mapToDouble(e -> e.a.dist(e.b)).sorted().toArray();
		return lengths[lengths.length / 50] / lengths[lengths.length / 2];
	}

	/** Edges of each face that isn't cut by the boundary (sharing all its edges). */
	private static List<Set<PEdge>> interiorFaces(PShape mesh) {
		List<Set<PEdge>> faces = new ArrayList<>();
		Map<PEdge, Integer> counts = new HashMap<>();
		for (PShape face : PGS_Conversion.getChildren(mesh)) {
			List<PVector> vertices = PGS_Conversion.toPVector(face);
			Set<PEdge> edges = new HashSet<>();
			for (int i = 0; i < vertices.size(); i++) {
				PEdge edge = new PEdge(vertices.get(i), vertices.get((i + 1) % vertices.size()));
				if (edge.a.dist(edge.b) > 0) {
					edges.add(edge);
				}
			}
			edges.forEach(e -> counts.merge(e, 1, Integer::sum));
			faces.add(edges);
		}
		faces.removeIf(edges -> edges.stream().anyMatch(e -> counts.get(e) < 2));
		return faces;
	}

	private static PShape createSquare(float x, float y, float size) {
		return PGS_Conversion.fromPVector(new PVector(x, y), new PVector(x + size, y), new PVector(x + size, y + size), new PVector(x, y + size),
				new PVector(x, y));
	}

}
