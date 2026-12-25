package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.MultiPolygon;
import org.locationtech.jts.geom.Polygon;

import micycle.pgs.commons.DiscreteCurveEvolution.DCETerminationCallback;
import micycle.pgs.commons.GaussianLineSmoothing;
import processing.core.PConstants;
import processing.core.PGraphics;
import processing.core.PShape;
import processing.core.PVector;

class PGS_MorphologyTests {

	private static final GeometryFactory GF = new GeometryFactory();

	private PShape inShape, a, b;
	private Geometry inGeom;
	private double[] originalAreas;
	private int[] originalHoleCounts;

	@BeforeEach
	public void setUpPolygons() {
		// Build two polygons with holes and outward/inward spikes (same as in your
		// smoothGaussian test)
		Polygon p1 = buildPolygonWithHoles(spikyRectRing(0, 0, 10, 8, 0.8, true), new LinearRing[] { spikyRectRing(2, 2, 4.5, 4.5, 0.6, false) });

		Polygon p2 = buildPolygonWithHoles(spikyRectRing(20, 0, 34, 12, 1.0, true),
				new LinearRing[] { spikyRectRing(22.5, 2.5, 27.5, 5.5, 0.7, false), spikyRectRing(28.0, 7.0, 32.0, 10.0, 0.5, false) });

		MultiPolygon mp = GF.createMultiPolygon(new Polygon[] { p1, p2 });
		inShape = PGS_Conversion.toPShape(mp);

		// Basic sanity
		assertNotNull(inShape);
		assertTrue(inShape.getChildCount() >= 2);

		inGeom = PGS_Conversion.fromPShape(inShape);
		assertEquals(2, inGeom.getNumGeometries());

		originalAreas = new double[2];
		originalHoleCounts = new int[2];
		for (int i = 0; i < 2; i++) {
			Geometry gi = inGeom.getGeometryN(i);
			assertTrue(gi instanceof Polygon);
			originalHoleCounts[i] = ((Polygon) gi).getNumInteriorRing();
			originalAreas[i] = PGS_ShapePredicates.area(inShape.getChild(i));
		}

		a = new PShape(PShape.GEOMETRY);
		a.beginShape();
		a.vertex(0, 0);
		a.vertex(10, 0);
		a.vertex(10, 10);
		a.vertex(0, 10);
		a.endShape(PConstants.CLOSE);

		b = new PShape(PShape.GEOMETRY);
		b.beginShape();
		b.vertex(70, 70);
		b.vertex(710, 70);
		b.vertex(710, 710);
		b.vertex(70, 710);
		b.endShape(PConstants.CLOSE);
	}

	@Test
	public void testHobbySimplify() {
		PShape outShape = PGS_Morphology.simplifyHobby(inShape, 1);
		Geometry outGeom = getOutputGeom(outShape);
		assertPolygonsAndHoleCounts(outGeom);
		assertAreasDecreased(outShape, "after elliptic Fourier smoothing");
	}

	@Test
	public void testRounding() {
		PShape outShape = PGS_Morphology.round(inShape, 20);
		Geometry outGeom = getOutputGeom(outShape);
		assertPolygonsAndHoleCounts(outGeom);
		assertAreasDecreased(outShape, "after rounding");
	}

	@Test
	public void testChaikinCut() {
		PShape outShape = PGS_Morphology.chaikinCut(inShape, 0.5, 3);
		Geometry outGeom = getOutputGeom(outShape);
		assertPolygonsAndHoleCounts(outGeom);
		assertAreasDecreased(outShape, "after Chaikin cutting");
	}

	@Test
	public void testSmoothEllipticFourier() {
		// choose descriptors moderately large to preserve smoothing effect
		int descriptors = 10;

		PShape outShape = PGS_Morphology.smoothEllipticFourier(inShape, descriptors);
		Geometry outGeom = getOutputGeom(outShape);
		assertPolygonsAndHoleCounts(outGeom);
		assertAreasDecreased(outShape, "after elliptic Fourier smoothing");
	}

	@Test
	public void testSimplifyDCE() {
		// Create a simple termination callback: stop when remaining vertices <=
		// threshold
		final int targetVertices = 8;
		DCETerminationCallback callback = new DCETerminationCallback() {
			@Override
			public boolean shouldTerminate(Coordinate currentVertex, double relevance, int verticesRemaining) {
				return verticesRemaining <= targetVertices;
			}
		};

		// Apply DCE simplification
		PShape outShape = PGS_Morphology.simplifyDCE(inShape, callback);

		// Output should be a non-null group with two polygonal children
		Geometry outGeom = getOutputGeom(outShape);
		// additional DCE-specific assertions (ensure output geometries are polygons)
		for (int i = 0; i < 2; i++) {
			assertTrue(outGeom.getGeometryN(i) instanceof Polygon);
		}

		// Structure: preserve polygon count and hole counts
		assertPolygonsAndHoleCounts(outGeom);

		// Areas: each polygon's area should be reduced after simplification
		assertAreasDecreased(outShape, "after DCE simplification");
	}

	@Test
	public void testSmoothGaussian() {
		// Apply smoothing
		double sigma = 1.5;
		PShape outShape = PGS_Morphology.smoothGaussian(inShape, sigma);

		Geometry outGeom = getOutputGeom(outShape);
		assertPolygonsAndHoleCounts(outGeom);
		assertAreasDecreased(outShape, "after smoothing");
	}

	@Test
	public void testInterpolation() {
		var from = a;
		var to = b;

		var morph = PGS_Morphology.interpolate(List.of(from, to), 3);

		assertTrue(PGS_ShapePredicates.equalsTopo(from, morph.getChild(0)));
		assertTrue(PGS_ShapePredicates.equalsTopo(to, morph.getChild(2)));

		assertFalse(PGS_ShapePredicates.equalsTopo(to, morph.getChild(1)));
		assertFalse(PGS_ShapePredicates.equalsTopo(from, morph.getChild(1)));
	}

	/* Helper factories and geometry builders */

	private static Polygon buildPolygonWithHoles(LinearRing exterior, LinearRing[] holes) {
		return GF.createPolygon(exterior, holes);
	}

	// Build a rectangular ring with two spike points per edge.
	// For spikesOutward = true: spikes point outside the rectangle bounds.
	// For spikesOutward = false (holes): spikes point toward the rectangle center.
	private static LinearRing spikyRectRing(double minX, double minY, double maxX, double maxY, double amplitude, boolean spikesOutward) {

		List<Coordinate> coords = new ArrayList<>();

		// Bottom edge: (minX,minY) -> (maxX,minY)
		coords.add(new Coordinate(minX, minY));
		coords.add(new Coordinate(lerp(minX, maxX, 1.0 / 3.0), minY + (spikesOutward ? -amplitude : +amplitude)));
		coords.add(new Coordinate(lerp(minX, maxX, 2.0 / 3.0), minY + (spikesOutward ? -amplitude : +amplitude)));
		coords.add(new Coordinate(maxX, minY));

		// Right edge: (maxX,minY) -> (maxX,maxY)
		coords.add(new Coordinate(maxX + (spikesOutward ? +amplitude : -amplitude), lerp(minY, maxY, 1.0 / 3.0)));
		coords.add(new Coordinate(maxX + (spikesOutward ? +amplitude : -amplitude), lerp(minY, maxY, 2.0 / 3.0)));
		coords.add(new Coordinate(maxX, maxY));

		// Top edge: (maxX,maxY) -> (minX,maxY)
		coords.add(new Coordinate(lerp(maxX, minX, 2.0 / 3.0), maxY + (spikesOutward ? +amplitude : -amplitude)));
		coords.add(new Coordinate(lerp(maxX, minX, 1.0 / 3.0), maxY + (spikesOutward ? +amplitude : -amplitude)));
		coords.add(new Coordinate(minX, maxY));

		// Left edge: (minX,maxY) -> (minX,minY)
		coords.add(new Coordinate(minX + (spikesOutward ? -amplitude : +amplitude), lerp(maxY, minY, 2.0 / 3.0)));
		coords.add(new Coordinate(minX + (spikesOutward ? -amplitude : +amplitude), lerp(maxY, minY, 1.0 / 3.0)));

		// Close ring
		coords.add(new Coordinate(minX, minY));

		return GF.createLinearRing(coords.toArray(new Coordinate[0]));
	}

	private static double lerp(double a, double b, double t) {
		return a + (b - a) * t;
	}

	private Geometry getOutputGeom(PShape outShape) {
		assertNotNull(outShape, "Output shape must not be null");
		Geometry outGeom = PGS_Conversion.fromPShape(outShape);
		assertEquals(2, outGeom.getNumGeometries(), "Output geometry must contain two geometries");
		assertEquals(2, outShape.getChildCount(), "Output PShape must have two children");
		return outGeom;
	}

	private void assertPolygonsAndHoleCounts(Geometry outGeom) {
		for (int i = 0; i < 2; i++) {
			assertTrue(outGeom.getGeometryN(i) instanceof Polygon, "Geometry " + i + " must be a Polygon");
			Polygon op = (Polygon) outGeom.getGeometryN(i);
			assertEquals(originalHoleCounts[i], op.getNumInteriorRing(), "Hole count should be preserved for polygon " + i);
		}
	}

	private void assertAreasDecreased(PShape outShape, String messagePrefix) {
		double outArea0 = PGS_ShapePredicates.area(outShape.getChild(0));
		double outArea1 = PGS_ShapePredicates.area(outShape.getChild(1));
		assertTrue(outArea0 < originalAreas[0], "Polygon 0 area should decrease " + messagePrefix);
		assertTrue(outArea1 < originalAreas[1], "Polygon 1 area should decrease " + messagePrefix);
	}
	@Test
	void testSmoothGaussianClosedLineString() {
		// a closed LineString (not a LinearRing), as emitted by contouring/line merging
		Coordinate[] cs = new Coordinate[101];
		for (int i = 0; i < 100; i++) {
			cs[i] = new Coordinate(500 + 200 * Math.cos(i * Math.PI / 50), 500 + 150 * Math.sin(i * Math.PI / 50));
		}
		cs[100] = cs[0];
		var smoothed = GaussianLineSmoothing.get(GF.createLineString(cs), 10);
		assertTrue(smoothed.isClosed());
		assertTrue(smoothed.getNumPoints() > 4);

		PShape closedContours = PGS_Contour.distanceField(PGS_Construction.createCircle(500, 500, 300), 30);
		assertFalse(PGS_Conversion.fromPShape(PGS_Morphology.smoothGaussian(closedContours, 8)).isEmpty());
	}

	@Test
	void testInterpolateReturnsPolygonAndChains() {
		PShape square = PGS_Construction.createRect(300, 300, 400, 400, 0);
		PShape circle = PGS_Construction.createCircle(500, 500, 220);
		PShape star = PGS_Construction.createStar(500, 500, 5, 100, 250, 1);

		PShape tween = PGS_Morphology.interpolate(square, circle, 0.5);
		assertTrue(PGS_Conversion.fromPShape(tween) instanceof Polygon);
		assertTrue(PGS_ShapePredicates.area(tween) > 0);

		// the output can be fed back in
		PShape chained = PGS_Morphology.interpolate(tween, star, 0.5);
		assertTrue(PGS_Conversion.fromPShape(chained) instanceof Polygon);
		assertTrue(PGS_ShapePredicates.area(chained) > 0);
	}

	@Test
	void testFieldWarpKeepsTransform() {
		for (boolean densify : new boolean[] { true, false }) {
			PShape square = PGS_Construction.createRect(0, 0, 100, 100, 0);
			square.translate(1000, 500);
			assertWarpedNear(square, densify);

			PShape group = PGS_Conversion.flatten(PGS_Construction.createRect(0, 0, 50, 100, 0), PGS_Construction.createRect(50, 0, 50, 100, 0));
			group.translate(1000, 500);
			assertWarpedNear(group, densify);

			PShape points = PGS_Conversion.toPointsPShape(new PVector(0, 0), new PVector(100, 0), new PVector(100, 100), new PVector(0, 100));
			points.translate(1000, 500);
			assertWarpedNear(points, densify);
		}
	}

	@Test
	void testFieldWarpTransformedMatchesUntransformed() {
		// a transformed shape should warp like the same shape having those coordinates
		PShape a = PGS_Construction.createRect(0, 0, 100, 100, 0);
		a.translate(1000, 500);
		PShape b = PGS_Construction.createRect(1000, 500, 100, 100, 0);
		for (boolean densify : new boolean[] { true, false }) {
			Geometry warpedA = PGS_Conversion.fromPShape(PGS_Morphology.fieldWarp(a, 20, 0.5, 0, densify, 1));
			Geometry warpedB = PGS_Conversion.fromPShape(PGS_Morphology.fieldWarp(b, 20, 0.5, 0, densify, 1));
			assertTrue(warpedA.equalsExact(warpedB, 1e-2), "densify=" + densify);
		}
	}

	@Test
	void testFieldWarpPrimitive() {
		PShape rect = new PShape(new PGraphics(), PConstants.RECT, 0, 0, 100, 100);
		rect.translate(1000, 500);
		assertWarpedNear(rect, false);
		Geometry warped = PGS_Conversion.fromPShape(PGS_Morphology.fieldWarp(rect, 10, 0.5, 0, false, 1));
		assertFalse(PGS_Conversion.fromPShape(rect).equalsExact(warped, 0.1));
	}

	private static void assertWarpedNear(PShape shape, boolean densify) {
		Geometry original = PGS_Conversion.fromPShape(shape);
		Geometry warped = PGS_Conversion.fromPShape(PGS_Morphology.fieldWarp(shape, 10, 0.5, 0, densify, 1));
		assertFalse(warped.isEmpty());
		assertTrue(original.getEnvelopeInternal().distance(warped.getEnvelopeInternal()) == 0, "densify=" + densify + " " + warped.getEnvelopeInternal());
		// at most magnitude=10 along each axis
		assertEquals(original.getEnvelopeInternal().getMinX(), warped.getEnvelopeInternal().getMinX(), 10.1);
		assertEquals(original.getEnvelopeInternal().getMaxY(), warped.getEnvelopeInternal().getMaxY(), 10.1);
	}

}
