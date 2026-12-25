package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.SplittableRandom;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.util.AffineTransformation;

import processing.core.PShape;

/**
 * Checks {@link PGS_Morphology#minkSum(PShape, PShape)} and
 * {@link PGS_Morphology#minkDifference(PShape, PShape)} against their set
 * definitions: A ⊕ B = {a + b} and A ⊖ B = {x : B + x ⊆ A}.
 */
class PGS_MorphologyMinkowskiTests {

	private static final GeometryFactory GF = new GeometryFactory();
	private static final double EPS = 1e-6;

	@Test
	void minkSumTranslatesByAsymmetricAddend() {
		// sum with a unit square sitting at (10,10) must move the source to +10, not -10
		Polygon a = rect(0, 0, 1, 1);
		Polygon b = rect(10, 10, 11, 11);
		Geometry sum = sum(a, b);
		Envelope e = sum.getEnvelopeInternal();
		assertEquals(10, e.getMinX(), EPS);
		assertEquals(10, e.getMinY(), EPS);
		assertEquals(12, e.getMaxX(), EPS);
		assertEquals(12, e.getMaxY(), EPS);
		assertEquals(4, sum.getArea(), EPS);
	}

	@Test
	void minkSumKeepsConcavityOfAddend() {
		// U shape: 10x10 square with a 4-wide slot [3,7]x[3,10] cut from the top
		Polygon u = uShape();
		Geometry sum = sum(rect(0, 0, 1, 1), u);
		// U ⊕ unit square = 11x11 square minus slot [4,7]x[4,11]
		assertEquals(121 - 3 * 7, sum.getArea(), EPS);
	}

	/*
	 * Sources: "holed" is small, so it is partitioned and summed piece by piece;
	 * "dense" is the same shape with many (non-collinear) vertices, so its
	 * boundary is swept;
	 * "disc" is convex with large pieces, exercising the edge-merge convex sum.
	 */
	@ParameterizedTest
	@CsvSource({ "holed, 1.5, -0.5", "holed, 15, 7", "dense, 1.5, -0.5", "dense, 15, 7", "disc, 0.5, 0.5" }) // 15,7: addend far from origin
	void minkSumMatchesDefinition(String source, double dx, double dy) {
		Polygon a = GF.createPolygon(ring(0, 0, 12, 0, 12, 9, 7, 9, 7, 4, 4, 4, 4, 9, 0, 9, 0, 0), new LinearRing[] { ring(8, 1, 11, 1, 11, 3, 8, 3, 8, 1) });
		Polygon b = (Polygon) AffineTransformation.translationInstance(dx, dy).transform(star(5, 2.5, 1));
		if (source.equals("dense")) {
			a = (Polygon) a.buffer(0.3, 32); // rounded corners: hundreds of non-collinear vertices
		} else if (source.equals("disc")) {
			a = (Polygon) GF.createPoint(new Coordinate(6, 5)).buffer(5, 64);
			b = (Polygon) AffineTransformation.translationInstance(dx, dy).transform(star(8, 2.5, 1.5));
		}
		final Polygon src = a;
		Geometry sum = sum(src, b);
		Polygon bReflected = (Polygon) AffineTransformation.scaleInstance(-1, -1).transform(b);
		// p ∈ A ⊕ B  <=>  (p - B) ∩ A ≠ ∅
		assertMembership(sum, src.getEnvelopeInternal(), b.getEnvelopeInternal(), p -> {
			Geometry probe = AffineTransformation.translationInstance(p.x, p.y).transform(bReflected);
			return probe.intersects(src);
		});
	}

	@Test
	void minkDifferenceErodesByAsymmetricSubtrahend() {
		Polygon a = rect(0, 0, 10, 10);
		Polygon b = rect(1, 1, 2, 2);
		Geometry diff = diff(a, b);
		// {x : x + [1,2]^2 ⊆ [0,10]^2} = [-1,8]^2
		Envelope e = diff.getEnvelopeInternal();
		assertEquals(-1, e.getMinX(), EPS);
		assertEquals(-1, e.getMinY(), EPS);
		assertEquals(8, e.getMaxX(), EPS);
		assertEquals(8, e.getMaxY(), EPS);
	}

	@ParameterizedTest
	@CsvSource({ "0.5, 0.25", "-12, 9" })
	void minkDifferenceMatchesDefinition(double dx, double dy) {
		Polygon a = GF.createPolygon(ring(0, 0, 20, 0, 20, 16, 13, 16, 13, 7, 7, 7, 7, 16, 0, 16, 0, 0), new LinearRing[] { ring(14, 2, 17, 2, 17, 4, 14, 4, 14, 2) });
		Polygon b = (Polygon) AffineTransformation.translationInstance(dx, dy).transform(star(5, 2, 0.8));
		Geometry diff = diff(a, b);
		// x ∈ A ⊖ B  <=>  B + x ⊆ A
		assertMembership(diff, a.getEnvelopeInternal(), b.getEnvelopeInternal(), p -> {
			Geometry probe = AffineTransformation.translationInstance(p.x, p.y).transform(b);
			return a.covers(probe);
		});
	}

	private interface Membership {
		boolean contains(Coordinate p);
	}

	/**
	 * Samples points over the region the result could occupy and checks each one
	 * against the set definition, skipping points too close to the result's
	 * boundary to call.
	 */
	private static void assertMembership(Geometry result, Envelope a, Envelope b, Membership truth) {
		Envelope region = new Envelope(a.getMinX() - b.getMaxX() - 1, a.getMaxX() + b.getMaxX() + 1, a.getMinY() - b.getMaxY() - 1,
				a.getMaxY() + b.getMaxY() + 1);
		region.expandBy(Math.max(Math.abs(b.getMinX()), Math.abs(b.getMinY())));
		Geometry boundary = result.getBoundary();
		SplittableRandom r = new SplittableRandom(1337);
		int checked = 0, wrong = 0;
		String firstWrong = null;
		for (int i = 0; i < 3000; i++) {
			Coordinate c = new Coordinate(r.nextDouble(region.getMinX(), region.getMaxX()), r.nextDouble(region.getMinY(), region.getMaxY()));
			Point p = GF.createPoint(c);
			if (boundary.isWithinDistance(p, 1e-3)) {
				continue;
			}
			checked++;
			boolean expected = truth.contains(c);
			if (expected != result.contains(p)) {
				wrong++;
				if (firstWrong == null) {
					firstWrong = c + " expected inside=" + expected;
				}
			}
		}
		assertTrue(checked > 1000);
		assertEquals(0, wrong, "misclassified " + wrong + "/" + checked + " points, e.g. " + firstWrong);
	}

	private static Geometry sum(Geometry a, Geometry b) {
		return PGS_Conversion.fromPShape(PGS_Morphology.minkSum(PGS_Conversion.toPShape(a), PGS_Conversion.toPShape(b)));
	}

	private static Geometry diff(Geometry a, Geometry b) {
		return PGS_Conversion.fromPShape(PGS_Morphology.minkDifference(PGS_Conversion.toPShape(a), PGS_Conversion.toPShape(b)));
	}

	private static Polygon uShape() {
		return GF.createPolygon(ring(0, 0, 10, 0, 10, 10, 7, 10, 7, 3, 3, 3, 3, 10, 0, 10, 0, 0));
	}

	private static Polygon rect(double x0, double y0, double x1, double y1) {
		return GF.createPolygon(ring(x0, y0, x1, y0, x1, y1, x0, y1, x0, y0));
	}

	private static Polygon star(int points, double outer, double inner) {
		Coordinate[] c = new Coordinate[points * 2 + 1];
		for (int i = 0; i < points * 2; i++) {
			double r = i % 2 == 0 ? outer : inner;
			double t = Math.PI * i / points + 0.3;
			c[i] = new Coordinate(r * Math.cos(t), r * Math.sin(t));
		}
		c[points * 2] = c[0].copy();
		return GF.createPolygon(c);
	}

	private static LinearRing ring(double... xy) {
		Coordinate[] c = new Coordinate[xy.length / 2];
		for (int i = 0; i < c.length; i++) {
			c[i] = new Coordinate(xy[2 * i], xy[2 * i + 1]);
		}
		return GF.createLinearRing(c);
	}
}
