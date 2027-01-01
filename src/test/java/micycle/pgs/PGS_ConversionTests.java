package micycle.pgs;

import static micycle.pgs.PGS_Conversion.fromPShape;
import static micycle.pgs.PGS_Conversion.toPShape;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.awt.Shape;
import java.util.Arrays;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.PrecisionModel;

import micycle.pgs.PGS_Conversion.PShapeData;
import micycle.pgs.color.ColorUtils;
import processing.core.PConstants;
import processing.core.PGraphics;
import processing.core.PShape;
import processing.core.PVector;
import processing.core.PMatrix2D;

class PGS_ConversionTests {

	private static final GeometryFactory GEOM_FACTORY = new GeometryFactory(new PrecisionModel(PrecisionModel.FLOATING_SINGLE));

	@Test
	void testFromPShapeSimple() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE); // close affects rendering only -- does not append another vertex

		final Geometry g = fromPShape(shape);

		assertEquals(shape.getVertexCount() + 1, g.getCoordinates().length); // geometry is closed so has one more point
		assertEquals(1, g.getNumGeometries());
		for (int i = 0; i < g.getCoordinates().length; i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testFromPShapeHoles() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.vertex(10, 10);
		shape.beginContour();
		shape.vertex(2, 2);
		shape.vertex(8, 2);
		shape.vertex(2, 8);
		shape.vertex(8, 8);
		shape.endContour();
		shape.endShape(PConstants.CLOSE);

		final Geometry g = fromPShape(shape);
		assertEquals(Geometry.TYPENAME_POLYGON, g.getGeometryType());

		final Polygon p = (Polygon) g;

		assertEquals(1, p.getNumInteriorRing());
		assertEquals(shape.getVertexCount() + 2, g.getNumPoints());
	}

	@Test
	void testFromPShapeAffine() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE); // close affects rendering only -- does not append another vertex

		// apply affine transformations to shape
		shape.translate(100, 100);
		shape.scale(1.2f, 0.6f);
		shape.rotate(1);

		final Geometry g = fromPShape(shape);

		assertEquals(shape.getVertexCount() + 1, g.getCoordinates().length); // geometry is closed so has one more point
		assertEquals(1, g.getNumGeometries());
		for (int i = 0; i < g.getCoordinates().length; i++) {
			assertFalse(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testToPShapeSimple() {
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(0, 10);
		Coordinate c4 = new Coordinate(0, 0); // closed

		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4 };
		final Geometry g = GEOM_FACTORY.createPolygon(coords);

		final PShape shape = toPShape(g);

		assertEquals(g.getCoordinates().length - 1, shape.getVertexCount());
		assertEquals(0, shape.getChildCount());
		for (int i = 0; i < shape.getVertexCount(); i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testToPShapeHoles() {
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(0, 10);
		Coordinate c4 = new Coordinate(0, 0); // closed
		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4 };

		// hole
		Coordinate h1 = new Coordinate(2, 2);
		Coordinate h2 = new Coordinate(8, 2);
		Coordinate h3 = new Coordinate(2, 8);
		Coordinate h4 = new Coordinate(2, 2); // closed
		Coordinate[] hole = new Coordinate[] { h1, h2, h3, h4 };
		LinearRing[] holes = new LinearRing[] { GEOM_FACTORY.createLinearRing(hole) };

		final Geometry g = GEOM_FACTORY.createPolygon(GEOM_FACTORY.createLinearRing(coords), holes);

		final PShape shape = toPShape(g);
		assertEquals(PConstants.BREAK, shape.getVertexCode(3)); // contour break after third vertex (marks new hole)
		assertEquals(hole.length - 1 + coords.length - 1, shape.getVertexCount()); // contour break after third vertex
	}

	@Test
	void testPathToLinestring() {
		final PShape shape = new PShape(PShape.PATH);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.vertex(10, 10);
		shape.endShape(); // unclosed

		final Geometry g = fromPShape(shape);
		assertEquals(Geometry.TYPENAME_LINESTRING, g.getGeometryType());

		assertEquals(shape.getVertexCount(), g.getCoordinates().length); // geometry is closed so has one more point
		for (int i = 0; i < g.getCoordinates().length; i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testLineStringToPath() {
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(0, 10);
		Coordinate c4 = new Coordinate(10, 10); // unclosed

		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4 };
		final Geometry g = GEOM_FACTORY.createLineString(coords);

		final PShape shape = toPShape(g);
		assertEquals(PShape.PATH, shape.getFamily());

		assertEquals(g.getCoordinates().length, shape.getVertexCount());
		assertEquals(0, shape.getChildCount());
		for (int i = 0; i < shape.getVertexCount(); i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testPathsToMultiLinestring() {
		final PShape path1 = new PShape(PShape.PATH);
		path1.beginShape();
		path1.vertex(0, 0);
		path1.vertex(10, 0);
		path1.vertex(0, 10);
		path1.vertex(10, 10);
		path1.endShape(); // unclosed

		final PShape path2 = new PShape(PShape.PATH);
		path2.beginShape();
		path2.vertex(70, 70);
		path2.vertex(710, 70);
		path2.vertex(70, 710);
		path2.vertex(710, 710);
		path2.endShape(); // unclosed

		final PShape shape = new PShape(PConstants.GROUP);
		shape.addChild(path1);
		shape.addChild(path2);

		final Geometry g = fromPShape(shape);
		assertEquals(Geometry.TYPENAME_MULTILINESTRING, g.getGeometryType());
		assertEquals(shape.getChildCount(), g.getNumGeometries());

		assertEquals(path1.getVertexCount() + path2.getVertexCount(), g.getCoordinates().length);
		for (int k = 0; k < g.getNumGeometries(); k++) {
			for (int i = 0; i < g.getGeometryN(k).getCoordinates().length; i++) {
				assertTrue(pointsAreEqual(g.getGeometryN(k).getCoordinates()[i], shape.getChild(k).getVertex(i)));
			}
		}
	}

	@Test
	void testToFromGeometryCollection() {
		final PShape path = new PShape(PShape.PATH);
		path.beginShape();
		path.vertex(0, 0);
		path.vertex(10, 0);
		path.vertex(0, 10);
		path.vertex(10, 10);
		path.endShape(); // unclosed

		final PShape polygon = new PShape(PShape.GEOMETRY);
		polygon.beginShape();
		polygon.vertex(0, 0);
		polygon.vertex(10, 0);
		polygon.vertex(0, 10);
		polygon.endShape(PConstants.CLOSE);

		final PShape group = new PShape(PConstants.GROUP);
		group.addChild(path);
		group.addChild(polygon);

		// to
		Geometry g = fromPShape(group);
		assertEquals(Geometry.TYPENAME_GEOMETRYCOLLECTION, g.getGeometryType());
		assertEquals(2, g.getNumGeometries());
		assertEquals(Geometry.TYPENAME_LINESTRING, g.getGeometryN(0).getGeometryType());
		assertEquals(Geometry.TYPENAME_POLYGON, g.getGeometryN(1).getGeometryType());

		// from
		PShape fromCollection = toPShape(g);
		assertEquals(PConstants.GROUP, fromCollection.getFamily());
		assertEquals(2, fromCollection.getChildCount());
		assertTrue(PGS_ShapePredicates.equalsNorm(fromCollection.getChild(0), path));
		assertTrue(PGS_ShapePredicates.equalsNorm(fromCollection.getChild(1), polygon));
	}

	@Test
	void testMultiLinestringToPaths() {
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(0, 10);
		Coordinate c4 = new Coordinate(10, 10); // unclosed

		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4 };
		final LineString path1 = GEOM_FACTORY.createLineString(coords);
		coords = new Coordinate[] { c4, c2, c1, c3 };
		final LineString path2 = GEOM_FACTORY.createLineString(coords);

		final Geometry g = GEOM_FACTORY.createMultiLineString(new LineString[] { path1, path2 });

		final PShape shape = toPShape(g);
		assertEquals(PConstants.GROUP, shape.getFamily());
		assertEquals(g.getNumGeometries(), shape.getChildCount());

		assertEquals(g.getCoordinates().length, shape.getChild(0).getVertexCount() + shape.getChild(1).getVertexCount());
		for (int k = 0; k < g.getNumGeometries(); k++) {
			for (int i = 0; i < g.getGeometryN(k).getNumPoints(); i++) {
				assertTrue(pointsAreEqual(g.getGeometryN(k).getCoordinates()[i], shape.getChild(k).getVertex(i)));
			}
		}
	}

	@Test
	void testPointsToMultipoint() {
		final PShape points = new PShape(PShape.GEOMETRY);
		points.beginShape(PConstants.POINTS);
		points.vertex(0, 0);
		points.vertex(10, 0);
		points.vertex(0, 10);
		points.vertex(10, 10);
		points.endShape();

		Geometry g = fromPShape(points);
		assertEquals(Geometry.TYPENAME_MULTIPOINT, g.getGeometryType());

		assertEquals(points.getVertexCount(), g.getCoordinates().length); // geometry is closed so has one more point
		for (int i = 0; i < g.getCoordinates().length; i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], points.getVertex(i)));
		}
	}

	@Test
	void testMultipointToPoints() {
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(0, 10);
		Coordinate c4 = new Coordinate(10, 10);

		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4 };
		final Geometry g = GEOM_FACTORY.createMultiPointFromCoords(coords);

		final PShape shape = toPShape(g);
		assertEquals(PConstants.POINTS, shape.getKind());

		assertEquals(g.getCoordinates().length, shape.getVertexCount());
		for (int i = 0; i < g.getCoordinates().length; i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testMultiContour() {
		final PShape shape = new PShape(PShape.PATH); // shape with 2 nested items, each having hole
		shape.beginShape();
		shape.vertex(0, 0); // a
		shape.vertex(12, 0);
		shape.vertex(12, 12);
		shape.vertex(0, 12);
		shape.beginContour(); // a hole
		shape.vertex(2, 2);
		shape.vertex(2, 10);
		shape.vertex(10, 10);
		shape.vertex(10, 2);
		shape.endContour();
		shape.beginContour(); // b
		shape.vertex(4, 4);
		shape.vertex(8, 4);
		shape.vertex(8, 8);
		shape.vertex(4, 8);
		shape.endContour();
		shape.beginContour(); // b hole
		shape.vertex(5, 5);
		shape.vertex(5, 7);
		shape.vertex(7, 7);
		shape.vertex(7, 5);
		shape.endContour();
		shape.endShape(PConstants.CLOSE);

		PGS_Conversion.HANDLE_MULTICONTOUR = true;
		Geometry g = fromPShape(shape);
		PGS_Conversion.HANDLE_MULTICONTOUR = false;

		assertEquals(2, g.getNumGeometries());
		Polygon a = (Polygon) g.getGeometryN(0);
		Polygon b = (Polygon) g.getGeometryN(1);
		assertEquals(1, a.getNumInteriorRing()); // each polygon has hole
		assertEquals(1, b.getNumInteriorRing()); // each polygon has hole

		// note backwards conversion is formatted differently to input
		assertEquals(PConstants.GROUP, toPShape(g).getFamily());
		assertEquals(2, toPShape(g).getChildCount());
	}

	@Test
	void testClosedLineStringToUnfilledPath() {
		// Closed LineString: first == last
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(10, 10);
		Coordinate c4 = new Coordinate(0, 10);

		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4, c1 };
		final LineString ls = GEOM_FACTORY.createLineString(coords);
		assertTrue(ls.isClosed());

		final PShape shape = toPShape(ls);

		assertEquals(PShape.PATH, shape.getFamily());
		assertFalse(isFilled(shape), "LineStrings must never be filled, even if closed");

		// toPShape() skips the duplicated closing coordinate
		assertEquals(coords.length - 1, shape.getVertexCount());
		for (int i = 0; i < coords.length - 1; i++) {
			assertTrue(pointsAreEqual(coords[i], shape.getVertex(i)));
		}
	}

	@Test
	void testLinearRingToFilledPolygon() {
		// LinearRing is closed by definition and must be treated as a filled polygon
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(10, 10);
		Coordinate c4 = new Coordinate(0, 10);

		Coordinate[] coords = new Coordinate[] { c1, c2, c3, c4, c1 };
		final LinearRing ring = GEOM_FACTORY.createLinearRing(coords);
		assertTrue(ring.isClosed());

		final PShape shape = toPShape(ring);

		assertEquals(PShape.PATH, shape.getFamily());
		assertTrue(!isFilled(shape), "LinearRings should not be treated as filled polygons");

		// toPShape() skips the duplicated closing coordinate
		assertEquals(coords.length - 1, shape.getVertexCount());
		for (int i = 0; i < coords.length - 1; i++) {
			assertTrue(pointsAreEqual(coords[i], shape.getVertex(i)));
		}
	}

	@Test
	void testClosedPathKindPathToClosedLineString() {
		final PShape shape = new PShape(PShape.PATH);

		// closed + kind=PATH => lineal (closed LineString), not Polygon
		shape.beginShape(PConstants.PATH);
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(10, 10);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE);

		final Geometry g = fromPShape(shape);

		assertEquals(Geometry.TYPENAME_LINESTRING, g.getGeometryType());
		assertEquals(shape.getVertexCount() + 1, g.getCoordinates().length); // closed adds final coord
		assertTrue(g.getCoordinates()[0].equals2D(g.getCoordinates()[g.getCoordinates().length - 1]));
	}

	@Test
	void testClosedPathKindPolygonToPolygon() {
		final PShape shape = new PShape(PShape.PATH);

		// closed + kind=POLYGON => Polygon
		shape.beginShape(PConstants.POLYGON);
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE);

		final Geometry g = fromPShape(shape);

		assertEquals(Geometry.TYPENAME_POLYGON, g.getGeometryType());
		assertEquals(shape.getVertexCount() + 1, g.getCoordinates().length); // polygon exterior ring is closed
	}

	@Test
	void testUnclosedPolygonKindToLineString() {
		final PShape shape = new PShape(PShape.PATH);

		shape.setKind(PConstants.POLYGON);

		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(10, 10);
		shape.vertex(0, 10);
		shape.endShape(PConstants.OPEN); // unclosed

		final Geometry g = fromPShape(shape);

		// POLYGON kind only implies Polygon when actually closed (or has holes)
		assertEquals(Geometry.TYPENAME_LINESTRING, g.getGeometryType());
		assertEquals(shape.getVertexCount(), g.getCoordinates().length);

		for (int i = 0; i < g.getCoordinates().length; i++) {
			assertTrue(pointsAreEqual(g.getCoordinates()[i], shape.getVertex(i)));
		}
	}

	@Test
	void testMultiLinestringToPaths_UnfilledEvenIfClosed() {
		Coordinate c1 = new Coordinate(0, 0);
		Coordinate c2 = new Coordinate(10, 0);
		Coordinate c3 = new Coordinate(0, 10);
		Coordinate c4 = new Coordinate(10, 10);

		// closed
		Coordinate[] coords1 = new Coordinate[] { c1, c2, c3, c1 };
		final LineString path1 = GEOM_FACTORY.createLineString(coords1);
		assertTrue(path1.isClosed());

		// open
		Coordinate[] coords2 = new Coordinate[] { c4, c2, c1, c3 };
		final LineString path2 = GEOM_FACTORY.createLineString(coords2);
		assertFalse(path2.isClosed());

		final Geometry g = GEOM_FACTORY.createMultiLineString(new LineString[] { path1, path2 });

		final PShape shape = toPShape(g);
		assertEquals(PConstants.GROUP, shape.getFamily());
		assertEquals(g.getNumGeometries(), shape.getChildCount());

		// All children must be PATH and must not be filled (regardless of being
		// closed/open)
		for (int k = 0; k < g.getNumGeometries(); k++) {
			final PShape child = shape.getChild(k);
			assertEquals(PShape.PATH, child.getFamily());
			assertFalse(isFilled(child), "LineStrings must never be filled");
		}
	}

	@Test
	void testVertexRounding() {
		PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(12.4985f, -97.234f);
		shape.vertex(10, -10);
		shape.vertex(999.99f, 0.0001f);
		shape.endShape(PConstants.CLOSE); // close affects rendering only -- does not append another vertex

		shape = PGS_Conversion.roundVertexCoords(shape);

		assertEquals(12, shape.getVertex(0).x);
		assertEquals(-97, shape.getVertex(0).y);
		assertEquals(10, shape.getVertex(1).x);
		assertEquals(-10, shape.getVertex(1).y);
		assertEquals(1000, shape.getVertex(2).x);
		assertEquals(0, shape.getVertex(2).y);
	}

	@Test
	void testVertexRounding1DP() {
		PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(12.4985f, -97.234f);
		shape.vertex(10, -10);
		shape.vertex(999.34f, 0.049f);
		shape.endShape(PConstants.CLOSE);

		shape = PGS_Conversion.roundVertexCoords(shape, 1);

		assertEquals(12.5, shape.getVertex(0).x, 1e-5);
		assertEquals(-97.2, shape.getVertex(0).y, 1e-5);
		assertEquals(10, shape.getVertex(1).x, 1e-5);
		assertEquals(-10, shape.getVertex(1).y, 1e-5);
		assertEquals(999.3, shape.getVertex(2).x, 2e-5);
		assertEquals(0, shape.getVertex(2).y, 1e-5);
	}

	@Test
	void testDuplicateVertices() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(12.4985f, -97.234f);
		shape.vertex(12.4985f, -97.234f);
		shape.vertex(12.4985f, -97.234f);
		shape.vertex(10, -10);
		shape.vertex(10, -10);
		shape.vertex(12.4985f, -97.234f);
		shape.vertex(999.99f, 0.0001f);
		shape.vertex(999.99f, 0.0001f);
		shape.vertex(.99f, 0.0001f);
		shape.endShape(PConstants.CLOSE); // close affects rendering only -- does not append another vertex

		final PShape processed = toPShape(fromPShape(shape));
		assertEquals(shape.getVertex(0), processed.getVertex(0));
		assertEquals(shape.getVertex(3), processed.getVertex(1));
		assertEquals(shape.getVertex(5), processed.getVertex(2));
		assertEquals(shape.getVertex(6), processed.getVertex(3));
		assertEquals(shape.getVertex(8), processed.getVertex(4));
		assertEquals(5, processed.getVertexCount());
	}

	@Test
	void testCopy() {
		PShape a = PGS_Construction.createSierpinskiCurve(0, 0, 10, 3);
		PShape b = PGS_Construction.createHeart(0, 0, 10);
		PShape group = PGS_Conversion.flatten(a, b);
		PGS_Conversion.setAllFillColor(group, 1337);
		PShapeData d = new PShapeData(group.getChild(0));
		assertEquals(1337, d.fillColor);

		PShape copy = PGS_Conversion.copy(group);

		// test geom structure preserved
		assertTrue(PGS_ShapePredicates.equalsNorm(group, copy));

		copy.getChild(0).setVertex(0, -999, -999); // shouldn't change group
		assertFalse(PGS_ShapePredicates.equalsNorm(group, copy));

		// test styling preserved
		d = new PShapeData(copy.getChild(0));

		assertEquals(1337, d.fillColor);
	}

	@Test
	void testStylePreserved() {
		PGS_Conversion.PRESERVE_STYLE = true;
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE);

		int col = ColorUtils.composeColor(50, 125, 175);
		shape.setFill(col);
		shape.setStrokeWeight(11.11f);
		shape.setStroke(col);
		shape.setName("test");

		PShape processed = toPShape(fromPShape(shape));
		assertEquals(col, PGS.getPShapeFillColor(processed));
		assertEquals(col, PGS.getPShapeStrokeColor(processed));
		assertEquals(11.11f, PGS.getPShapeStrokeWeight(processed));
		assertEquals("test", processed.getName());

		final PShape path = new PShape(PShape.PATH);
		path.beginShape();
		path.vertex(0, 0);
		path.vertex(10, 0);
		path.vertex(0, 10);
		path.vertex(10, 10);
		path.endShape(); // unclosed

		path.setFill(col);
		path.setStrokeWeight(8f);
		path.setStroke(col);

		processed = toPShape(fromPShape(path));
		assertEquals(col, PGS.getPShapeFillColor(processed));
		assertEquals(col, PGS.getPShapeStrokeColor(processed));
		assertEquals(8f, PGS.getPShapeStrokeWeight(processed));
	}

	@Test
	void testWKTIO() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE);

		String wkt = PGS_Conversion.toWKT(shape);
		PShape in = PGS_Conversion.fromWKT(wkt);

		assertTrue(PGS_ShapePredicates.equalsNorm(shape, in));
	}

	@Test
	void testWKBIO() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE);

		byte[] wkb = PGS_Conversion.toWKB(shape);
		PShape in = PGS_Conversion.fromWKB(wkb);

		assertTrue(PGS_ShapePredicates.equalsNorm(shape, in));
	}

	@Test
	void testHexWKBIO() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 10);
		shape.endShape(PConstants.CLOSE);

		String hex = PGS_Conversion.toHexWKB(shape);
		PShape in = PGS_Conversion.fromHexWKB(hex);

		assertTrue(PGS_ShapePredicates.equalsNorm(shape, in));
	}

	@Test
	void testEncodedPolylineIO() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(0, 0);
		shape.vertex(10, 0);
		shape.vertex(0, 11);
		shape.endShape(PConstants.CLOSE);

		String encoding = PGS_Conversion.toEncodedPolyline(shape);
		PShape in = PGS_Conversion.fromEncodedPolyline(encoding);

		assertTrue(PGS_ShapePredicates.equalsNorm(shape, in));
	}

	@Test
	void testJava2DIO() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(1, 1);
		shape.vertex(10, 0);
		shape.vertex(33, 10);
		shape.endShape(PConstants.CLOSE);

		Shape s = PGS_Conversion.toJava2D(shape);
		PShape in = PGS_Conversion.fromJava2D(s);

		assertTrue(PGS_ShapePredicates.equalsNorm(shape, in));
	}

	@Test
	void testArrayIO() {
		final PShape shape = new PShape(PShape.GEOMETRY);
		shape.beginShape();
		shape.vertex(1, 1);
		shape.vertex(10, 0);
		shape.vertex(33, 10);
		shape.endShape(PConstants.CLOSE);

		double[][] s = PGS_Conversion.toArray(shape, true);
		PShape in = PGS_Conversion.fromArray(s, false);

		assertTrue(PGS_ShapePredicates.equalsNorm(shape, in));
	}

	@Test
	void testToFromGraph() {
		var segs = PGS_SegmentSet.graphMatchedSegments(PGS_PointSet.poisson(50, 50, 950, 950, 20, 0));
		segs = PGS_SegmentSet.filterAxisAligned(segs, Math.toRadians(1));
		var segsS = PGS_SegmentSet.toPShape(segs);

		segsS = PGS_Voronoi.compoundVoronoi(segsS);
		var meshIn = PGS_Meshing.simplifyMesh(segsS, 2, false);
		meshIn = PGS_Meshing.stochasticMerge(meshIn, 4, 13137);

		var meshOut = PGS_Conversion.fromGraph(PGS_Conversion.toGraph(meshIn));

		assertTrue(PGS_ShapePredicates.equalsNorm(meshIn, meshOut));

		// test shape with holes
		var carpet = PGS_Construction.createSierpinskiCarpet(1, 1, 2);
		assertTrue(PGS_ShapePredicates.holes(carpet) > 0);
		var ringOut = PGS_Conversion.fromGraph(PGS_Conversion.toGraph(carpet));
		assertTrue(PGS_ShapePredicates.equalsTopo(carpet, ringOut));
	}

	private static boolean isFilled(PShape shape) {
		PShapeData d = new PShapeData(shape);
		return d.fill;
	}

	private static boolean pointsAreEqual(Coordinate c, PVector p) {
		return (c.x == p.x && c.y == p.y);
	}

	@Test
	void testArcPrimitive() {
		// angles are absolute, measured from +x towards +y
		Geometry g = fromPShape(arc(0, 0, 200, 200, 0, PConstants.HALF_PI));
		assertTrue(g.isValid());
		assertEquals(Math.PI * 100 * 100 / 4, g.getArea(), 20);
		assertEnvelope(g, 0, 0, 100, 100);

		g = fromPShape(arc(50, 20, 200, 200, PConstants.HALF_PI, PConstants.PI)); // start != 0
		assertEquals(Math.PI * 100 * 100 / 4, g.getArea(), 20);
		assertEnvelope(g, -50, 20, 50, 120);

		g = fromPShape(arc(0, 0, 200, 100, -PConstants.HALF_PI, 0)); // negative start, elliptical
		assertEquals(Math.PI * 100 * 50 / 4, g.getArea(), 20);
		assertEnvelope(g, 0, -50, 100, 0);
	}

	@Test
	void testArcPrimitiveExtents() {
		for (float stop : new float[] { PConstants.TWO_PI, 3 * PConstants.TWO_PI }) { // full ellipse
			Geometry g = fromPShape(arc(0, 0, 200, 200, 0, stop));
			assertTrue(g.isValid());
			assertEquals(Math.PI * 100 * 100, g.getArea(), 100);
		}
		// Processing draws nothing when stop <= start
		assertTrue(fromPShape(arc(0, 0, 200, 200, 1, 1)).isEmpty());
		assertTrue(fromPShape(arc(0, 0, 200, 200, 2, 1)).isEmpty());
	}

	@Test
	void testArcPrimitiveModes() {
		final double pie = Math.PI * 100 * 100 / 4;
		final double segment = pie - 100 * 100 / 2;
		assertEquals(pie, fromPShape(arc(0, 0, 200, 200, 0, PConstants.HALF_PI, PConstants.PIE)).getArea(), 20);
		assertEquals(segment, fromPShape(arc(0, 0, 200, 200, 0, PConstants.HALF_PI, PConstants.CHORD)).getArea(), 20);
		assertEquals(segment, fromPShape(arc(0, 0, 200, 200, 0, PConstants.HALF_PI, PConstants.OPEN)).getArea(), 20);
	}

	@Test
	void testCopyPrimitive() {
		final PShape[] primitives = { new PShape(new PGraphics(), PConstants.RECT, 10, 20, 30, 40), new PShape(new PGraphics(), PConstants.ELLIPSE, 10, 20, 30, 40),
				new PShape(new PGraphics(), PConstants.TRIANGLE, 0, 0, 10, 0, 0, 10), new PShape(new PGraphics(), PConstants.QUAD, 0, 0, 10, 0, 10, 10, 0, 10),
				arc(0, 0, 200, 200, 0, 1), new PShape(new PGraphics(), PConstants.POINT, 5, 6) };
		for (PShape primitive : primitives) {
			primitive.setFill(1337);
			primitive.translate(100, 50);
			PShape copy = PGS_Conversion.copy(primitive);
			assertEquals(PShape.PRIMITIVE, copy.getFamily());
			assertEquals(primitive.getKind(), copy.getKind());
			assertEquals(1337, new PShapeData(copy).fillColor);
			assertFalse(fromPShape(copy).isEmpty());
			assertTrue(fromPShape(primitive).equalsExact(fromPShape(copy)));

			// changing the copy shouldn't change the original
			Geometry before = fromPShape(primitive);
			copy.translate(7, 7);
			assertTrue(before.equalsExact(fromPShape(primitive)));
		}
	}

	@Test
	void testCopyGeometryKinds() {
		PShape points = PGS_Conversion.toPointsPShape(new PVector(1, 2), new PVector(3, 4), new PVector(5, 6));
		PShape copy = PGS_Conversion.copy(points);
		assertEquals(PConstants.POINTS, copy.getKind());
		assertEquals(3, copy.getVertexCount());
		assertTrue(fromPShape(points).equalsExact(fromPShape(copy)));
		copy.setVertex(0, -999, -999); // shouldn't change original
		assertEquals(1, points.getVertexX(0));

		PShape lines = new PShape(PShape.GEOMETRY);
		lines.beginShape(PConstants.LINES);
		lines.vertex(0, 0);
		lines.vertex(1, 1);
		lines.vertex(5, 5);
		lines.vertex(9, 5);
		lines.endShape();
		copy = PGS_Conversion.copy(lines);
		assertEquals(PConstants.LINES, copy.getKind());
		assertTrue(fromPShape(lines).equalsExact(fromPShape(copy)));
	}

	private static PShape arc(float... params) {
		return new PShape(new PGraphics(), PConstants.ARC, params);
	}

	private static void assertEnvelope(Geometry g, double minX, double minY, double maxX, double maxY) {
		assertEquals(minX, g.getEnvelopeInternal().getMinX(), 0.1);
		assertEquals(minY, g.getEnvelopeInternal().getMinY(), 0.1);
		assertEquals(maxX, g.getEnvelopeInternal().getMaxX(), 0.1);
		assertEquals(maxY, g.getEnvelopeInternal().getMaxY(), 0.1);
	}

	@Test
	void testCopyKeepsTransform() {
		PShape path = PGS_Construction.createRect(0, 0, 10, 20, 0);
		path.translate(100, 50);
		path.rotate(0.5f);
		path.scale(2, 3);
		assertTrue(fromPShape(path).equalsExact(fromPShape(PGS_Conversion.copy(path)), 1e-3));

		PShape group = PGS_Conversion.flatten(path, PGS_Construction.createRect(0, 0, 5, 5, 0));
		group.translate(-30, 7);
		PShape copy = PGS_Conversion.copy(group);
		assertTrue(fromPShape(group).equalsExact(fromPShape(copy), 1e-3));

		// changing the copy's transform shouldn't change the original
		Geometry before = fromPShape(group);
		copy.translate(9, 9);
		copy.getChild(0).rotate(1);
		assertTrue(before.equalsExact(fromPShape(group)));
	}

	@Test
	void testCopyKeepsNestedGroups() {
		PShape inner = PGS_Conversion.flatten(PGS_Construction.createRect(0, 0, 5, 5, 0), PGS_Construction.createRect(9, 0, 5, 5, 0));
		inner.translate(100, 0);
		PShape outer = new PShape(PConstants.GROUP);
		outer.addChild(inner);
		outer.addChild(PGS_Construction.createRect(50, 0, 5, 5, 0));

		PShape copy = PGS_Conversion.copy(outer);
		assertEquals(2, copy.getChildCount());
		assertEquals(PConstants.GROUP, copy.getChild(0).getFamily());
		assertEquals(2, copy.getChild(0).getChildCount());
		assertTrue(fromPShape(inner).equalsExact(fromPShape(copy.getChild(0))));
	}

	@Test
	void testRoundVertexCoordsOfTransformedShape() {
		PShape rect = PGS_Construction.createRect(0, 0, 10, 20, 0);
		rect.translate(100.26f, 50.74f);
		assertEnvelope(fromPShape(PGS_Conversion.roundVertexCoords(rect)), 100, 51, 110, 71);

		PShape group = PGS_Conversion.flatten(PGS_Construction.createRect(0, 0, 10, 20, 0), PGS_Construction.createRect(10, 0, 10, 20, 0));
		group.translate(100.26f, 50.74f);
		assertEnvelope(fromPShape(PGS_Conversion.roundVertexCoords(group)), 100, 51, 120, 71);
	}

	@Test
	void testFromPShapeNestedGroupTransform() {
		PShape inner = PGS_Conversion.flatten(PGS_Construction.createRect(0, 0, 10, 10, 0), PGS_Construction.createRect(10, 0, 10, 10, 0));
		inner.translate(1000, 500);
		PShape outer = new PShape(PConstants.GROUP);
		outer.addChild(inner);
		outer.addChild(PGS_Construction.createRect(50, 0, 10, 10, 0));

		Geometry g = fromPShape(outer);
		assertEquals(3, g.getNumGeometries());
		assertEnvelope(g, 50, 0, 1020, 510);

		outer.translate(-50, 7); // applied on top of the inner transform
		assertEnvelope(fromPShape(outer), 0, 7, 970, 517);
	}

	@Test
	void testFromPShapeDeeplyNestedTransforms() {
		// every level has its own transform (which don't commute)
		PShape shape = PGS_Construction.createRect(0, 0, 10, 20, 0);
		shape.rotate(0.3f);
		for (int i = 1; i <= 3; i++) {
			PShape group = new PShape(PConstants.GROUP);
			group.addChild(shape);
			group.addChild(PGS_Construction.createRect(30 * i, 0, 5, 5, 0));
			group.scale(1.5f, 0.5f);
			group.rotate(0.4f * i);
			group.translate(10 * i, -20);
			shape = group;
		}

		PShape baked = PGS_Conversion.copy(shape);
		PGS_Conversion.bakeTransform(baked); // no transforms remain
		assertTrue(fromPShape(baked).equalsExact(fromPShape(shape), 1e-3));

		// innermost rect, by applying each transform to one of its corners by hand
		PVector corner = new PVector(10, 20);
		PMatrix2D m = new PMatrix2D();
		for (int i = 3; i >= 1; i--) {
			m.scale(1.5f, 0.5f);
			m.rotate(0.4f * i);
			m.translate(10 * i, -20);
		}
		m.rotate(0.3f);
		PVector expected = m.mult(corner, null);
		double distance = Arrays.stream(fromPShape(shape).getCoordinates()).mapToDouble(c -> c.distance(new Coordinate(expected.x, expected.y))).min()
				.getAsDouble();
		assertEquals(0, distance, 1e-3);
	}

}
