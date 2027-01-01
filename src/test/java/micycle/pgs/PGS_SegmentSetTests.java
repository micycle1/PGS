package micycle.pgs;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;

import micycle.pgs.commons.PEdge;
import processing.core.PShape;
import processing.core.PVector;

class PGS_SegmentSetTests {

	@Test
	void testDissolve() {
		PVector p1 = new PVector(0, 0);
		PVector p2 = new PVector(10, 10);
		PVector p3 = new PVector(20, 20);
		PVector p4 = new PVector(30, 30);

		PEdge a = new PEdge(p1, p2);
		PEdge b = new PEdge(p2, p3);
		List<PEdge> edges = new ArrayList<>();
		edges.add(a);
		edges.add(b);
		edges.add(b); // note test duplicate edge

		PShape dissolved = PGS_SegmentSet.dissolve(edges);
		assertEquals(0, dissolved.getChildCount());
		assertEquals(3, dissolved.getVertexCount());

		PEdge c = new PEdge(p3, p4);
		edges.add(c);
		dissolved = PGS_SegmentSet.dissolve(edges);
		assertEquals(0, dissolved.getChildCount());
		assertEquals(4, dissolved.getVertexCount()); // a merged line of p1,p2,p3,p4

		PEdge d = new PEdge(p2, p4);
		edges.add(d); // add a branch to existing linestring
		dissolved = PGS_SegmentSet.dissolve(edges);
		assertEquals(2, dissolved.getChildCount()); // it's now 2 distinct merged linestrings
	}

	@Test
	void testToPShape() {
		PVector p1 = new PVector(0, 0);
		PVector p2 = new PVector(10, 10);
		PVector p3 = new PVector(20, 20);

		PEdge a = new PEdge(p1, p2);
		PEdge b = new PEdge(p2, p3);
		List<PEdge> edges = new ArrayList<>();
		edges.add(a);
		edges.add(b);

		PShape lines = PGS_SegmentSet.toPShape(edges);
		assertEquals(0, lines.getChildCount());
		assertEquals(4, lines.getVertexCount());

	}

	@Test
	void testInteriorSegmentsConcave() {
		// U shape, with a notch spanning x=[10,20], y=[0,20]
		PShape u = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(10, 0), new PVector(10, 20), new PVector(20, 20), new PVector(20, 0),
				new PVector(30, 0), new PVector(30, 30), new PVector(0, 30), new PVector(0, 0));

		PEdge inArm = new PEdge(2, 2, 8, 15);
		PEdge inBase = new PEdge(2, 25, 28, 25);
		PEdge acrossNotch = new PEdge(5, 10, 25, 10); // both endpoints inside, crosses the notch
		PEdge notchMouth = new PEdge(10, 0, 20, 0); // joins two vertices, but lies outside
		PEdge exiting = new PEdge(5, 5, 15, 5);
		PEdge outside = new PEdge(12, 5, 18, 5);
		PEdge farOutside = new PEdge(100, 100, 110, 110);
		PEdge throughVertices = new PEdge(5, 20, 25, 20); // runs along the notch base
		PEdge alongBoundary = new PEdge(0, 5, 0, 25);

		List<PEdge> segments = List.of(inArm, acrossNotch, inBase, notchMouth, exiting, outside, farOutside, throughVertices, alongBoundary);
		assertEquals(List.of(inArm, inBase, throughVertices, alongBoundary), PGS_SegmentSet.getPolygonInteriorSegments(segments, u));
	}

	@Test
	void testInteriorSegmentsHole() {
		List<PVector> shell = new ArrayList<>(List.of(new PVector(0, 0), new PVector(30, 0), new PVector(30, 30), new PVector(0, 30), new PVector(0, 0)));
		List<PVector> hole = new ArrayList<>(List.of(new PVector(10, 10), new PVector(20, 10), new PVector(20, 20), new PVector(10, 20), new PVector(10, 10)));
		PShape shape = PGS_Conversion.fromContours(shell, List.of(hole));

		PEdge beside = new PEdge(5, 5, 25, 5);
		PEdge acrossHole = new PEdge(5, 15, 25, 15);
		PEdge inHole = new PEdge(12, 15, 18, 15);

		assertEquals(List.of(beside), PGS_SegmentSet.getPolygonInteriorSegments(List.of(beside, acrossHole, inHole), shape));
	}

	@Test
	void testInteriorSegmentsGroup() {
		PShape left = PGS_Conversion.fromPVector(new PVector(0, 0), new PVector(10, 0), new PVector(10, 10), new PVector(0, 10), new PVector(0, 0));
		PShape middle = PGS_Conversion.fromPVector(new PVector(10, 0), new PVector(20, 0), new PVector(20, 10), new PVector(10, 10), new PVector(10, 0));
		PShape right = PGS_Conversion.fromPVector(new PVector(30, 0), new PVector(40, 0), new PVector(40, 10), new PVector(30, 10), new PVector(30, 0));
		PShape group = PGS_Conversion.flatten(left, middle, right);

		PEdge inOne = new PEdge(2, 2, 8, 8);
		PEdge acrossSharedEdge = new PEdge(5, 5, 15, 5);
		PEdge acrossGap = new PEdge(15, 5, 35, 5);

		assertEquals(List.of(inOne, acrossSharedEdge), PGS_SegmentSet.getPolygonInteriorSegments(List.of(inOne, acrossSharedEdge, acrossGap), group));
	}

}
