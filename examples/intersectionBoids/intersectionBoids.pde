// Boids example adapted from https://processing.org/examples/flocking.html
// This sketch computes a triangulation from points of intersection of a segment set, where segments are formed between pairs of boids
import processing.javafx.*;
import micycle.pgs.*;
import micycle.pgs.commons.PEdge;
import java.util.List;

final int BOIDS = 100;

Flock flock;
List<PEdge> segments;

void setup() {
  size(800, 800, FX2D);
  smooth();
  stroke(0, 200);
  strokeWeight(3);
  textAlign(LEFT, TOP);

  segments = new ArrayList<PEdge>();
  flock = new Flock();
  for (int i = 0; i < BOIDS; i++) {
    Boid b = new Boid(random(width), random(height));
    flock.addBoid(b);
    if (i % 2 == 1) {
      // The endpoints follow the boids as their positions change.
      segments.add(new PEdge(flock.boids.get(i - 1).position, b.position));
    }
  }
}

void draw() {
  background(255);

  flock.run();

  List<PVector> intersections = PGS_SegmentSet.intersections(segments);

  PShape t = PGS_Triangulation.delaunayTriangulation(new PShape(), intersections, false, 0, false); // triangulate intersection points
  PGS_Conversion.setAllFillColor(t, color(0, 50, 100, 50));
  PGS_Conversion.setAllStrokeColor(t, color(0, 50, 100), 1);
  shape(t);

  for (PEdge segment : segments) {
    stroke(0, 200, 0, 100);
    line(segment.a.x, segment.a.y, segment.b.x, segment.b.y);
    stroke(0, 100);
    point(segment.a.x, segment.a.y);
    point(segment.b.x, segment.b.y);
  }

  noStroke();
  fill(237, 50, 162, 150);
  for (PVector x : intersections) {
    ellipse(x.x, x.y, 10, 10);
  }

  fill(0);
  text("Intersections: " + intersections.size(), 0, 0);
}
