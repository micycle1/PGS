// Hull Bloom — click to regrow the Voronoi cells inside PGS.
import micycle.pgs.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.algorithm.Area;

long seed = 1;
int[] ramp = { 0xff3c5a96, 0xff5aaab4, 0xfff0c878, 0xfff06e50 };

void setup() {
  size(1500, 560);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

void draw() {
  background(18, 22, 36);
  PFont font = createFont("Serif.bold", 300);
  String word = "PGS";
  for (int i = 0; i < word.length(); i++) {
    PShape glyph = PGS_Conversion.toPShape(PGS_Conversion.fromPShape(font.getShape(word.charAt(i))));
    bloom(glyph, 250 + 500*i, height/2, seed + i);
  }
}

void bloom(PShape glyph, float x, float y, long siteSeed) {
  // Fit each letter into its own circle.
  glyph = PGS_Transformation.resizeByHeight(glyph, 310);
  glyph = PGS_Transformation.translateEnvelopeTo(glyph, x, y);
  glyph = PGS_Processing.densify(glyph, 3);
  PVector center = new PVector();
  PGS_Optimisation.minimumBoundingCircle(glyph, center);
  center.z = 0; // The third coordinate holds the radius.

  PShape lace = perforate(glyph, x, y, siteSeed);

  // Inset the hull slightly so the handles lie inside the mesh.
  PShape hull = PGS_Hull.convexHull(PGS_Morphology.buffer(glyph, -1));
  var pins = PGS_PointSet.prunePointsWithinDistance(PGS_Conversion.toPVector(hull), 6);
  float radius = 221;
  noFill();
  stroke(200, 210, 230, 90);
  strokeWeight(1);
  circle(center.x, center.y, 2 * radius);
  ArrayList<PVector> targets = new ArrayList<>();
  for (PVector pin : pins) {
    PVector target = PVector.sub(pin, center).setMag(radius).add(center);
    targets.add(target);
    line(pin.x, pin.y, target.x, target.y);
  }

  // Draw the outer outlines first, then fill the least stretched letter.
  Polygon original = (Polygon) PGS_Conversion.fromPShape(lace);
  for (int step = 8; step >= 2; step--) {
    float t = step / 8f;
    ArrayList<PVector> moved = new ArrayList<>();
    for (int i = 0; i < pins.size(); i++) moved.add(PVector.lerp(pins.get(i), targets.get(i), t));
    PShape deformed = PGS_Morphology.arapDeform(lace, pins, moved);
    Polygon result = (Polygon) PGS_Conversion.fromPShape(deformed);
    if (step > 2) {
      stroke(shade(t));
      ring(result.getExteriorRing());
    } else {
      fillLetter(original, result);
    }
  }
}

PShape perforate(PShape glyph, float x, float y, long siteSeed) {
  // Only punch out cells fully contained in the letter.
  double[] bounds = { x-240, y-240, x+240, y+240 };
  var sites = PGS_PointSet.poisson(bounds[0], bounds[1], bounds[2], bounds[3], 12, siteSeed);
  PShape cells = PGS_Voronoi.innerVoronoi(sites, bounds, 2);
  PShape inset = PGS_Morphology.buffer(glyph, -2);
  ArrayList<PShape> holes = new ArrayList<>();
  for (PShape cell : cells.getChildren()) {
    PShape hole = PGS_Morphology.buffer(cell, -1);
    if (hole != null && PGS_ShapePredicates.contains(inset, hole)) holes.add(hole);
  }
  return PGS_ShapeBoolean.subtract(glyph, PGS_Conversion.flatten(holes));
}

void fillLetter(Polygon original, Polygon result) {
  noStroke();
  fill(236, 228, 210);
  ring(result.getExteriorRing());
  // Colour small cells by their change in area. Leave the opening in P dark.
  for (int i = 0; i < result.getNumInteriorRing(); i++) {
    LineString hole = result.getInteriorRingN(i);
    double area = Area.ofRing(hole.getCoordinates());
    double rest = Area.ofRing(original.getInteriorRingN(i).getCoordinates());
    float strain = (float) Math.log(area / rest);
    fill(area > 1000 ? color(18, 22, 36) : shade(0.5f + 1.5f * strain));
    ring(hole);
  }
}

void ring(LineString outline) {
  beginShape();
  for (Coordinate p : outline.getCoordinates()) vertex((float) p.x, (float) p.y);
  endShape(CLOSE);
}

int shade(float t) {
  float u = constrain(t, 0, 1) * (ramp.length-1);
  int i = min(floor(u), ramp.length-2);
  return lerpColor(ramp[i], ramp[i+1], u-i);
}
