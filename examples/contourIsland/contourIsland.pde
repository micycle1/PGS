// Highlight one family of cells in a recursively divided noise field.
// Click to regenerate.
import micycle.pgs.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.Point;

long seed = 16;

void setup() {
  size(1000, 1000);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

int paper = 0xffece4d2;
int[] palette = { 0xff601a24, 0xffaa3024, 0xffd67830, 0xffe8b250, 0xff78828c, 0xff283e6e };

void draw() {
  randomSeed(seed);
  background(paper);
  // The same seed at two depths gives a family of cells inside each region.
  PShape[] cells = subdivision(9).getChildren();
  PShape focus = chooseRegion(subdivision(4));
  Geometry region = PGS_Conversion.fromPShape(focus);
  ArrayList<PShape> family = new ArrayList<>();

  // Paint the background now and save the highlighted cells for the foreground.
  for (int i = 0; i < cells.length; i++) {
    Point inside = PGS_Conversion.fromPShape(cells[i]).getInteriorPoint();
    if (region.contains(inside)) {
      family.add(cells[i]);
      continue;
    }
    float t = constrain((float) (inside.distance(region) - 40) / 280, 0, 1);
    float fade = 1 - t*t*(3 - 2*t);
    if (fade < 0.02) continue;
    int base = lerpColor(paper, shade(i, cells.length), 0.12f * fade);
    drawCell(insetCell(cells[i]), base, color(30, 36, 62, 90 * fade), 9.9, 0.9);
  }

  drawShadow(focus);
  for (int i = 0; i < family.size(); i++) {
    PShape cell = insetCell(family.get(i));
    if (cell == null) continue;
    int base = shade(i + random(-0.05f, 0.05f) * family.size(), family.size());
    drawCell(cell, base, lerpColor(base, color(250, 236, 205), 0.45f), 4.5, 1);
  }

  PShape halo = PGS_ShapeBoolean.subtract(PGS_Morphology.buffer(focus, 9), PGS_Morphology.buffer(focus, 3));
  shape(PGS_Conversion.setAllFillColor(halo, paper));
  PShape edge = PGS_Morphology.buffer(focus, 1.5);
  PGS_Conversion.disableAllFill(edge);
  PGS_Conversion.setAllStrokeColor(edge, color(30, 36, 62), 2.2);
  shape(edge);
}

PShape subdivision(int depth) {
  return PGS_Tiling.noiseFieldDivision(width, height, 300, 2, depth, 18, 30, seed);
}

// Prefer a large central region that does not touch the frame.
PShape chooseRegion(PShape regions) {
  PShape best = null;
  double lowest = Double.MAX_VALUE;
  PVector center = new PVector(width/2, height/2);
  for (PShape cell : regions.getChildren()) {
    Envelope box = PGS_Conversion.fromPShape(cell).getEnvelopeInternal();
    boolean cropped = box.getMinX() < 2 || box.getMinY() < 2 || box.getMaxX() > width-2 || box.getMaxY() > height-2;
    double score = center.dist(PGS_ShapePredicates.centroid(cell)) - 0.0012 * PGS_ShapePredicates.area(cell);
    if (cropped) score += 800;
    if (score < lowest) {
      lowest = score;
      best = cell;
    }
  }
  return best;
}

void drawShadow(PShape region) {
  for (int i = 0; i < 6; i++) {
    PShape shadow = PGS_Morphology.buffer(region, 2 + i * 3);
    shadow = PGS_Transformation.translate(shadow, 7 + i * 1.2, 10 + i * 1.8);
    shape(PGS_Conversion.setAllFillColor(shadow, color(40, 30, 40, 16)));
  }
  shape(PGS_Conversion.setAllFillColor(PGS_Morphology.buffer(region, 0.5), color(244, 236, 218)));
}

PShape insetCell(PShape cell) {
  PShape inset = PGS_Morphology.buffer(cell, -1.4);
  return inset == null || PGS_ShapePredicates.area(inset) < 4 ? null : inset;
}

void drawCell(PShape inset, int base, int ink, double spacing, double weight) {
  if (inset == null) return;
  shape(PGS_Conversion.setAllFillColor(inset, base));
  PShape grain = PGS_Contour.flowContours(inset, spacing, 0.6, 0, random(TWO_PI));
  PGS_Conversion.disableAllFill(grain);
  PGS_Conversion.setAllStrokeColor(grain, ink, weight);
  shape(grain);
}

int shade(float index, int count) {
  float u = constrain(index / count, 0, 1) * (palette.length-1);
  int k = min(floor(u), palette.length-2);
  return lerpColor(palette[k], palette[k+1], u-k);
}
