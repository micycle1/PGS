// Combine two sets of stripes whose directions are inherited from larger regions.
// Click to regenerate.
import micycle.pgs.*;

long seed = 7;

void setup() {
  size(1000, 1000);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

void draw() {
  randomSeed(seed);
  int paper = color(238, 230, 214);
  int[] inks = { 0xff1a223a, 0xff283e5c, 0xff463832, 0xff1e2e32 };
  background(paper);

  // Reusing the seed gives the same subdivision at two levels of detail.
  PShape cells = subdivision(6);
  PShape regions = subdivision(3);
  int accent = focalRegion(regions);
  double[] angles = new double[regions.getChildCount()];
  for (int i = 0; i < angles.length; i++) angles[i] = random(TWO_PI);

  for (PShape cell : cells.getChildren()) {
    PShape inset = PGS_Morphology.buffer(cell, -2);
    if (inset == null || PGS_ShapePredicates.area(inset) < 30) continue;
    inset = PGS_Processing.densify(PGS_Morphology.simplify(inset, 0.5), 8);
    PShape parent = PGS_Meshing.findContainingFace(regions, PGS_ShapePredicates.centroid(cell));
    int i = parent == null ? 0 : regions.getChildIndex(parent);
    double angle = angles[i] + random(-0.25f, 0.25f);

    // Vary spacing in the red region and direction everywhere else.
    boolean red = i == accent;
    int ink = red ? color(196, 62, 38) : lerpColor(inks[i % inks.length], paper, 0.25f);
    double offset = red ? 0 : 0.2 * (0.3 + 0.7 * ((i * 0.618) % 1));
    PShape a = stripes(inset, 9, angle);
    PShape b = stripes(inset, red ? 9 * 1.08 : 9, angle + offset);
    if (a == null && b == null) continue;
    PShape pattern = a == null ? b : b == null ? a : PGS_ShapeBoolean.symDifference(a, b);
    shape(PGS_Conversion.setAllFillColor(pattern, ink));
  }
}

PShape subdivision(int depth) {
  return PGS_Tiling.noiseFieldDivision(width, height, 320, 2, depth, 18, 40, seed);
}

PShape stripes(PShape cell, double spacing, double angle) {
  PShape lines = PGS_Contour.flowContours(cell, spacing, 0.6, HALF_PI, angle);
  if (lines == null || lines.getChildCount() == 0) return null;
  PShape bands = PGS_Morphology.buffer(PGS_Morphology.simplify(lines, 0.7), spacing / 4);
  return PGS_Morphology.buffer(PGS_ShapeBoolean.intersect(bands, cell), 0);
}

// Prefer a large region near the centre.
int focalRegion(PShape regions) {
  int best = 0;
  double lowest = Double.MAX_VALUE;
  PVector focus = new PVector(520, 480);
  for (int i = 0; i < regions.getChildCount(); i++) {
    PShape region = regions.getChild(i);
    double score = focus.dist(PGS_ShapePredicates.centroid(region)) - 0.0004 * PGS_ShapePredicates.area(region);
    if (score < lowest) {
      lowest = score;
      best = i;
    }
  }
  return best;
}
