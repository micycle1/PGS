// Fault City — click to generate a new city and switch between night and day.
import micycle.pgs.*;
import micycle.pgs.commons.PEdge;
import micycle.pgs.PGS_Contour.OffsetStyle;

long seed = 1;
int faults = 3;
float slipMax = 70;  // movement along a fault
float openMax = 28;  // movement across a fault

int sky = 0xff0e1115;
int[] light = { 0xffe8dec8, 0xffcdbea0, 0xff96a09e, 0xffc4623a };
int[] dark  = { 0xff282c35, 0xff1f242c, 0xff343941, 0xff783926 };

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
  background(sky);
  boolean day = seed % 2 == 0;
  int[] palette = day ? light : dark;

  // Clip the street network before the faults shift the rounded perimeter.
  PShape streets = PGS_Tiling.substrateDivision(width, height, 3, 260, 0.08, 0, seed);
  PShape slab = PGS_Construction.createSupercircle(width/2, height/2, 720, 4);
  PShape mesh = PGS_ShapeBoolean.intersectMesh(streets, slab);
  ArrayList<Block> blocks = new ArrayList<>();
  for (PShape face : mesh.getChildren()) {
    if (PGS_ShapePredicates.area(face) < 20) continue;
    float r = random(1);
    int index = r < 0.07 ? 3 : r < 0.4 ? 1 : r < 0.55 ? 2 : 0;
    blocks.add(new Block(face, palette[index]));
  }

  PEdge[] lines = new PEdge[faults];
  for (int i = 0; i < faults; i++) {
    PVector center = new PVector(random(260, 740), random(260, 740));
    PVector reach = PVector.fromAngle(random(PI)).mult(3000);
    lines[i] = new PEdge(PVector.sub(center, reach), PVector.add(center, reach));
    blocks = shiftBlocks(blocks, lines[i]);
  }

  ArrayList<PShape> lots = new ArrayList<>();
  for (Block block : blocks) lots.add(block.lot);
  PShape city = PGS_ShapeBoolean.union(lots);
  paintShape(city, day ? color(30, 33, 38) : color(12, 14, 18));
  for (Block block : blocks) drawBlock(block, lines, day);
  drawLava(city);
}

class Block {
  PShape lot;
  int tint;

  Block(PShape lot, int tint) {
    this.lot = lot;
    this.tint = tint;
  }
}

ArrayList<Block> shiftBlocks(ArrayList<Block> blocks, PEdge fault) {
  PVector along = PVector.sub(fault.b, fault.a).normalize();
  PVector across = new PVector(-along.y, along.x);
  float slip = random(0.4f, 1) * slipMax * (random(1) < 0.5 ? -1 : 1);
  float opening = random(0.5f, 1) * openMax;
  PVector shift = PVector.add(along.mult(slip), PVector.mult(across, opening)).div(2);

  // Move each half in opposite directions, keeping the original block colour.
  ArrayList<Block> moved = new ArrayList<>();
  PVector origin = fault.midpoint();
  for (Block block : blocks) {
    PShape split = PGS_Processing.slice(block.lot, fault.a, fault.b);
    for (PShape part : split.getChildren()) {
      PVector center = PGS_ShapePredicates.centroid(part);
      if (center == null) continue; // Empty half when the fault misses the lot.
      float side = Math.signum(PVector.sub(center, origin).dot(across));
      PShape lot = PGS_Transformation.translate(part, side * shift.x, side * shift.y);
      moved.add(new Block(lot, block.tint));
    }
  }
  return moved;
}

void drawBlock(Block block, PEdge[] lines, boolean day) {
  // Inset once for streets and again for courtyards.
  PShape houses = PGS_Morphology.buffer(block.lot, -3, OffsetStyle.MITER);
  if (houses == null || PGS_ShapePredicates.area(houses) < 8) return;

  PVector center = PGS_ShapePredicates.centroid(houses);
  double distance = Double.POSITIVE_INFINITY;
  for (PEdge fault : lines) distance = Math.min(distance, fault.distance(center));
  float heat = 0.35f * exp((float) -distance / 55);
  int roof = lerpColor(block.tint, color(200, 70, 30), heat);
  paintShape(houses, roof);

  int depth = 9;
  PShape court = PGS_Morphology.buffer(houses, -depth, OffsetStyle.MITER);
  if (court == null || PGS_ShapePredicates.area(court) <= 40) return;
  paintShape(court, lerpColor(roof, sky, 0.18f));

  // Draw only the inward half of each dividing wall.
  stroke(day ? lerpColor(roof, sky, 0.45f) : lerpColor(roof, color(210, 200, 180), 0.22f));
  strokeWeight(0.9f);
  PShape boundary = PGS_Processing.extractBoundary(houses);
  for (PEdge wall : PGS_SegmentSet.perpendicularPathSegments(boundary, 7, 2 * depth, 0)) {
    PVector start = wall.midpoint();
    PVector end = PGS_ShapePredicates.containsPoint(houses, wall.pointAt(0.75)) ? wall.b : wall.a;
    line(start.x, start.y, end.x, end.y);
  }
  noStroke();
}

void drawLava(PShape city) {
  // Close the cracks, then subtract the original city to isolate the lava.
  PShape closed = PGS_Morphology.dilationErosion(city, openMax + 0.3 * slipMax);
  PShape gaps = PGS_ShapeBoolean.subtract(closed, city);

  // Clip the glow to the city and layer progressively hotter colours inside.
  int[] radii = { 24, 12, 5 };
  int[] opacity = { 12, 20, 40 };
  for (int i = 0; i < radii.length; i++) {
    PShape glow = PGS_Morphology.buffer(gaps, radii[i]);
    paintShape(PGS_ShapeBoolean.intersect(glow, city), color(255, 110, 40, opacity[i]));
  }
  paintShape(gaps, color(150, 40, 15));
  paintShape(PGS_Morphology.buffer(gaps, -2), color(240, 105, 32));
  paintShape(PGS_Morphology.buffer(gaps, -4), color(255, 215, 130));
}

void paintShape(PShape s, int col) {
  if (s != null) shape(PGS_Conversion.setAllFillColor(s, col));
}
