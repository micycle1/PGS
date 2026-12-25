// Morph straight Gilbert cells into a curved noise field.
// Click to regenerate.
import micycle.pgs.*;
import java.util.*;

long seed = 9;

void setup() {
  size(1000, 1000);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

int[] cool = { 0xff1d2a3a, 0xff2e4a62, 0xff4f6d7a, 0xff9fb3b8, 0xffd9d2c0 };
int[] warm = { 0xffb2442e, 0xffe08a3c, 0xfff2c46d, 0xff6b2d3c, 0xfff6e6c8 };

void draw() {
  noiseSeed(seed);
  background(242, 236, 224);
  PShape glass = PGS_Tiling.gilbertTessellation(width, height, 370, 2, 0, 0, seed);
  PShape marble = subdivision(9);
  PShape regions = subdivision(4);

  List<Tile> tiles = matchCells(glass, marble);
  for (Tile tile : tiles) tile.melt(regions);
  tiles.removeIf(tile -> tile.area < 4);
  tiles.sort((a, b) -> Double.compare(b.area, a.area));

  // Paint the largest tiles first, then overlay trails and the fine grain.
  for (Tile tile : tiles) shape(tile.face);
  for (Tile tile : tiles) tile.drawTrail();
  for (Tile tile : tiles) tile.drawGrain();
}

PShape subdivision(int depth) {
  return PGS_Tiling.noiseFieldDivision(width, height, 300, 2, depth, 18, 30, seed + 11);
}

// Pair nearby centroids, shortest distance first. Unmatched cells use the
// face containing their centre in the other mesh.
List<Tile> matchCells(PShape glass, PShape marble) {
  List<Tile> candidates = new ArrayList<>();
  List<Tile> pairs = new ArrayList<>();
  Map<PShape, PVector> centers = new HashMap<>();
  for (PShape cell : glass.getChildren()) centers.put(cell, PGS_ShapePredicates.centroid(cell));
  for (PShape cell : marble.getChildren()) centers.put(cell, PGS_ShapePredicates.centroid(cell));

  for (PShape a : glass.getChildren()) {
    for (PShape b : marble.getChildren()) {
      float d = centers.get(a).dist(centers.get(b));
      if (d < 160) candidates.add(new Tile(a, b, d));
    }
  }
  candidates.sort(Comparator.comparingDouble(tile -> tile.distance));
  Set<PShape> used = new HashSet<>();
  for (Tile tile : candidates) {
    if (used.contains(tile.source) || used.contains(tile.target)) continue;
    used.add(tile.source);
    used.add(tile.target);
    pairs.add(tile);
  }
  for (PShape a : glass.getChildren()) {
    if (used.contains(a)) continue;
    PShape b = PGS_Meshing.findContainingFace(marble, centers.get(a));
    if (b != null) pairs.add(new Tile(a, b, 0));
  }
  for (PShape b : marble.getChildren()) {
    if (used.contains(b)) continue;
    PShape a = PGS_Meshing.findContainingFace(glass, centers.get(b));
    if (a != null) pairs.add(new Tile(a, b, 0));
  }
  return pairs;
}

// Cells near the centre melt more. Give neighbours in a region a similar amount.
float meltAmount(PVector center, PShape target, PShape regions) {
  float local = 1 - dist(center.x, center.y, 500, 500) / 560;
  local += 0.2f * (noise(center.x * 0.004f, center.y * 0.004f, 3.1f) - 0.5f);
  var p = PGS_Conversion.fromPShape(target).getInteriorPoint();
  PShape region = PGS_Meshing.findContainingFace(regions, new PVector((float) p.getX(), (float) p.getY()));
  if (region != null) {
    PVector c = PGS_ShapePredicates.centroid(region);
    float regional = 1 - dist(c.x, c.y, 500, 500) / 560;
    regional += 0.25f * (noise(regions.getChildIndex(region) * 1.7f, 9.3f) - 0.5f);
    float weight = 0.85f;
    local = (1-weight) * local + weight * regional;
  }
  float t = constrain(map(local, 0.12f, 0.88f, 0, 1), 0, 1);
  return t*t*(3 - 2*t);
}

class Tile {
  PShape source, target, face;
  PVector center;
  float distance, amount;
  double area;
  int ink;

  Tile(PShape source, PShape target, float distance) {
    this.source = source;
    this.target = target;
    this.distance = distance;
  }

  void melt(PShape regions) {
    center = PVector.lerp(PGS_ShapePredicates.centroid(source), PGS_ShapePredicates.centroid(target), 0.5f);
    amount = meltAmount(center, target, regions);
    PShape blend = PGS_Morphology.interpolate(source, target, amount);
    if (blend == null) return;
    face = PGS_Morphology.buffer(blend, -1.2);
    if (face == null) return;
    area = PGS_ShapePredicates.area(face);
    int a = cool[(int) (noise(center.x * 0.01f, center.y * 0.01f) * 7) % cool.length];
    int b = warm[target.getParent().getChildIndex(target) % warm.length];
    ink = amount < 0.5 ? lerpColor(a, b, 0.25f * amount) : lerpColor(b, a, 0.25f * (1 - amount));
    PGS_Conversion.setAllFillColor(face, color(ink, 235));
  }

  void drawTrail() {
    if (amount <= 0.1 || amount >= 0.75) return;
    for (int i = 1; i <= 2; i++) {
      PShape outline = PGS_Morphology.interpolate(source, target, amount*i/3);
      if (outline == null) continue;
      outline.setFill(false);
      outline.setStroke(true);
      outline.setStroke(color(lerpColor(ink, 0xff1a1410, 0.35f), 25 + 45*i));
      outline.setStrokeWeight(0.7f);
      shape(outline);
    }
  }

  void drawGrain() {
    if (amount < 0.6f || area < 300) return;
    double angle = Math.atan2(500 - center.y, 500 - center.x);
    double spacing = 4.5 * (1.6 - 0.6 * amount);
    int strokeInk = color(lerpColor(ink, 0xff1a1008, 0.45f), map(amount, 0.35f, 1, 0, 150));
    for (PShape part : PGS_Conversion.getChildren(face)) {
      PShape inset = PGS_Morphology.buffer(PGS_Morphology.simplify(part, 0.5), -1);
      if (inset == null || PGS_ShapePredicates.area(inset) < 200) continue;
      PShape lines = PGS_Contour.flowContours(PGS_Processing.densify(inset, 6), spacing, 0.6, HALF_PI, angle);
      lines = PGS_Morphology.simplify(lines, 0.5);
      PGS_Conversion.disableAllFill(lines);
      PGS_Conversion.setAllStrokeColor(lines, strokeInk, 0.8);
      shape(lines);
    }
  }
}
