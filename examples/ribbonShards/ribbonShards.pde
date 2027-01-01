// Ribbon Shards — click to generate a new tessellation.
import micycle.pgs.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;

long seed = 3;
int cracks = 12;
float spacing = 16;
float pinch = 40; // distance over which ribbons taper near a crack
float inverted = 0.35f;

GeometryFactory factory = new GeometryFactory();
IndexedFacetDistance edges;
PVector focus;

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
  background(0xfff0e9da);
  focus = new PVector(random(332, 668), random(332, 668));

  // Index all cell boundaries so nearby ribbons can narrow along the cracks.
  PShape tiles = PGS_Tiling.gilbertTessellation(840, 840, cracks, 3, 0.3, 1, seed);
  PShape mesh = PGS_Transformation.translate(tiles, 80, 80);
  ArrayList<Geometry> rings = new ArrayList<>();
  for (PShape cell : mesh.getChildren()) {
    rings.add(PGS_Conversion.fromPShape(cell).getBoundary());
  }
  edges = new IndexedFacetDistance(factory.buildGeometry(rings));

  PShape frame = PGS_Construction.createRect(80, 80, 840, 840, 0);
  PShape field = ribbons(PGS_Processing.densify(frame, 8), spacing, 0.6);
  for (PShape cell : mesh.getChildren()) {
    PShape shard = PGS_Morphology.buffer(cell, -1);
    if (PGS_ShapePredicates.area(shard) < 10) continue;

    boolean flip = random(1) < inverted;
    float r = random(1);
    int paper = r < 0.1 ? 0xfff0e9da : r < 0.25 ? 0xffe9dfc8 : r < 0.6 ? 0xfff0e9da : 0xffeadfc6;
    int ink = r < 0.1 ? 0xffb5432f : r < 0.25 ? 0xff2b3a55 : 0xff1b1e2b;
    shape(PGS_Conversion.setAllFillColor(shard, flip ? ink : paper));

    // Inverted shards have their own flow directed towards the focus.
    PShape pattern = field;
    if (flip) {
      PVector center = PGS_ShapePredicates.centroid(cell);
      float angle = atan2(focus.y - center.y, focus.x - center.x);
      pattern = ribbons(PGS_Processing.densify(cell, 6), spacing * 0.8, angle);
    }
    PShape clipped = PGS_ShapeBoolean.intersect(pattern, shard);
    shape(PGS_Conversion.setAllFillColor(clipped, flip ? paper : ink));
  }
}

PShape ribbons(PShape region, double step, double angle) {
  PShape flow = PGS_Contour.flowContours(region, step, 0.6, Math.PI / 2, angle);
  ArrayList<PShape> strips = new ArrayList<>();
  for (PShape path : PGS_Conversion.getChildren(flow)) {
    PShape line = PGS_Processing.densify(PGS_Morphology.simplify(path, 0.5), 5);
    PShape strip = PGS_Morphology.variableBuffer(line, (point, fraction) -> step * ribbonWidth(point) / 2);
    if (strip != null && PGS_ShapePredicates.area(strip) > 0) strips.add(strip);
  }
  return PGS_ShapeBoolean.union(strips);
}

double ribbonWidth(Coordinate point) {
  double radius = Math.hypot(point.x - focus.x, point.y - focus.y);
  double thickness = 0.12 + 0.78 * Math.max(0, 1 - radius / 600);
  double t = Math.min(1, edges.distance(factory.createPoint(point)) / pinch);
  double taper = t * t * (3 - 2 * t);
  return Math.max(0.02, thickness * (0.04 + 0.96 * taper));
}
