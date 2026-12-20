// Twist Lace — click to change the twist.
import micycle.pgs.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.algorithm.Area;

float radius = 400;
float twist = 46;
PVector center = new PVector(500, 500);
ArrayList<PVector> corners = new ArrayList<>();
int[] wheel = { 0xff1d3557, 0xff2a9d8f, 0xffe9c46a, 0xfff4a261, 0xffe76f51, 0xff9b2226, 0xff1d3557 };

void setup() {
  size(1000, 1000);
  noLoop();
}

void mousePressed() {
  twist = random(40, 55) * (random(1) < 0.5 ? -1 : 1);
  redraw();
}

void draw() {
  background(0xff101216);
  noStroke();

  // Punch inset hexagons out of a disc, leaving narrow strips between them.
  PShape disc = PGS_Construction.createCircle(center.x, center.y, radius);
  PShape grid = PGS_Tiling.hexTiling(840, 840, 10.5, false);
  grid = PGS_Transformation.translate(grid, 80, 80);
  ArrayList<PShape> holes = new ArrayList<>();
  corners.clear();
  for (PShape cell : grid.getChildren()) {
    if (center.dist(PGS_ShapePredicates.centroid(cell)) > radius - 16.8) continue;
    corners.addAll(PGS_Conversion.toPVector(cell));
    holes.add(PGS_Morphology.buffer(cell, -2));
  }
  PShape lace = PGS_ShapeBoolean.subtract(disc, PGS_Conversion.flatten(holes));
  Polygon cloth = deform(lace);

  fill(0, 22);
  for (int i = 6; i > 0; i--) {
    circle(center.x + 4*i, center.y + 6*i, 2*radius + 6*i);
  }
  fill(0xffede6d6);
  drawRing(cloth.getExteriorRing().getCoordinates());

  // Rotation controls hue. Stretched cells lighten and compressed cells darken.
  double baseArea = PGS_ShapePredicates.area(holes.get(0));
  double baseAngle = orientation(PGS_Conversion.fromPShape(holes.get(0)).getCoordinates());
  for (int i = 0; i < cloth.getNumInteriorRing(); i++) {
    Coordinate[] ring = cloth.getInteriorRingN(i).getCoordinates();
    double turns = (orientation(ring) - baseAngle) / (2 * Math.PI);
    turns += 0.09; // Align the colour wheel with the pastel blues.
    float hue = (float) ((turns - Math.floor(turns)) * 6);
    int k = min(5, floor(hue));
    int shade = lerpColor(wheel[k], wheel[k+1], hue-k);
    shade = lerpColor(shade, 0xffffffff, 0.36f);
    float strain = (float) Math.log(Area.ofRing(ring) / baseArea);
    fill(strain < 0 ? lerpColor(shade, 0xff210c12, min(0.85f, -strain * 2))
                    : lerpColor(shade, 0xffffffff, min(0.24f, strain)));
    drawRing(ring);
  }
}

Polygon deform(PShape lace) {
  ArrayList<PVector> pins = new ArrayList<>();
  ArrayList<PVector> targets = new ArrayList<>();

  PVector hub = nearestCorner(center);
  pins.add(hub);
  targets.add(hub.copy());
  pinRing(pins, targets, 8, radius * 0.44f, -twist/2);
  pinRing(pins, targets, 16, radius - 4, twist);

  PShape result = PGS_Morphology.arapDeform(lace, pins, targets);
  return (Polygon) PGS_Conversion.fromPShape(result).getGeometryN(0);
}

void pinRing(ArrayList<PVector> pins, ArrayList<PVector> targets, int count, float r, float angle) {
  for (int i = 0; i < count; i++) {
    PVector offset = PVector.fromAngle(TWO_PI * i / count).mult(r);
    PVector pin = PVector.add(center, offset);
    // The rim is solid. Inside it, snap pins to the strips between holes.
    if (r < radius - 4) pin = nearestCorner(pin);
    pins.add(pin);
    targets.add(PVector.sub(pin, center).rotate(radians(angle)).add(center));
  }
}

PVector nearestCorner(PVector point) {
  PVector best = corners.get(0);
  for (PVector corner : corners) {
    if (corner.dist(point) < best.dist(point)) best = corner;
  }
  return best;
}

// Multiply angles by six so all six corners of a regular hexagon agree.
double orientation(Coordinate[] ring) {
  Coordinate c = new Coordinate(0, 0);
  int n = ring.length - 1;
  for (int i = 0; i < n; i++) {
    c.x += ring[i].x / n;
    c.y += ring[i].y / n;
  }
  double x = 0, y = 0;
  for (int i = 0; i < n; i++) {
    double angle = 6 * Math.atan2(ring[i].y - c.y, ring[i].x - c.x);
    double weight = Math.pow(c.distance(ring[i]), 4);
    x += weight * Math.cos(angle);
    y += weight * Math.sin(angle);
  }
  return Math.atan2(y, x);
}

void drawRing(Coordinate[] ring) {
  beginShape();
  for (Coordinate p : ring) vertex((float) p.x, (float) p.y);
  endShape(CLOSE);
}
