// Slice and shift two overlapping sets of concentric rings.
// Click to regenerate.
import micycle.pgs.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.Point;

long seed = 2;

void setup() {
  size(1000, 1000);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

int[] palette = { 0xffffe9a0, 0xffffb238, 0xfff06543, 0xffd1236e, 0xff7b2d8e, 0xff2ec4b6 };
int bandWidth = 10;

void draw() {
  randomSeed(seed);
  background(0xff101225);
  PVector a = new PVector(430 + random(-40, 40), 470 + random(-40, 40));
  PVector b = new PVector(a.x + random(90, 140), a.y + random(50, 110));
  PShape frame = PGS_Construction.createRect(CENTER, 500, 500, 820, 820, 0);
  PShape bands = PGS_ShapeBoolean.symDifference(rings(a), rings(b));
  PShape[] layers = colourLayers(PGS_ShapeBoolean.intersect(bands, frame), a, b);
  for (int i = 0; i < 8; i++) shiftLayers(layers);

  // Fit the displaced layers together, leaving a margin on all sides.
  Envelope bounds = new Envelope();
  for (PShape layer : layers) bounds.expandToInclude(PGS_Conversion.fromPShape(layer).getEnvelopeInternal());
  float zoom = (float) Math.min(1, 920 / Math.max(bounds.getWidth(), bounds.getHeight()));
  translate(width/2, height/2);
  scale(zoom);
  translate(-(float) bounds.centre().x, -(float) bounds.centre().y);
  for (int i = 0; i < layers.length; i++) shape(PGS_Conversion.setAllFillColor(layers[i], palette[i]));
}

PShape rings(PVector center) {
  PShape result = PGS_Construction.createCircle(center.x, center.y, bandWidth);
  for (int i = 2; i <= 75; i++) {
    PShape disc = PGS_Construction.createCircle(center.x, center.y, i * bandWidth);
    result = PGS_ShapeBoolean.symDifference(result, disc);
  }
  return result;
}

// The difference between the two ring numbers determines the colour.
PShape[] colourLayers(PShape pattern, PVector a, PVector b) {
  PShape[] layers = new PShape[palette.length];
  for (int i = 0; i < layers.length; i++) layers[i] = createShape(GROUP);
  for (PShape patch : PGS_Conversion.getChildren(pattern)) {
    Point p = PGS_Conversion.fromPShape(patch).getInteriorPoint();
    if (p.isEmpty()) continue;
    int ringA = (int) (Math.hypot(p.getX() - a.x, p.getY() - a.y) / bandWidth);
    int ringB = (int) (Math.hypot(p.getX() - b.x, p.getY() - b.y) / bandWidth);
    layers[Math.floorMod((ringA - ringB) / 2, layers.length)].addChild(patch);
  }
  for (int i = 0; i < layers.length; i++) layers[i] = PGS_ShapeBoolean.union(layers[i]);
  return layers;
}

void shiftLayers(PShape[] layers) {
  PVector center = new PVector(random(150, 850), random(150, 850));
  PVector dir = PVector.fromAngle(random(PI));
  PVector reach = PVector.mult(dir, 3000);
  PVector start = PVector.sub(center, reach), end = PVector.add(center, reach);
  float slip = random(40, 90) * (random(1) < 0.5 ? -1 : 1);
  // Slide along the cut and separate the halves by eight pixels.
  float dx = dir.x * slip / 2 - dir.y * 4;
  float dy = dir.y * slip / 2 + dir.x * 4;
  for (int i = 0; i < layers.length; i++) {
    PShape halves = PGS_Processing.slice(layers[i], start, end);
    PShape left = PGS_Transformation.translate(halves.getChild(0), dx, dy);
    PShape right = PGS_Transformation.translate(halves.getChild(1), -dx, -dy);
    layers[i] = PGS_ShapeBoolean.union(left, right);
  }
}
