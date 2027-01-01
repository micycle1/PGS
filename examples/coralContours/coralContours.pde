import processing.javafx.*;

// Grow tapered coral branches and trace the contours between their skeleton and outline.
// Click to regenerate.
import java.util.*;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;
import micycle.pgs.*;

long seed = 2;

void setup() {
  size(1000, 1000, FX2D);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

GeometryFactory factory = new GeometryFactory();
List<Geometry> branches = new ArrayList<>();

void draw() {
  randomSeed(seed);
  background(13, 7, 9);
  // Keep fine strokes from snapping to the pixel grid.


  branches.clear();
  grow(500, 1080, -Math.PI / 2, 280, 80, 5);
  List<PShape> limbs = new ArrayList<>();
  for (Geometry branch : branches) limbs.add(PGS_Conversion.toPShape(branch));
  PShape coral = PGS_ShapeBoolean.union(limbs);
  coral = PGS_Morphology.buffer(PGS_Morphology.buffer(coral, 7), -7);
  drawContours(coral);
}

// Retry each branch with a new heading if it leaves the frame or hits another limb.
void grow(double x0, double y0, double ang0, double len, double r0, int depth) {
  final double r1 = Math.max(2.5, r0 * 0.72);
  for (int attempt = 0; attempt < 8; attempt++) {
    double x = x0, y = y0, ang = ang0 + (attempt == 0 ? 0 : random(-0.5f, 0.5f));
    int n = Math.max(4, (int) (len / 6));
    List<PVector> pts = new ArrayList<>();
    pts.add(new PVector((float) x, (float) y));
    double step = len / n;
    boolean inside = true;
    for (int i = 0; i < n; i++) {
      ang += random(-0.09f, 0.09f);
      ang += 0.04 * Math.sin(-Math.PI / 2 - ang); // gentle pull upwards
      x += Math.cos(ang) * step;
      y += Math.sin(ang) * step;
      pts.add(new PVector((float) x, (float) y));
      if (x < 50 || x > 950 || y < 90) {
        inside = false;
      }
    }
    if (!inside) continue;

    PShape line = PGS_Conversion.fromPVector(pts);
    Geometry limb = PGS_Conversion.fromPShape(PGS_Morphology.variableBuffer(line, r0, r1));
    // Allow branches to overlap at the fork.
    Geometry fork = factory.createPoint(new Coordinate(x0, y0)).buffer(3 * r0);
    Geometry tip = limb.difference(fork);
    if (branches.stream().anyMatch(other -> tip.isWithinDistance(other, 18))) continue;
    branches.add(limb);
    if (depth <= 0 || r1 < 14) {
      return;
    }
    int k = random(1) < 0.3 ? 3 : 2;
    double spread = random(0.4f, 0.65f);
    for (int j = 0; j < k; j++) {
      double offset = k == 2 ? (2*j - 1) * spread : (j - 1) * spread * 1.1;
      double a = ang + offset + random(-0.1f, 0.1f);
      grow(x, y, a, len * random(0.7f, 0.86f), r1, depth - 1);
    }
    return;
  }
}

// A uniform boundary spacing gives the medial axis a smoother outline.
Geometry skeleton(PShape coral) {
  List<Geometry> axes = new ArrayList<>();
  for (PShape part : PGS_Conversion.getChildren(coral)) {
    PShape boundary = PGS_Processing.densify(PGS_Morphology.simplify(part, 0.5), 3);
    PShape axis = PGS_Contour.medialAxis(boundary, 0.25, 0, 0.01);
    axis = PGS_Morphology.smoothGaussian(PGS_Morphology.simplify(axis, 1), 4);
    axes.add(PGS_Conversion.fromPShape(axis));
  }
  return factory.buildGeometry(axes);
}

void drawContours(PShape coral) {
  Geometry body = PGS_Conversion.fromPShape(coral);
  var spine = new IndexedFacetDistance(skeleton(coral));
  var edge = new IndexedFacetDistance(body.getBoundary());
  var locator = new IndexedPointInAreaLocator(body);

  // The field rises from 0 at the spine to 1 at the edge, regardless of branch width.
  java.util.function.DoubleBinaryOperator field = (x, y) -> {
    Coordinate c = new Coordinate(x, y);
    Point p = factory.createPoint(c);
    double outer = edge.distance(p);
    if (locator.locate(c) == Location.EXTERIOR) return 1 + outer * 0.02;
    double inner = spine.distance(p);
    return inner / (inner + outer + 1e-9);
  };

  double step = 1.0 / 9;
  double[] bounds = { -4, -4, width+4, height+4 };
  PShape lines = PGS_Contour.isolinesFromFunction(bounds, 2, step, field, step/2, 1-step/2);
  blendMode(ADD);
  for (PShape line : PGS_Conversion.getChildren(lines)) {
    if (line.getVertexCount() < 2) continue;
    PVector v = line.getVertex(0);
    float t = constrain((float) field.applyAsDouble(v.x, v.y), 0, 1);
    int ember = t < 0.5 ? lerpColor(0xfffff4d6, 0xffff7624, 2*t) : lerpColor(0xffff7624, 0xff8c123a, 2*t-1);
    float weight = 1.15f - 0.5f*t;
    line.setFill(false);
    line.setStroke(true);
    glow(line, ember, 9*weight, 0.05f);
    glow(line, ember, 4.5f*weight, 0.16f);
    glow(line, ember, 1.3f*weight, 0.9f);
  }
  blendMode(BLEND);
}

void glow(PShape line, int ink, float weight, float strength) {
  line.setStrokeWeight(weight);
  line.setStroke(color(max(3, red(ink)*strength), max(3, green(ink)*strength), max(3, blue(ink)*strength)));
  shape(line);
}
