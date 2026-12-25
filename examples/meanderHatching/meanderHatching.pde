// Colour a network of meanders using a marbled colour field.
// Click to regenerate.
import java.util.*;
import micycle.pgs.*;

long seed = 2;

void setup() {
  size(1000, 1000);
  pixelDensity(1);
  noLoop();
}

void mousePressed() {
  seed++;
  redraw();
}

void draw() {
  randomSeed(seed);
  PShape mesh = gradedMesh();
  drawMarbling();
  PImage paper = get();

  // Use the brightness of the meanders as the opacity of the marbled paper.
  drawMeanders(mesh);
  paper.mask(get());
  background(0xff0b0e15);
  image(paper, 0, 0);
}

// Leave more space between points as the distance from the focus increases.
PShape gradedMesh() {
  ArrayList<PVector> points = new ArrayList<>();
  for (int i = 0; i < 60000; i++) {
    PVector p = new PVector(random(-20, 1020), random(-20, 1020));
    float d = max(0, dist(p.x, p.y, 420, 560) - 138) / 700;
    double spacing = 16 + 30 * Math.min(1, Math.pow(d, 0.7));
    if (points.stream().noneMatch(q -> p.dist(q) < spacing)) points.add(p);
  }
  return PGS_Voronoi.innerVoronoi(points, new double[] {0, 0, width, height}, 3);
}

void drawMarbling() {
  background(0);
  PShape marble = PGS_Tiling.noiseFieldDivision(width, height, 260, 2, 8, 14, 30, seed);
  int[] palette = { 0xff16325c, 0xff2e86ab, 0xff9fd3c7, 0xfff6f1e1, 0xffe4b363, 0xffc8553d, 0xff5b2a4e };
  for (PShape cell : marble.getChildren()) {
    float u = random(palette.length);
    int k = floor(u);
    int ink = lerpColor(palette[k], palette[(k+1) % palette.length], u-k);
    cell.setFill(ink);
    cell.setStroke(ink);
    cell.setStrokeWeight(1);
    shape(cell);
  }
}

void drawMeanders(PShape mesh) {
  background(0);
  // Group similar-sized cells so larger cells get wider paths.
  PShape[] groups = new PShape[4];
  for (int i = 0; i < groups.length; i++) groups[i] = createShape(GROUP);
  for (PShape cell : PGS_Conversion.getChildren(mesh)) {
    float size = sqrt((float) PGS_ShapePredicates.area(cell));
    int index = floor(map(size, 14.4f, 43.7f, 0, groups.length));
    groups[constrain(index, 0, groups.length-1)].addChild(cell);
  }
  for (int i = 0; i < groups.length; i++) {
    if (groups[i].getChildCount() == 0) continue;
    double spacing = (14.4 + 29.3 * (i + 0.5) / groups.length) / 7.5;
    PShape paths = PGS_Contour.kerf(groups[i], spacing);
    for (PShape path : PGS_Conversion.getChildren(paths)) {
      path.setFill(false);
      path.setStroke("1".equals(path.getName()) ? color(127) : color(255));
      path.setStrokeWeight((float) spacing * 0.42f);
      shape(path);
    }
  }
}
