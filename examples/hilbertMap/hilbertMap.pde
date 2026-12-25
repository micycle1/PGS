// Group consecutive faces along a Hilbert curve into precincts and districts.
// Click to regenerate.
import micycle.pgs.*;
import java.util.*;
import java.util.Arrays;

long seed = 1;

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
  background(242, 236, 224);
  int precinctSize = 8;
  int districtSize = 64;
  int[] palette = { 0xff1c284a, 0xff2a6e8c, 0xff78aa96, 0xffecc878, 0xffdc6e46, 0xff96283c, 0xff1c284a };

  PShape sorted = PGS_Optimisation.hilbertSortFaces(makeMesh());
  List<PShape> faces = Arrays.asList(sorted.getChildren());
  for (int i = 0; i < faces.size(); i++) {
    float u = map(i, 0, faces.size(), 0, palette.length-1);
    int k = floor(u);
    int ink = lerpColor(palette[k], palette[k+1], u-k);
    if ((i / precinctSize) % 2 == 1) ink = lerpColor(ink, color(255), 0.1f);
    PShape face = faces.get(i);
    face.setFill(ink);
    face.setStroke(ink);
    face.setStrokeWeight(0.6f);
    shape(face);
  }
  drawBorders(faces, precinctSize, color(250, 245, 235, 150), 0.9f);
  drawBorders(faces, districtSize, color(250, 245, 235), 3.2f);
}

// Union consecutive faces so only the outside border of each run is drawn.
void drawBorders(List<PShape> faces, int count, int ink, float weight) {
  for (int i = 0; i < faces.size(); i += count) {
    PShape region = PGS_ShapeBoolean.unionMesh(faces.subList(i, min(i + count, faces.size())));
    PGS_Conversion.disableAllFill(region);
    PGS_Conversion.setAllStrokeColor(region, ink, weight);
    shape(region);
  }
}

// A denser point cloud near the focus makes smaller districts there.
PShape makeMesh() {
  PVector focus = new PVector(random(330, 670), random(330, 670));
  List<PVector> points = new ArrayList<>();
  float margin = 40;
  while (points.size() < 2600) {
    float x = random(margin, 1000 - margin), y = random(margin, 1000 - margin);
    float d = dist(x, y, focus.x, focus.y);
    float dens = 0.012f + 1f / (1 + sq(d / 90));
    if (random(1) < dens) points.add(new PVector(x, y));
  }
  // frame points so the dual mesh fills a square
  for (int i = 0; i <= 40; i++) {
    float t = margin + (1000 - 2 * margin) * i / 40f;
    points.add(new PVector(t, margin));
    points.add(new PVector(t, 1000 - margin));
    points.add(new PVector(margin, t));
    points.add(new PVector(1000 - margin, t));
  }
  return PGS_Meshing.dualFaces(PGS_Triangulation.delaunayTriangulationMesh(points));
}
