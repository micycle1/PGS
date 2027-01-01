// Join runs of Voronoi cells along a Hilbert curve and colour them by convexity.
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
  background(0xff14161c);
  var points = PGS_PointSet.poisson(0, 0, width, height, 20, seed);
  PShape mesh = PGS_Voronoi.innerVoronoi(points, new double[] {0, 0, width, height}, 2);
  List<PShape> faces = Arrays.asList(PGS_Optimisation.hilbertSortFaces(mesh).getChildren());

  // Each run supplies both a filled block and a path through the original cells.
  List<PShape> blocks = new ArrayList<>();
  List<List<PShape>> paths = new ArrayList<>();
  int start = 0;
  while (start < faces.size()) {
    int end = min(faces.size(), start + (int) random(6, 41));
    List<PShape> run = faces.subList(start, end);
    paths.add(run);
    blocks.add(PGS_ShapeBoolean.unionMesh(run));
    start = end;
  }

  // Sort the blocks themselves so the index gives the colour rank.
  int[] palette = { 0xffe9c46a, 0xfff4a261, 0xffe76f51, 0xff2a9d8f, 0xff264653 };
  blocks.sort(Comparator.comparingDouble(PGS_ShapePredicates::convexity));
  for (int i = 0; i < blocks.size(); i++) {
    PShape inset = PGS_Morphology.buffer(blocks.get(i), -3.5);
    float u = map(i, 0, blocks.size()-1, 0, palette.length-1);
    int k = min(floor(u), palette.length-2);
    int ink = lerpColor(palette[k], palette[k+1], u-k);
    shape(PGS_Conversion.setAllFillColor(inset, ink));
  }

  noFill();
  stroke(0xfff4ecd8, 200);
  strokeWeight(1.6f);
  strokeJoin(ROUND);
  for (List<PShape> path : paths) {
    beginShape();
    for (int i = 0; i < path.size(); i++) {
      PVector c = PGS_ShapePredicates.centroid(path.get(i));
      curveVertex(c.x, c.y);
      if (i == 0 || i == path.size()-1) curveVertex(c.x, c.y);
    }
    endShape();
  }
}
