// Converge — click to regenerate the tile trails.
import micycle.pgs.*;

long seed = 2;
int layers = 28;
int[] palette = { 0xff26345c, 0xff286e8c, 0xff6ebeb4, 0xfff0c878, 0xfffa6e46 };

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
  int sky = color(12, 16, 30);
  background(sky);
  PShape target = lettering("PGS");
  PShape tiles = PGS_Tiling.penroseTiling(width/2, height/2, 620, 6);

  // Thin the tiles towards the edge of the disc.
  PVector center = new PVector(width/2, height/2);
  ArrayList<PShape> field = new ArrayList<>();
  for (PShape tile : tiles.getChildren()) {
    float distance = center.dist(PGS_ShapePredicates.centroid(tile));
    float density = 0.32f * constrain((480 - distance) / 160, 0, 1);
    if (random(1) < density) field.add(tile);
  }
  PShape start = PGS_ShapeBoolean.subtract(PGS_ShapeBoolean.union(field), target);

  // Overlay successive stages of the morph, warming the trails as they approach the letters.
  for (int i = 0; i < layers; i++) {
    float t = i / (float) layers;
    PShape stage = i == 0 ? start : PGS_Morphology.voronoiMorph(start, target, t, 0, true);
    float position = t * (palette.length - 1);
    int index = floor(position);
    int shade = lerpColor(palette[index], palette[index + 1], position - index);
    shape(PGS_Conversion.setAllFillColor(stage, shade));
  }

  // Leave a narrow gap around the lettering.
  shape(PGS_Conversion.setAllFillColor(PGS_Morphology.buffer(target, 5), sky));
  shape(PGS_Conversion.setAllFillColor(target, color(252, 240, 220)));
}

PShape lettering(String word) {
  PFont font = createFont("Serif.bold", 300);
  PShape letters = createShape(GROUP);
  float x = 0;
  for (char ch : word.toCharArray()) {
    PShape glyph = PGS_Conversion.toPShape(PGS_Conversion.fromPShape(font.getShape(ch)));
    letters.addChild(PGS_Transformation.translate(glyph, x, 0));
    x += font.width(ch) * font.getSize();
  }
  letters = PGS_Transformation.resizeByWidth(letters, 650);
  return PGS_Transformation.translateEnvelopeTo(letters, width/2, height/2);
}
