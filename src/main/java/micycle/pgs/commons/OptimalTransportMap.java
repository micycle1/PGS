package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.ConcurrentHashMap;
import java.util.stream.IntStream;
import java.util.stream.Stream;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.PrecisionModel;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.geom.util.GeometryFixer;
import org.locationtech.jts.geom.util.PolygonExtracter;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;
import org.locationtech.jts.precision.GeometryPrecisionReducer;

import micycle.pgs.PGS_Conversion;
import micycle.pgs.PGS_Conversion.PShapeData;
import net.jafama.FastMath;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * A continuous transport map between two shapes. Where
 * {@link OptimalTransportMorph} moves a finite set of particles, this moves any
 * point of the source shape, and hence anything drawn inside it: hatching,
 * curves, meshes, points.
 * <p>
 * The map is the barycentric projection of an entropy-regularised transport
 * plan, found by smoothing the potentials of the discrete solution. This alone
 * is the gradient of a convex function, so it does not fold. It is then
 * corrected near the boundary, such that the source's outline lands on the
 * target's outline. The correction can introduce small folds, mostly where a tear
 * meets the outline.
 * <p>
 * Optimal transport tears a shape where it must (such as one disc becoming two).
 * The image of a tear always lies outside the target, so geometry is cut
 * wherever its image would cross the target's exterior.
 */
public final class OptimalTransportMap {

	private static final GeometryFactory GEOM_FACTORY = new GeometryFactory();

	/**
	 * Entropic regularisation, relative to the squared particle spacing. Lower
	 * values make the map step between particles; higher values blur it.
	 */
	private static final double REGULARISATION = 1.5;

	private static final int SINKHORN_ITERATIONS = 100;

	/**
	 * Plan entries smaller than exp(-CUTOFF) are ignored.
	 */
	private static final double CUTOFF = 25;

	/**
	 * Boundary points are matched to the opposite outline if their image is within
	 * this many particle spacings of it (or more, where the map stretches).
	 */
	private static final double SNAP = 2;

	/**
	 * Distance between the images of two neighbouring points that indicates a tear,
	 * in particle spacings.
	 */
	private static final double JUMP = 1;

	private static final double MIN_RESOLUTION = 20;

	private static final int CORRECTION_PASSES = 8;

	/**
	 * Largest correction, relative to the distance over which it applies.
	 */
	private static final double LIMIT = 0.6;

	private final OptimalTransportMorph morph;
	private final Geometry source;
	private final Geometry target;
	private final double sourceSpacing;
	private final double targetSpacing;

	/*
	 * Resolution of mapped lines. Usually half the particle spacing, but finer if
	 * there are very few particles.
	 */
	private final double sourceStep;
	private final double targetStep;

	private final Plan plan;

	private final IndexedPointInAreaLocator targetLocator;
	private final IndexedFacetDistance targetOutline;
	private final PreparedGeometry targetPrepared;
	private List<List<List<Node>>> targetRings;

	/*
	 * Points on the source outline, and the corrections to apply around them.
	 */
	private Anchor[] anchors = {};
	private double[] shiftX;
	private double[] shiftY;

	/**
	 * Creates a map from a solved morph.
	 *
	 * @param x  source particles
	 * @param tx target particle matched to each source particle
	 * @param v  optimal potential of each target particle
	 */
	OptimalTransportMap(OptimalTransportMorph morph, Geometry source, Geometry target, double sourceSpacing, double targetSpacing, double[] x, double[] y,
			double[] tx, double[] ty, double[] v) {

		this.morph = morph;
		this.source = source;
		this.target = target;
		this.sourceSpacing = sourceSpacing;
		this.targetSpacing = targetSpacing;

		sourceStep = Math.min(sourceSpacing, Math.sqrt(source.getArea()) / MIN_RESOLUTION) / 2;
		targetStep = Math.min(targetSpacing, Math.sqrt(target.getArea()) / MIN_RESOLUTION) / 2;

		plan = new Plan(x, y, tx, ty, v, REGULARISATION * sourceSpacing * targetSpacing);
		targetLocator = new IndexedPointInAreaLocator(target);
		targetOutline = new IndexedFacetDistance(target.getBoundary());
		targetPrepared = PreparedGeometryFactory.prepare(target);

		correctBoundary();
	}

	/**
	 * Maps a point of the source shape to its position at time t.
	 *
	 * @param point a point within the source shape
	 * @param t     interpolation parameter in [0, 1]
	 */
	public PVector map(PVector point, double t) {
		return map(List.of(point), t).get(0);
	}

	/**
	 * Maps points of the source shape to their positions at time t.
	 */
	public List<PVector> map(Collection<PVector> points, double t) {

		OptimalTransportMorph.checkTime(t);

		AffineTransformation toWorld = morph.localToWorld(t);
		AffineTransformation toLocal = morph.sourceToLocal();
		List<PVector> out = new ArrayList<>(points.size());

		for (PVector p : points) {
			Coordinate c = node(toLocal.transform(new Coordinate(p.x, p.y), new Coordinate())).at(t);
			toWorld.transform(c, c);
			out.add(new PVector((float) c.x, (float) c.y));
		}

		return out;
	}

	/**
	 * Embeds a pattern in the source shape, so that it can be drawn at any point of
	 * the morph.
	 * <p>
	 * All of the expensive work is done here; the result can be interpolated
	 * cheaply, for every frame of an animation.
	 *
	 * Nested groups are flattened.
	 *
	 * @param pattern any shape (or group) lying within the source shape
	 */
	public Embedding embed(PShape pattern) {

		Geometry geometry = PGS_Conversion.fromPShape(pattern);

		/*
		 * Faces of a mesh share edges, so remember what has been mapped.
		 */
		Map<Coordinate, Node> mapped = new ConcurrentHashMap<>();

		if (pattern.getFamily() != PShape.GROUP) {
			return new Embedding(part(geometry, PGS_Conversion.getShapeStylingData(pattern), mapped));
		}

		/*
		 * Conversion bakes in the transformations of nested groups, and has the same
		 * order as getChildren().
		 */
		List<PShape> children = PGS_Conversion.getChildren(pattern);
		List<Part> parts = IntStream.range(0, children.size()).parallel().mapToObj(i -> {
			Geometry child = children.size() == 1 ? geometry : geometry.getGeometryN(i);
			return part(child, PGS_Conversion.getShapeStylingData(children.get(i)), mapped);
		}).toList();

		String name = pattern.getName();

		return new Embedding(moment -> {
			PShape group = new PShape(PConstants.GROUP);
			parts.forEach(p -> group.addChild(p.at(moment)));
			group.setName(name);
			return group;
		});
	}

	/**
	 * A pattern embedded in a transport map.
	 */
	public final class Embedding {

		private final Part root;

		private Embedding(Part root) {
			this.root = root;
		}

		/**
		 * Returns the pattern at time t, having the order and styling of the original.
		 * Any shape that has been torn becomes a group of its pieces.
		 *
		 * @param t interpolation parameter in [0, 1]
		 */
		public PShape interpolate(double t) {
			OptimalTransportMorph.checkTime(t);
			return root.at(new Moment(t, morph.localToWorld(t)));
		}
	}

	/**
	 * Finds the image (at t=1) of a point of the source, in the local frame.
	 */
	private Coordinate image(Coordinate p) {

		Coordinate c = corrected(p);

		if (targetLocator.locate(c) == Location.EXTERIOR) {
			return targetOutline.nearestPoints(GEOM_FACTORY.createPoint(c))[0].copy();
		}

		return c;
	}

	private Node node(Coordinate p) {
		return new Node(p, image(p));
	}

	private Node node(Coordinate p, Map<Coordinate, Node> mapped) {

		Node node = mapped.get(p);

		if (node == null) {
			node = node(p);
			mapped.put(p, node);
		}

		return node;
	}

	/**
	 * Applies the entropic map, plus a weighted average of the corrections around
	 * the point. These fade out away from the boundary.
	 */
	private Coordinate corrected(Coordinate p) {

		return correct(p, plan.forward(p.x, p.y));
	}

	private Coordinate correct(Coordinate p, Coordinate q) {
		Weights weights = weights(p, q);
		return weights == null ? q : correct(q, weights);
	}

	private Coordinate correct(Coordinate q, Weights weights) {

		double sx = 0;
		double sy = 0;

		for (int k = 0; k < weights.size; k++) {
			sx += weights.weight[k] * shiftX[weights.anchor[k]];
			sy += weights.weight[k] * shiftY[weights.anchor[k]];
		}

		return new Coordinate(q.x + sx, q.y + sy);
	}

	/**
	 * Finds how much each anchor's correction applies to a point p, having image q.
	 * Returns null if it is too far from the boundary for any to matter.
	 */
	private Weights weights(Coordinate p, Coordinate q) {

		double width = 0.5 * sourceSpacing;
		double fade = 1.5 * sourceSpacing;
		double nearScale = 1 / (2 * width * width);
		double fadeScale = 1 / (2 * fade * fade);
		int count = anchors.length;
		double[] distance = new double[count];
		double nearest = Double.POSITIVE_INFINITY;
		double strength = 0;

		for (int i = 0; i < count; i++) {

			/*
			 * Points on either side of a tear are neighbours in the source but not in the
			 * target, and mustn't share corrections.
			 */
			Anchor a = anchors[i];
			double near = square(a.p, p);
			double apart = square(a.image, q) / (2 * a.reach * a.reach);
			distance[i] = near * nearScale + apart;

			if (distance[i] < nearest) {
				nearest = distance[i];
				strength = near * fadeScale + apart;
			}
		}

		if (strength > CUTOFF || count == 0) {
			return null;
		}

		int[] anchor = new int[count];
		double sum = 0;
		int size = 0;

		/*
		 * Weights overwrite distances that have already been read.
		 */
		for (int i = 0; i < count; i++) {

			double d = distance[i] - nearest;

			if (d < CUTOFF) {
				double w = FastMath.exp(-d);
				sum += w;
				anchor[size] = i;
				distance[size++] = w;
			}
		}

		double scale = FastMath.exp(-strength) / sum;

		for (int k = 0; k < size; k++) {
			distance[k] *= scale;
		}

		return new Weights(anchor, distance, size);
	}

	private static double square(Coordinate a, Coordinate b) {
		double ex = a.x - b.x;
		double ey = a.y - b.y;
		return ex * ex + ey * ey;
	}

	/**
	 * Particles lie inside the shape and smoothing averages over them, so the
	 * entropic map falls short of the target's outline. This measures the shortfall
	 * all along the outline, and finds the corrections that cancel it.
	 */
	private void correctBoundary() {

		IndexedFacetDistance sourceOutline = new IndexedFacetDistance(source.getBoundary());

		/*
		 * Source outline points whose image is close to the target outline, or to a
		 * seam where separate parts of the source outline meet.
		 */
		var fromSource = outline(source, sourceStep).parallelStream().map(s -> {

			Coordinate p = s[0];
			Coordinate q = plan.forward(p.x, p.y);
			double reach = SNAP * Math.max(targetSpacing, plan.forwardSpread(p, s[1]));
			Coordinate goal = snap(q, s[1], targetOutline, reach);

			if (goal != null) {

				Coordinate back = plan.backward(goal.x, goal.y);

				if (back.distance(p) > 1.5 * SNAP * Math.max(sourceSpacing, plan.backwardSpread(goal, s[1]))) {
					goal = null;
				}
			}

			if (goal == null) {
				goal = seam(p, q, s[1], sourceOutline, reach);
			}

			return goal == null ? null : new Anchor(p, q, goal, reach);
		});

		/*
		 * Conversely, target outline points (including every corner) whose origin is
		 * close to the source outline.
		 */
		var fromTarget = outline(target, targetStep).parallelStream().map(s -> {

			Coordinate q = s[0];
			Coordinate p = plan.backward(q.x, q.y);
			Coordinate anchor = snap(p, s[1], sourceOutline, SNAP * Math.max(sourceSpacing, plan.backwardSpread(q, s[1])));

			/*
			 * Near a tear, the origin may be close to a part of the outline that goes
			 * elsewhere.
			 */
			if (anchor != null) {

				Coordinate image = plan.forward(anchor.x, anchor.y);
				double reach = SNAP * Math.max(targetSpacing, plan.forwardSpread(anchor, s[1]));

				if (image.distance(q) < 1.5 * reach) {
					return new Anchor(anchor, image, q, reach);
				}
			}

			return null;
		});

		anchors = Stream.concat(fromSource, fromTarget).filter(Objects::nonNull).toArray(Anchor[]::new);

		int count = anchors.length;
		shiftX = new double[count];
		shiftY = new double[count];

		/*
		 * Corrections overlap, so refine them until their sum has the desired effect.
		 */
		Weights[] weights = IntStream.range(0, count).parallel().mapToObj(i -> weights(anchors[i].p, anchors[i].image)).toArray(Weights[]::new);

		for (int pass = 0; pass < CORRECTION_PASSES; pass++) {

			double[] nx = shiftX.clone();
			double[] ny = shiftY.clone();

			for (int i = 0; i < count; i++) {

				Anchor a = anchors[i];
				Coordinate c = correct(a.image, weights[i]);
				nx[i] += a.goal.x - c.x;
				ny[i] += a.goal.y - c.y;

				/*
				 * Goals can conflict where a tear meets the outline. Don't let the
				 * corrections there escalate.
				 */
				double excess = Math.hypot(nx[i], ny[i]) / (LIMIT * a.reach);

				if (excess > 1) {
					nx[i] /= excess;
					ny[i] /= excess;
				}
			}

			shiftX = nx;
			shiftY = ny;
		}
	}

	/**
	 * Looks for a seam in the target, just beyond the image q of outline point p.
	 * Material on the other side of a seam comes from elsewhere in the source, and
	 * the inverse map jumps between the two. Returns null if there is no seam.
	 */
	private Coordinate seam(Coordinate p, Coordinate q, Coordinate direction, IndexedFacetDistance sourceOutline, double reach) {

		int steps = 16;
		double lo = 0;
		double hi = 0;

		for (int i = 0; !crossesSeam(p, q, direction, hi, sourceOutline); i++) {

			if (i == steps) {
				return null;
			}

			lo = hi;
			hi += reach / steps;
		}

		for (int i = 0; i < 6 && hi > 0; i++) {

			double mid = (lo + hi) / 2;

			if (crossesSeam(p, q, direction, mid, sourceOutline)) {
				hi = mid;
			} else {
				lo = mid;
			}
		}

		return new Coordinate(q.x + hi * direction.x, q.y + hi * direction.y);
	}

	/**
	 * The inverse map is smoothed too, so passes through the source's exterior on
	 * its way across a seam. The seam is where it gets closer to the other side.
	 */
	private boolean crossesSeam(Coordinate p, Coordinate q, Coordinate direction, double distance, IndexedFacetDistance sourceOutline) {

		Coordinate origin = plan.backward(q.x + distance * direction.x, q.y + distance * direction.y);
		Coordinate edge = sourceOutline.nearestPoints(GEOM_FACTORY.createPoint(origin))[0];
		double ex = origin.x - p.x;
		double ey = origin.y - p.y;

		return ex * direction.x + ey * direction.y > 0 && edge.distance(p) > edge.distance(origin) + sourceSpacing;
	}

	/**
	 * Moves a point onto an outline, if it is nearby and lies in roughly the given
	 * direction. Returns null otherwise.
	 */
	private static Coordinate snap(Coordinate p, Coordinate direction, IndexedFacetDistance outline, double reach) {

		Coordinate q = outline.nearestPoints(GEOM_FACTORY.createPoint(p))[0];
		double ex = q.x - p.x;
		double ey = q.y - p.y;
		double d = Math.sqrt(ex * ex + ey * ey);

		if (d > reach || (d > 0.1 * reach && ex * direction.x + ey * direction.y < 0.3 * d)) {
			return null;
		}

		return q.copy();
	}

	/**
	 * Samples a shape's outline (including its vertices), giving each point and its
	 * outward normal.
	 */
	private static List<Coordinate[]> outline(Geometry shape, double spacing) {

		List<Coordinate[]> out = new ArrayList<>();

		for (int g = 0; g < shape.getNumGeometries(); g++) {
			for (Coordinate[][] ring : outline((Polygon) shape.getGeometryN(g), spacing)) {
				out.addAll(Arrays.asList(ring));
			}
		}

		return out;
	}

	/**
	 * Samples each ring of a polygon, starting with the shell.
	 */
	private static List<Coordinate[][]> outline(Polygon polygon, double spacing) {

		List<Coordinate[][]> rings = new ArrayList<>();

		for (int r = -1; r < polygon.getNumInteriorRing(); r++) {

			Coordinate[] c = (r < 0 ? polygon.getExteriorRing() : polygon.getInteriorRingN(r)).getCoordinates();

			/*
			 * Interior is on the left of a CCW shell, and of a CW hole.
			 */
			double side = Orientation.isCCW(c) == r < 0 ? 1 : -1;
			double carried = 0;
			List<Coordinate[]> out = new ArrayList<>();

			for (int i = 0; i < c.length - 1; i++) {

				double ex = c[i + 1].x - c[i].x;
				double ey = c[i + 1].y - c[i].y;
				double length = Math.sqrt(ex * ex + ey * ey);

				if (length == 0) {
					continue;
				}

				Coordinate normal = new Coordinate(side * ey / length, -side * ex / length);
				Coordinate before = c[i == 0 ? c.length - 2 : i - 1];
				double bx = c[i].x - before.x;
				double by = c[i].y - before.y;
				double b = Math.sqrt(bx * bx + by * by);
				boolean corner = b > 0 && (bx * ex + by * ey) / (b * length) < 0.9;

				if (corner) {
					double mx = normal.x + side * by / b;
					double my = normal.y - side * bx / b;
					double m = Math.max(1e-9, Math.sqrt(mx * mx + my * my));
					out.add(new Coordinate[] { c[i].copy(), new Coordinate(mx / m, my / m) });
					carried = 0;
				}

				double d = spacing - carried;

				while (d < length - (0.25 * spacing)) {
					out.add(new Coordinate[] { new Coordinate(c[i].x + ex * d / length, c[i].y + ey * d / length), normal });
					d += spacing;
				}

				carried = length - (d - spacing);
			}

			if (out.size() < 3) {
				out.clear();
				for (int i = 0; i < c.length - 1; i++) {
					out.add(new Coordinate[] { c[i].copy(), new Coordinate() });
				}
			}

			rings.add(out.toArray(Coordinate[][]::new));
		}

		return rings;
	}

	/**
	 * Embeds a geometry made from a (non-group) shape.
	 */
	private Part part(Geometry geometry, PShapeData style, Map<Coordinate, Node> mapped) {

		List<Piece> pieces = new ArrayList<>();
		embed(morph.sourceToLocal().transform(geometry), pieces, mapped);

		return moment -> {

			List<Geometry> out = new ArrayList<>(pieces.size());

			for (Piece piece : pieces) {
				out.addAll(piece.at(moment));
			}

			Geometry g = out.size() == 1 ? out.get(0) : GEOM_FACTORY.buildGeometry(out);

			return style.applyTo(PGS_Conversion.toPShape(g));
		};
	}

	private void embed(Geometry geometry, List<Piece> pieces, Map<Coordinate, Node> mapped) {

		if (geometry instanceof Point p) {

			if (!p.isEmpty()) {
				Node n = node(p.getCoordinate());
				pieces.add(moment -> List.of(GEOM_FACTORY.createPoint(moment.at(n))));
			}

		} else if (geometry instanceof LineString line) {

			for (List<Node> arc : arcs(line.getCoordinates(), mapped)) {
				pieces.add(moment -> List.of(GEOM_FACTORY.createLineString(moment.at(arc))));
			}

		} else if (geometry instanceof Polygon polygon) {

			embedPolygon(polygon, pieces, mapped);

		} else {

			for (int i = 0; i < geometry.getNumGeometries(); i++) {
				embed(geometry.getGeometryN(i), pieces, mapped);
			}
		}
	}

	/**
	 * Maps a polygon. If a tear passes through it, or starts inside it, the polygon
	 * is stretched over the resulting gap, and then clipped to the morphed shape.
	 */
	private void embedPolygon(Polygon polygon, List<Piece> pieces, Map<Coordinate, Node> mapped) {

		if (polygon.isEmpty()) {
			return;
		}

		List<List<Node>> rings = new ArrayList<>();
		boolean torn = false;

		for (int r = -1; r < polygon.getNumInteriorRing(); r++) {

			LinearRing ring = r < 0 ? polygon.getExteriorRing() : polygon.getInteriorRingN(r);
			List<Node> nodes = nodes(ring.getCoordinates(), mapped);
			torn |= nodes.removeIf(n -> n == null);
			rings.add(nodes);
		}

		/*
		 * Ignore slivers, which are due to curved outlines being approximated.
		 */
		if (!torn) {
			Geometry end = GeometryFixer.fix(polygon(rings, new Moment(1, new AffineTransformation())));
			torn = !targetPrepared.covers(end) && OverlayNGRobust.overlay(end, target, OverlayNG.DIFFERENCE).getArea() > 0.1 * targetStep * targetStep;
		}

		if (!torn) {
			pieces.add(moment -> {

				/*
				 * Faces can fold or collapse where they are squeezed against the outline.
				 */
				Polygon face = polygon(rings, moment);

				return List.of(face.isValid() ? face : clean(face));
			});
			return;
		}

		pieces.add(moment -> {

			Polygon stretched = polygon(rings, moment);

			if (moment.t == 0) {
				return List.of(stretched);
			}

			Geometry fixed = GeometryFixer.fix(stretched);
			List<Geometry> out = new ArrayList<>();

			for (Geometry component : moment.shape()) {
				for (Object o : PolygonExtracter.getPolygons(OverlayNGRobust.overlay(fixed, component, OverlayNG.INTERSECTION))) {
					if (((Polygon) o).getArea() > 1e-3 * targetStep * targetStep) {
						out.add(clean((Polygon) o));
					}
				}
			}

			return out;
		});
	}

	/**
	 * Pulls the target's outline back to the source. Parts of it come from the
	 * source's outline, and others from tears in its interior.
	 */
	private synchronized List<List<List<Node>>> targetRings() {

		if (targetRings == null) {

			List<List<List<Node>>> all = new ArrayList<>();
			IndexedPointInAreaLocator sourceLocator = new IndexedPointInAreaLocator(source);

			for (int g = 0; g < target.getNumGeometries(); g++) {

				List<List<Node>> rings = new ArrayList<>();

				for (Coordinate[][] samples : outline((Polygon) target.getGeometryN(g), targetStep)) {

					List<Node> ring = new ArrayList<>(
							Arrays.stream(samples).parallel().map(s -> new Node(origin(s[0], s[1], sourceLocator), s[0])).toList());

					ring.add(ring.get(0));
					rings.add(ring);
				}

				all.add(rings);
			}

			targetRings = all;
		}

		return targetRings;
	}

	/**
	 * Finds the origin of a point on the target's outline: starting from an estimate
	 * within the source, moves outwards until reaching the source's outline, or a
	 * tear.
	 */
	private Coordinate origin(Coordinate q, Coordinate direction, IndexedPointInAreaLocator sourceLocator) {

		Coordinate p = plan.backward(q.x, q.y);
		double step = sourceSpacing / 8;
		int steps = 32;
		double lo = 0;
		double hi = Double.NaN;
		Coordinate image = image(p);

		for (int i = 1; i <= steps; i++) {

			Coordinate c = new Coordinate(p.x + i * step * direction.x, p.y + i * step * direction.y);
			Coordinate next = sourceLocator.locate(c) == Location.EXTERIOR ? null : image(c);

			if (next == null || next.distance(image) > JUMP * targetSpacing) {
				hi = i * step;
				break;
			}

			lo = i * step;
			image = next;
		}

		if (Double.isNaN(hi)) {
			return p;
		}

		for (int i = 0; i < 10; i++) {

			double mid = (lo + hi) / 2;
			Coordinate c = new Coordinate(p.x + mid * direction.x, p.y + mid * direction.y);
			Coordinate next = sourceLocator.locate(c) == Location.EXTERIOR ? null : image(c);

			if (next == null || next.distance(image) > JUMP / 2 * targetSpacing) {
				hi = mid;
			} else {
				lo = mid;
				image = next;
			}
		}

		return new Coordinate(p.x + lo * direction.x, p.y + lo * direction.y);
	}

	/**
	 * One moment of the morph.
	 */
	private final class Moment {

		private final double t;
		private final AffineTransformation toWorld;
		private List<Geometry> shape;

		Moment(double t, AffineTransformation toWorld) {
			this.t = t;
			this.toWorld = toWorld;
		}

		/**
		 * Position of a node, at the precision of a PShape's vertices.
		 */
		Coordinate at(Node node) {

			Coordinate c = node.at(t);
			toWorld.transform(c, c);

			return new Coordinate((float) c.x, (float) c.y);
		}

		Coordinate[] at(List<Node> nodes) {
			return nodes.stream().map(this::at).toArray(Coordinate[]::new);
		}

		/**
		 * The components of the target, as they are at this moment.
		 */
		List<Geometry> shape() {

			if (shape == null) {

				shape = new ArrayList<>();

				for (List<List<Node>> rings : targetRings()) {

					Geometry g = GeometryFixer.fix(polygon(rings.subList(0, 1), this));

					for (List<Node> hole : rings.subList(1, rings.size())) {
						g = OverlayNGRobust.overlay(g, GeometryFixer.fix(polygon(List.of(hole), this)), OverlayNG.DIFFERENCE);
					}

					shape.add(g);
				}
			}

			return shape;
		}
	}

	/**
	 * Repairs a polygon such that it remains valid when its coordinates are rounded
	 * to those of a PShape.
	 */
	private static Geometry clean(Polygon polygon) {
		return GeometryPrecisionReducer.reduce(GeometryFixer.fix(polygon), new PrecisionModel(1000));
	}

	private static Polygon polygon(List<List<Node>> rings, Moment moment) {

		LinearRing[] out = new LinearRing[rings.size()];

		for (int i = 0; i < out.length; i++) {
			out[i] = GEOM_FACTORY.createLinearRing(moment.at(rings.get(i)));
		}

		return GEOM_FACTORY.createPolygon(out[0], Arrays.copyOfRange(out, 1, out.length));
	}

	/**
	 * Maps a line, splitting it at tears.
	 */
	private List<List<Node>> arcs(Coordinate[] line, Map<Coordinate, Node> mapped) {

		List<List<Node>> arcs = new ArrayList<>();
		List<Node> arc = new ArrayList<>();
		arcs.add(arc);
		List<Node> nodes = nodes(line, mapped);

		for (Node n : nodes) {
			if (n == null) {
				arc = new ArrayList<>();
				arcs.add(arc);
			} else {
				arc.add(n);
			}
		}

		/*
		 * The start of a closed line isn't a real break.
		 */
		if (arcs.size() > 1 && nodes.get(0) == nodes.get(nodes.size() - 1)) {
			List<Node> last = arcs.remove(arcs.size() - 1);
			last.addAll(arcs.get(0).subList(1, arcs.get(0).size()));
			arcs.set(0, last);
		}

		arcs.removeIf(a -> a.size() < 2);

		return arcs;
	}

	/**
	 * Subdivides and maps a line, with null marking tears. A closed line starts and
	 * ends with the same node.
	 */
	private List<Node> nodes(Coordinate[] line, Map<Coordinate, Node> mapped) {

		List<Node> out = new ArrayList<>();
		boolean closed = line.length > 3 && line[0].equals2D(line[line.length - 1]);
		Node first = node(line[0], mapped);
		Node from = first;
		out.add(from);

		for (int i = 1; i < line.length; i++) {

			Node to = closed && i == line.length - 1 ? first : node(line[i], mapped);

			/*
			 * Always subdivide in the same direction, so that shared edges of a mesh remain
			 * identical.
			 */
			List<Node> between = new ArrayList<>();

			if (from.p.compareTo(to.p) <= 0) {
				subdivide(from, to, between, mapped);
			} else {
				subdivide(to, from, between, mapped);
				Collections.reverse(between);
			}

			out.addAll(between);
			out.add(to);
			from = to;
		}

		return out;
	}

	/**
	 * Adds the nodes strictly between two others, with null marking a tear.
	 */
	private void subdivide(Node a, Node b, List<Node> out, Map<Coordinate, Node> mapped) {

		int steps = Math.max(1, (int) Math.ceil(a.p.distance(b.p) / sourceStep));
		Node previous = a;

		for (int i = 1; i <= steps; i++) {

			double s = i / (double) steps;
			Node next = i == steps ? b : node(new Coordinate(a.p.x + s * (b.p.x - a.p.x), a.p.y + s * (b.p.y - a.p.y)), mapped);
			refine(previous, next, out, mapped);

			if (i < steps) {
				out.add(next);
			}

			previous = next;
		}
	}

	/**
	 * Bisects a segment until its image is short. If that never happens, the image
	 * is discontinuous.
	 */
	private void refine(Node a, Node b, List<Node> out, Map<Coordinate, Node> mapped) {

		if (a.q.distance(b.q) <= targetStep) {
			return;
		}

		if (a.p.distance(b.p) < 1e-4 * sourceSpacing) {
			out.add(null);
			return;
		}

		Node mid = node(new Coordinate((a.p.x + b.p.x) / 2, (a.p.y + b.p.y) / 2), mapped);
		refine(a, mid, out, mapped);
		out.add(mid);
		refine(mid, b, out, mapped);
	}

	/**
	 * A point of the source, and its image in the target.
	 */
	private record Node(Coordinate p, Coordinate q) {

		Coordinate at(double t) {
			return new Coordinate(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y));
		}
	}

	/**
	 * A point on the source's outline.
	 *
	 * @param image where the entropic map sends it
	 * @param goal  where it should go
	 * @param reach distance in the target over which its correction applies
	 */
	private record Anchor(Coordinate p, Coordinate image, Coordinate goal, double reach) {
	}

	/**
	 * The share of each nearby anchor's correction that applies to some point. Only
	 * the first few entries (as given by size) are used.
	 */
	private record Weights(int[] anchor, double[] weight, int size) {
	}

	private interface Part {
		PShape at(Moment moment);
	}

	private interface Piece {
		List<Geometry> at(Moment moment);
	}

	/**
	 * Entropy-regularised transport between two particle sets, extended to the whole
	 * plane.
	 */
	private static final class Plan {

		private final int n;
		private final double[] x;
		private final double[] y;
		private final double[] tx;
		private final double[] ty;
		private final double[] u;
		private final double[] v;
		private final double epsilon;

		/**
		 * Starts from the unregularised solution, which determines the few pairs of
		 * particles that can have any significant share of the regularised one.
		 */
		Plan(double[] x, double[] y, double[] tx, double[] ty, double[] potential, double epsilon) {

			this.n = x.length;
			this.x = x;
			this.y = y;
			this.tx = tx;
			this.ty = ty;
			this.epsilon = epsilon;

			u = new double[n];
			v = potential.clone();

			for (int i = 0; i < n; i++) {
				u[i] = cost(i, i) - v[i];
			}

			int[][] rows = new int[n][];
			int[] buffer = new int[n];

			for (int i = 0; i < n; i++) {

				int size = 0;

				for (int j = 0; j < n; j++) {
					if (i == j || cost(i, j) - u[i] - v[j] < CUTOFF * epsilon) {
						buffer[size++] = j;
					}
				}

				rows[i] = Arrays.copyOf(buffer, size);
			}

			/*
			 * Sinkhorn's algorithm. The kernel is taken relative to the initial potentials,
			 * so that it only needs evaluating once; a and b are the exponentials of the
			 * changes to u and v.
			 */
			double[][] kernel = new double[n][];

			for (int i = 0; i < n; i++) {
				kernel[i] = new double[rows[i].length];
				for (int k = 0; k < kernel[i].length; k++) {
					int j = rows[i][k];
					kernel[i][k] = FastMath.exp((u[i] + v[j] - cost(i, j)) / epsilon);
				}
			}

			double[] a = new double[n];
			double[] b = new double[n];
			double[] sums = new double[n];
			Arrays.fill(a, 1);
			Arrays.fill(b, 1);

			for (int iteration = 0; iteration < SINKHORN_ITERATIONS; iteration++) {

				double change = 0;
				Arrays.fill(sums, 0);

				for (int i = 0; i < n; i++) {

					int[] row = rows[i];
					double[] weights = kernel[i];
					double sum = 0;

					for (int k = 0; k < row.length; k++) {
						sum += weights[k] * b[row[k]];
					}

					double next = 1 / sum;
					change = Math.max(change, Math.abs(Math.log(next / a[i])));
					a[i] = next;

					for (int k = 0; k < row.length; k++) {
						sums[row[k]] += weights[k] * next;
					}
				}

				for (int j = 0; j < n; j++) {
					b[j] = 1 / sums[j];
				}

				if (iteration > 0 && change < 1e-3) {
					break;
				}
			}

			for (int i = 0; i < n; i++) {
				u[i] += epsilon * Math.log(a[i]);
				v[i] += epsilon * Math.log(b[i]);
			}
		}

		private double cost(int i, int j) {
			double ex = x[i] - tx[j];
			double ey = y[i] - ty[j];
			return ex * ex + ey * ey;
		}

		/**
		 * Maps any point from source to target.
		 */
		Coordinate forward(double px, double py) {
			return project(px, py, tx, ty, v);
		}

		/**
		 * Maps any point from target to source.
		 */
		Coordinate backward(double px, double py) {
			return project(px, py, x, y, u);
		}

		/**
		 * Standard deviation, in some direction, of the target particles that a source
		 * point is spread over.
		 */
		double forwardSpread(Coordinate p, Coordinate direction) {
			return spread(p, direction, tx, ty, v);
		}

		double backwardSpread(Coordinate p, Coordinate direction) {
			return spread(p, direction, x, y, u);
		}

		private double spread(Coordinate p, Coordinate direction, double[] qx, double[] qy, double[] potentials) {

			double min = Double.POSITIVE_INFINITY;

			for (int i = 0; i < n; i++) {
				double ex = qx[i] - p.x;
				double ey = qy[i] - p.y;
				min = Math.min(min, ex * ex + ey * ey - potentials[i]);
			}

			double sum = 0;
			double mean = 0;
			double square = 0;

			for (int i = 0; i < n; i++) {

				double ex = qx[i] - p.x;
				double ey = qy[i] - p.y;
				double d = (ex * ex + ey * ey - potentials[i] - min) / epsilon;

				if (d < CUTOFF) {
					double w = FastMath.exp(-d);
					double s = ex * direction.x + ey * direction.y;
					sum += w;
					mean += w * s;
					square += w * s * s;
				}
			}

			mean /= sum;

			return Math.sqrt(Math.max(0, square / sum - mean * mean));
		}

		private Coordinate project(double px, double py, double[] qx, double[] qy, double[] potentials) {

			double min = Double.POSITIVE_INFINITY;

			for (int i = 0; i < n; i++) {
				double ex = qx[i] - px;
				double ey = qy[i] - py;
				min = Math.min(min, ex * ex + ey * ey - potentials[i]);
			}

			double sum = 0;
			double sx = 0;
			double sy = 0;

			for (int i = 0; i < n; i++) {

				double ex = qx[i] - px;
				double ey = qy[i] - py;
				double d = (ex * ex + ey * ey - potentials[i] - min) / epsilon;

				if (d < CUTOFF) {
					double w = FastMath.exp(-d);
					sum += w;
					sx += w * qx[i];
					sy += w * qy[i];
				}
			}

			return new Coordinate(sx / sum, sy / sum);
		}
	}
}
