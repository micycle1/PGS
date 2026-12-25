package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Objects;
import java.util.function.Supplier;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateSequence;
import org.locationtech.jts.geom.CoordinateSequenceFilter;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.TopologyException;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.operation.overlayng.OverlayNG;

import com.github.micycle1.geoblitz.YStripesPointInAreaLocator;

import micycle.pgs.PGS_Conversion;
import processing.core.PShape;

/**
 * Generates “flow” contours that fill the interior of a polygonal shape with
 * bendy, nested lines following the structural flow of the shape.
 * <p>
 * The output field is a blend of two components:
 * <ul>
 * <li>a longitudinal component: distance to the shape's (simplified) medial
 * axis, producing concentric bands around the skeleton;</li>
 * <li>a transverse component: travel time of a wavefront (solved with a
 * fast-sweeping Eikonal solver) washing over the shape from a direction, with a
 * boundary-dependent slowness producing bowed contours.</li>
 * </ul>
 * The blended scalar field is smoothed with a masked blur, contoured with
 * marching squares, and the contour lines are clipped to the shape interior.
 *
 * @author Michael Carleton
 */
public final class FlowContours {

	private FlowContours() {
	}

	/**
	 * Computes flow contours for a polygonal geometry.
	 *
	 * @param g         polygonal geometry (may contain holes)
	 * @param skeleton  supplies the (simplified) medial axis linework of {@code g};
	 *                  only invoked when the longitudinal component is required
	 *                  (i.e. {@code cos(angle) != 0})
	 * @param spacing   distance between adjacent contour lines (clamped to ≥1)
	 * @param curviness normalised bend strength in [0...1]
	 * @param angle     orientation of contour lines relative to the flow, in
	 *                  radians
	 * @param flowAngle direction the flow sweeps from, in radians
	 * @return contour linework clipped to the interior of {@code g}
	 */
	public static List<Geometry> flowContours(Geometry g, Supplier<Geometry> skeleton, double spacing, double curviness, double angle, double flowAngle) {

		final double s = Math.max(1, spacing);
		final double c = Math.max(0, Math.min(1, curviness));

		final double along = Math.abs(Math.cos(angle));
		final double across = Math.abs(Math.sin(angle));

		final boolean useAxis = along > 1e-9;
		final boolean useChain = across > 1e-9;
		final boolean useBend = useChain && c > 0;

		/*
		 * Build immutable distance indices once. Neither allocates objects during
		 * distance queries.
		 */
		final SegmentDistanceBVH axis;

		if (useAxis) {
			axis = new SegmentDistanceBVH(skeleton.get());
		} else {
			axis = null;
		}

		final SegmentDistanceBVH walls = useBend ? new SegmentDistanceBVH(g) : null;

		final double sampleSpacing = Math.max(1, s / 6);

		final var env = g.getEnvelopeInternal();
		env.expandBy(s);

		final double minX = env.getMinX();
		final double minY = env.getMinY();
		final double maxX = env.getMaxX();
		final double maxY = env.getMaxY();

		final double width = maxX - minX;
		final double height = maxY - minY;

		final double[] bounds = { minX, minY, maxX, maxY };

		final int nx = Math.max(3, (int) Math.ceil(width / sampleSpacing) + 1);
		final int ny = Math.max(3, (int) Math.ceil(height / sampleSpacing) + 1);

		final double cellW = width / (nx - 1);
		final double cellH = height / (ny - 1);

		final int n = Math.multiplyExact(nx, ny);

		final boolean[] inside = new boolean[n];

		/*
		 * z serves as both the Eikonal field and final scalar field. Slowness storage
		 * is recycled by the masked blur.
		 */
		final float[] z = new float[n];
		final float[] slowness = useChain ? new float[n] : null;

		final var locator = new YStripesPointInAreaLocator(g);

		final double bend = 2 * c;
		final double bendFactor = 1 + c;

		final float exteriorCost = 4;

		/*
		 * Precompute sample positions. Also ensures all stages use exactly the same
		 * sample coordinates.
		 */
		final double[] xs = new double[nx];

		for (int x = 0; x < nx; x++) {
			xs[x] = minX + x * cellW;
		}

		/*
		 * Stage 1: interior mask, slowness and (when possible) axis field.
		 */
		gridRows(ny, n).forEach(iy -> {
			final double y = minY + iy * cellH;
			final Coordinate p = new Coordinate(0, y);

			int i = iy * nx;

			if (!useChain) {
				/*
				 * Pure longitudinal field. Compute everything in one pass.
				 */
				for (int ix = 0; ix < nx; ix++, i++) {
					final double x = xs[ix];
					p.x = x;

					inside[i] = locator.locate(p) != Location.EXTERIOR;
					z[i] = (float) (along * axis.distance(x, y));
				}

			} else if (!useBend) {
				/*
				 * No boundary distance queries required.
				 */
				for (int ix = 0; ix < nx; ix++, i++) {
					p.x = xs[ix];

					final boolean in = locator.locate(p) != Location.EXTERIOR;

					inside[i] = in;
					slowness[i] = in ? 1 : exteriorCost;
				}

			} else {
				for (int ix = 0; ix < nx; ix++, i++) {
					final double x = xs[ix];
					p.x = x;

					if (locator.locate(p) == Location.EXTERIOR) {
						slowness[i] = exteriorCost;
						continue;
					}

					inside[i] = true;
					final double d = walls.distance(x, y);

					/*
					 * Algebraically equivalent to:
					 *
					 * (1 + bend * 0.5) / (1 + bend * d / (d + s))
					 *
					 * but requires only one division.
					 */
					slowness[i] = (float) (bendFactor * (d + s) / ((1 + bend) * d + s));
				}
			}
		});

		/*
		 * Stage 2: solve the travel-time field directly into z.
		 */
		if (useChain) {
			Arrays.fill(z, Float.POSITIVE_INFINITY);

			final double centerX = (minX + maxX) * 0.5;
			final double centerY = (minY + maxY) * 0.5;
			final double rootRadius = 0.55 * Math.hypot(width, height);

			final double rootX = centerX + rootRadius * Math.cos(flowAngle);
			final double rootY = centerY + rootRadius * Math.sin(flowAngle);

			seedCircularBoundary(z, nx, ny, bounds, cellW, cellH, rootX, rootY);

			fastSweepEikonal(z, slowness, nx, ny, cellW, cellH, (float) (s * 0.001), 64);

			/*
			 * Stage 3: compose fields in place.
			 *
			 * Skip entirely for perpendicular contours.
			 */
			if (useAxis) {
				gridRows(ny, n).forEach(iy -> {
					final double y = minY + iy * cellH;
					int i = iy * nx;

					for (int ix = 0; ix < nx; ix++, i++) {
						z[i] = (float) (along * axis.distance(xs[ix], y) + across * z[i]);
					}
				});

			} else if (across != 1.0) {
				for (int i = 0; i < n; i++) {
					z[i] = (float) (across * z[i]);
				}
			}
		}

		/*
		 * Stage 4: masked smoothing.
		 *
		 * Recycle slowness as temporary storage and simultaneously determine the
		 * maximum interior value.
		 */
		final int blurRadius = Math.max(1, (int) Math.round(s / (4 * sampleSpacing)));

		final float maxInside = blurGridMasked(z, inside, nx, ny, blurRadius, 2, slowness);

		final double isolineMax = Float.isFinite(maxInside) ? maxInside : Double.NaN;

		/*
		 * Stage 5: contour extraction.
		 */
		final var isolines = MarchingSquares.isolines(z, nx, ny, bounds, s, s * 0.5, isolineMax).keySet();

		final List<LineString> lines = new ArrayList<>(isolines.size());

		for (PShape isoline : isolines) {
			Geometry lg = PGS_Conversion.fromPShape(isoline);

			if (lg instanceof Polygon) {
				lg = lg.getBoundary();
			}

			collectContourLines(lg, lines);
		}

		/*
		 * Stage 6: clip only contours crossing the polygon boundary.
		 */
		final PreparedGeometry prepared = PreparedGeometryFactory.prepare(g);
		final var shapeEnvelope = g.getEnvelopeInternal();

		final var stream = lines.size() >= 64 ? lines.parallelStream() : lines.stream();

		final List<Geometry> clipped = stream.map(line -> {
			final var lineEnvelope = line.getEnvelopeInternal();

			if (!shapeEnvelope.intersects(lineEnvelope)) {
				return (Geometry) null;
			}
			if (shapeEnvelope.covers(lineEnvelope) && prepared.covers(line)) {
				return (Geometry) line;
			}
			if (!prepared.intersects(line)) {
				return null;
			}

			try {
				final Geometry section = OverlayNG.overlay(line, g, OverlayNG.INTERSECTION);
				return section.isEmpty() ? null : section;
			} catch (TopologyException e) {
				return null;
			}

		}).filter(Objects::nonNull).collect(Collectors.toList());

		return clipped;
	}

	private static final class SegmentDistanceBVH {

		private static final int LEAF_SIZE = 8;

		private final Segment[] segments;
		private final Node root;

		private static final class Segment {

			final double ax, ay;
			final double bx, by;

			final double dx, dy;
			final double invLengthSquared;

			final double cx, cy;

			Segment(double ax, double ay, double bx, double by) {
				this.ax = ax;
				this.ay = ay;
				this.bx = bx;
				this.by = by;

				dx = bx - ax;
				dy = by - ay;

				final double lengthSquared = dx * dx + dy * dy;

				invLengthSquared = lengthSquared > 0 ? 1.0 / lengthSquared : 0;

				cx = (ax + bx) * 0.5;
				cy = (ay + by) * 0.5;
			}
		}

		private static final class Node {
			double minX, minY;
			double maxX, maxY;
			Node left, right;
			int start, end;
		}

		private static final Comparator<Segment> SORT_X = Comparator.comparingDouble(s -> s.cx);
		private static final Comparator<Segment> SORT_Y = Comparator.comparingDouble(s -> s.cy);

		SegmentDistanceBVH(Geometry geometry) {
			final List<Segment> list = new ArrayList<>(geometry.getNumPoints());

			geometry.apply(new CoordinateSequenceFilter() {

				@Override
				public void filter(CoordinateSequence seq, int i) {
					if (i > 0) {
						list.add(new Segment(seq.getX(i - 1), seq.getY(i - 1), seq.getX(i), seq.getY(i)));

					} else if (seq.size() == 1) {
						final double x = seq.getX(0);
						final double y = seq.getY(0);

						list.add(new Segment(x, y, x, y));
					}
				}

				@Override
				public boolean isDone() {
					return false;
				}

				@Override
				public boolean isGeometryChanged() {
					return false;
				}
			});

			if (list.isEmpty()) {
				throw new IllegalArgumentException("Cannot index an empty geometry");
			}

			segments = list.toArray(new Segment[0]);
			root = build(0, segments.length);
		}

		private Node build(int start, int end) {
			final Node node = new Node();

			double minX = Double.POSITIVE_INFINITY;
			double minY = Double.POSITIVE_INFINITY;
			double maxX = Double.NEGATIVE_INFINITY;
			double maxY = Double.NEGATIVE_INFINITY;

			for (int i = start; i < end; i++) {
				final Segment s = segments[i];

				minX = Math.min(minX, Math.min(s.ax, s.bx));
				minY = Math.min(minY, Math.min(s.ay, s.by));

				maxX = Math.max(maxX, Math.max(s.ax, s.bx));
				maxY = Math.max(maxY, Math.max(s.ay, s.by));
			}

			node.minX = minX;
			node.minY = minY;
			node.maxX = maxX;
			node.maxY = maxY;

			if (end - start <= LEAF_SIZE) {
				node.start = start;
				node.end = end;
				return node;
			}

			final boolean splitX = maxX - minX >= maxY - minY;

			Arrays.sort(segments, start, end, splitX ? SORT_X : SORT_Y);

			final int mid = (start + end) >>> 1;

			node.left = build(start, mid);
			node.right = build(mid, end);

			return node;
		}

		double distance(double x, double y) {
			return Math.sqrt(nearest(root, x, y, Double.POSITIVE_INFINITY));
		}

		private double nearest(Node node, double x, double y, double best) {
			if (node.left == null) {
				for (int i = node.start; i < node.end; i++) {
					final Segment s = segments[i];

					final double px = x - s.ax;
					final double py = y - s.ay;

					final double t = (px * s.dx + py * s.dy) * s.invLengthSquared;

					final double ex;
					final double ey;

					if (t <= 0) {
						ex = px;
						ey = py;

					} else if (t >= 1) {
						ex = x - s.bx;
						ey = y - s.by;

					} else {
						ex = px - t * s.dx;
						ey = py - t * s.dy;
					}

					final double d2 = ex * ex + ey * ey;

					if (d2 < best) {
						best = d2;

						if (best == 0) {
							return 0;
						}
					}
				}

				return best;
			}

			Node near = node.left;
			Node far = node.right;

			double nearDist = boxDistanceSquared(near, x, y);
			double farDist = boxDistanceSquared(far, x, y);

			/*
			 * Visit the nearer child first to establish a tight upper bound as early as
			 * possible.
			 */
			if (nearDist > farDist) {
				final Node tmpNode = near;
				near = far;
				far = tmpNode;

				final double tmpDist = nearDist;
				nearDist = farDist;
				farDist = tmpDist;
			}

			if (nearDist < best) {
				best = nearest(near, x, y, best);
				if (farDist < best) {
					best = nearest(far, x, y, best);
				}
			}

			return best;
		}

		private static double boxDistanceSquared(Node node, double x, double y) {
			final double dx = x < node.minX ? node.minX - x : x > node.maxX ? x - node.maxX : 0;
			final double dy = y < node.minY ? node.minY - y : y > node.maxY ? y - node.maxY : 0;

			return dx * dx + dy * dy;
		}
	}

	private static IntStream gridRows(int ny, int n) {
		final IntStream rows = IntStream.range(0, ny);
		return n >= 32768 && ny >= 8 ? rows.parallel() : rows;
	}

	private static void collectContourLines(Geometry geometry, List<LineString> lines) {
		if (geometry instanceof LineString) {
			lines.add((LineString) geometry);
		} else if (geometry instanceof GeometryCollection) {
			for (int i = 0, n = geometry.getNumGeometries(); i < n; i++) {
				collectContourLines(geometry.getGeometryN(i), lines);
			}
		}
	}

	private static void seedCircularBoundary(float[] field, int nx, int ny, double[] bounds, double cellW, double cellH, double rootX, double rootY) {
		final double minX = bounds[0];
		final double minY = bounds[1];
		final double maxX = bounds[2];
		final double maxY = bounds[3];

		final double dxLeft = minX - rootX;
		final double dxRight = maxX - rootX;

		final double dyTop = minY - rootY;
		final double dyBottom = maxY - rootY;

		final double left2 = dxLeft * dxLeft;
		final double right2 = dxRight * dxRight;
		final double top2 = dyTop * dyTop;
		final double bottom2 = dyBottom * dyBottom;

		/*
		 * Closest sampled X and Y coordinates on the perimeter.
		 */
		final int closestX = (int) Math.max(0, Math.min(nx - 1, Math.round((rootX - minX) / cellW)));
		final int closestY = (int) Math.max(1, Math.min(ny - 2, Math.round((rootY - minY) / cellH)));

		final double dx = minX + closestX * cellW - rootX;
		final double dy = minY + closestY * cellH - rootY;

		final double minSeed = Math.sqrt(Math.min(dx * dx + Math.min(top2, bottom2), dy * dy + Math.min(left2, right2)));

		final int bottomRow = (ny - 1) * nx;

		for (int x = 0; x < nx; x++) {
			final double d = minX + x * cellW - rootX;
			final double d2 = d * d;

			field[x] = (float) (Math.sqrt(d2 + top2) - minSeed);
			field[bottomRow + x] = (float) (Math.sqrt(d2 + bottom2) - minSeed);
		}

		for (int y = 1, i = nx; y < ny - 1; y++, i += nx) {
			final double d = minY + y * cellH - rootY;
			final double d2 = d * d;

			field[i] = (float) (Math.sqrt(left2 + d2) - minSeed);
			field[i + nx - 1] = (float) (Math.sqrt(right2 + d2) - minSeed);
		}
	}

	/**
	 * Normalised masked blur: values cannot bleed through exterior regions or
	 * polygon holes.
	 */
	private static float blurGridMasked(float[] field, boolean[] mask, int nx, int ny, int radius, int passes, float[] scratch) {

		final int n = field.length;
		final float[] numerator = scratch != null ? scratch : new float[n];
		final float[] denominator = new float[n];

		/*
		 * Explicitly zero exterior numerator values because scratch may contain the
		 * previous slowness field.
		 */
		for (int i = 0; i < n; i++) {
			if (mask[i]) {
				numerator[i] = field[i];
				denominator[i] = 1;
			} else {
				numerator[i] = 0;
			}
		}

		blurGrid(numerator, nx, ny, radius, passes);
		blurGrid(denominator, nx, ny, radius, passes);

		float maxInside = Float.NEGATIVE_INFINITY;

		for (int i = 0; i < n; i++) {
			final float weight = denominator[i];

			if (weight > 1e-6f) {
				final float value = numerator[i] / weight;
				field[i] = value;

				if (mask[i] && value > maxInside) {
					maxInside = value;
				}

			} else if (mask[i] && field[i] > maxInside) {
				maxInside = field[i];
			}
		}

		return maxInside;
	}

	/**
	 * Solves |grad(T)| = slowness using four-direction Gauss-Seidel fast sweeping.
	 * Border values in {@code field} are fixed.
	 */
	private static void fastSweepEikonal(float[] field, float[] slowness, int nx, int ny, double cellW, double cellH, float tolerance, int maxIterations) {

		if (nx < 3 || ny < 3) {
			return;
		}

		final double wx = 1.0 / (cellW * cellW);
		final double wy = 1.0 / (cellH * cellH);

		final double a = wx + wy;
		final double invA = 1.0 / a;
		final double wxy = wx * wy;

		for (int iteration = 0; iteration < maxIterations; iteration++) {
			float maxDelta = 0;

			maxDelta = Math.max(maxDelta, eikonalSweep(field, slowness, nx, ny, cellW, cellH, wx, wy, a, invA, wxy, 1, 1));
			maxDelta = Math.max(maxDelta, eikonalSweep(field, slowness, nx, ny, cellW, cellH, wx, wy, a, invA, wxy, -1, 1));
			maxDelta = Math.max(maxDelta, eikonalSweep(field, slowness, nx, ny, cellW, cellH, wx, wy, a, invA, wxy, 1, -1));
			maxDelta = Math.max(maxDelta, eikonalSweep(field, slowness, nx, ny, cellW, cellH, wx, wy, a, invA, wxy, -1, -1));

			if (maxDelta < tolerance) {
				return;
			}
		}
	}

	private static float eikonalSweep(float[] field, float[] slowness, int nx, int ny, double cellW, double cellH, double wx, double wy, double a, double invA,
			double wxy, int sx, int sy) {
		final int xStart = sx > 0 ? 1 : nx - 2;
		final int xEnd = sx > 0 ? nx - 1 : 0;

		final int yStart = sy > 0 ? 1 : ny - 2;
		final int yEnd = sy > 0 ? ny - 1 : 0;

		float maxDelta = 0;

		for (int y = yStart; y != yEnd; y += sy) {
			final int row = y * nx;
			final int end = row + xEnd;

			int i = row + xStart;

			float upstream = field[i - sx];

			for (; i != end; i += sx) {
				final float previous = field[i];
				final float horizontal = Math.min(upstream, field[i + sx]);
				final float vertical = Math.min(field[i - nx], field[i + nx]);

				/*
				 * Positive slowness means the upwind solution cannot be smaller than both
				 * neighboring minima.
				 */
				if (previous <= horizontal && previous <= vertical) {
					upstream = previous;
					continue;
				}

				final double slow = slowness[i];
				final double horizontalStep = horizontal + slow * cellW;
				final float candidate;

				if (horizontalStep <= vertical) {
					candidate = (float) horizontalStep;

				} else {
					final double verticalStep = vertical + slow * cellH;

					if (verticalStep <= horizontal) {
						candidate = (float) verticalStep;

					} else {
						final double delta = (double) horizontal - vertical;

						final double discriminant = a * slow * slow - wxy * delta * delta;

						if (discriminant > 0) {
							candidate = (float) ((wx * horizontal + wy * vertical + Math.sqrt(discriminant)) * invA);

						} else {
							candidate = (float) Math.min(horizontalStep, verticalStep);
						}
					}
				}

				if (candidate < previous) {
					field[i] = candidate;
					upstream = candidate;

					/*
					 * Infinity minus a finite candidate is infinity, so no explicit isFinite()
					 * check is necessary.
					 */
					maxDelta = Math.max(maxDelta, previous - candidate);

				} else {
					upstream = previous;
				}
			}
		}

		return maxDelta;
	}

	/**
	 * Separable sliding-window box blur over a row-major grid; repeated passes
	 * approximate a gaussian.
	 */
	private static void blurGrid(float[] z, int nx, int ny, int radius, int passes) {
		final float[] tmp = new float[z.length];
		final float norm = 1f / (2 * radius + 1);
		for (int pass = 0; pass < passes; pass++) {
			IntStream.range(0, ny).parallel().forEach(iy -> { // horizontal
				final int off = iy * nx;
				float sum = 0;
				for (int i = -radius; i <= radius; i++) {
					sum += z[off + clampIndex(i, nx)];
				}
				for (int ix = 0; ix < nx; ix++) {
					tmp[off + ix] = sum * norm;
					sum += z[off + clampIndex(ix + radius + 1, nx)] - z[off + clampIndex(ix - radius, nx)];
				}
			});
			IntStream.range(0, nx).parallel().forEach(ix -> { // vertical
				float sum = 0;
				for (int i = -radius; i <= radius; i++) {
					sum += tmp[clampIndex(i, ny) * nx + ix];
				}
				for (int iy = 0; iy < ny; iy++) {
					z[iy * nx + ix] = sum * norm;
					sum += tmp[clampIndex(iy + radius + 1, ny) * nx + ix] - tmp[clampIndex(iy - radius, ny) * nx + ix];
				}
			});
		}
	}

	private static int clampIndex(int i, int n) {
		return i < 0 ? 0 : (i >= n ? n - 1 : i);
	}

}
