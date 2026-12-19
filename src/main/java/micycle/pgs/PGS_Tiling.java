package micycle.pgs;

import static micycle.pgs.PGS_Conversion.toPShape;
import static micycle.pgs.PGS.GEOM_FACTORY;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.SplittableRandom;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.util.GeometryFixer;
import org.locationtech.jts.geom.util.PolygonExtracter;
import org.locationtech.jts.operation.overlayng.RingClipper;
import org.locationtech.jts.operation.polygonize.Polygonizer;
import org.locationtech.jts.operation.union.UnaryUnionOp;

import micycle.pgs.color.Colors;
import micycle.pgs.commons.AztecDiamond;
import micycle.pgs.commons.DoyleSpiral;
import micycle.pgs.commons.GilbertTessellation;
import micycle.pgs.commons.HatchTiling;
import micycle.pgs.commons.NoisePlanePartition;
import micycle.pgs.commons.NoisePlanePartition.PartitionParams;
import micycle.pgs.commons.NoisePlanePartition.SimplexParams;
import micycle.pgs.commons.PEdge;
import micycle.pgs.commons.PenroseTiling;
import micycle.pgs.commons.RectangularSubdivision;
import micycle.pgs.commons.SoftCells;
import micycle.pgs.commons.SoftCells.TangentMode;
import micycle.pgs.commons.SquareTriangleTiling;
import micycle.pgs.commons.SubstrateCracks;
import micycle.pgs.commons.TriangleSubdivision;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * Tiling, tessellation and subdivision of the plane using periodic or
 * non-periodic geometric shapes.
 * <p>
 * A tiling is created when a collection of tiles fills a plane such that no
 * gaps occur between the tiles and no two tiles overlap each other.
 * </p>
 * <p>
 * <b>Naming convention in this class:</b><br>
 * Methods ending with "subdivision" recursively break the plane down into
 * smaller and smaller shapes, usually of the same geometric type at each step
 * (for example, rectangles are split into smaller rectangles).<br>
 * Methods ending with "division" split the plane all at once, in a single step,
 * often by making several cuts or slices, with no recursion.
 * </p>
 *
 * @author Michael Carleton
 * @since 1.2.0
 */
public final class PGS_Tiling {

	private static final double ROOT3 = Math.sqrt(3); // for hex

	private PGS_Tiling() {
	}

	/**
	 * Recursively and randomly subdivides the given/bounded plane into rectangles.
	 *
	 * @param width    width of the quad subdivision plane
	 * @param height   height of the quad subdivision plane
	 * @param maxDepth maximum number of subdivisions (recursion depth)
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @see #rectSubdivision(double, double, int, long) seeded rectSubdivision()
	 */
	public static PShape rectSubdivision(final double width, final double height, final int maxDepth) {
		return rectSubdivision(width, height, maxDepth, System.nanoTime());
	}

	/**
	 * Recursively and randomly subdivides the given/bounded plane into rectangles.
	 *
	 * @param width    width of the quad subdivision plane
	 * @param height   height of the quad subdivision plane
	 * @param maxDepth maximum number of subdivisions (recursion depth)
	 * @param seed     the random seed
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @see #rectSubdivision(double, double, int) non-seeded rectSubdivision()
	 */
	public static PShape rectSubdivision(final double width, final double height, int maxDepth, final long seed) {
		maxDepth++; // so that given depth==0 returns non-divided square
		final RectangularSubdivision rectangularSubdivision = new RectangularSubdivision(width, height, maxDepth, seed);
		var division = rectangularSubdivision.divide();
		division = PGS_Conversion.setAllFillColor(division, Colors.WHITE);
		division = PGS_Conversion.setAllStrokeColor(division, Colors.PINK, 2);
		return division;
	}

	/**
	 * Recursively and randomly subdivides the given/bounded plane into triangles.
	 *
	 * @param width    width of the subdivision plane
	 * @param height   height of the subdivision plane
	 * @param maxDepth maximum number of subdivisions (recursion depth)
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @see #triangleSubdivision(double, double, int, long) seeded
	 *      triangleSubdivision()
	 */
	public static PShape triangleSubdivision(final double width, final double height, final int maxDepth) {
		return triangleSubdivision(width, height, maxDepth, System.nanoTime());
	}

	/**
	 * Recursively and randomly subdivides the given/bounded plane into triangles.
	 *
	 * @param width    width of the subdivision plane
	 * @param height   height of the subdivision plane
	 * @param maxDepth maximum number of subdivisions (recursion depth)
	 * @param seed     the random seed
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @see PGS_Tiling#triangleSubdivision(double, double, int) non-seeded
	 *      triangleSubdivision()
	 */
	public static PShape triangleSubdivision(final double width, final double height, int maxDepth, final long seed) {
		maxDepth++; // so that given depth==0 returns non-divided triangle
		final TriangleSubdivision subdivision = new TriangleSubdivision(width, height, maxDepth, seed);
		var division = subdivision.divide();
		division = PGS_Conversion.setAllFillColor(division, Colors.WHITE);
		division = PGS_Conversion.setAllStrokeColor(division, Colors.PINK, 2);
		return division;
	}

	/**
	 * Recursively and randomly subdivides the given/bounded plane into convex quad
	 * polygons.
	 *
	 * @param width  width of the plane that is subdivided
	 * @param height height of the plane that is subdivided
	 * @param depth  number of subdivisions (recursion depth)
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @see #quadSubdivision(double, double, int, long) seeded quadSubdivision()
	 */
	public static PShape quadSubdivision(final double width, final double height, final int depth) {
		return quadSubdivision(width, height, depth, System.nanoTime());
	}

	/**
	 * Recursively and randomly subdivides the given/bounded plane into convex quad
	 * polygons.
	 *
	 * @param width  width of the quad subdivision plane
	 * @param height height of the quad subdivision plane
	 * @param depth  number of subdivisions (recursion depth)
	 * @param seed   the random seed
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @see #quadSubdivision(double, double, int) non-seeded quadSubdivision()
	 */
	public static PShape quadSubdivision(final double width, final double height, final int depth, final long seed) {
		// https://openprocessing.org/sketch/1045334
		final float w = (float) width;
		final float h = (float) height;
		final float off = 0;
		final SplittableRandom r = new SplittableRandom(seed);

		final PVector p1 = new PVector(off, off);
		final PVector p2 = new PVector(w - off, off);
		final PVector p3 = new PVector(w - off, h - off);
		final PVector p4 = new PVector(off, h - off);

		final PShape divisions = new PShape(PConstants.GROUP);
		divideRect(p1, p2, p3, p4, depth, divisions, r);
		PGS_Conversion.setAllFillColor(divisions, Colors.WHITE);
		PGS_Conversion.setAllStrokeColor(divisions, Colors.PINK, 2);
		return divisions;
	}

	/**
	 * Divides the plane into a simple axis-aligned grid using square cells.
	 * <p>
	 * Grid lines are placed every {@code cellSize} units in X and Y. If
	 * {@code width} or {@code height} are not exact multiples of {@code cellSize},
	 * the last row/col will be a smaller “remainder” cell band.
	 * </p>
	 *
	 * @param width    the width of the plane
	 * @param height   the height of the plane
	 * @param cellSize the desired square cell size (must be > 0)
	 * @return a GROUP PShape containing the grid cells
	 * @since 2.2
	 */
	public static PShape squareGrid(final double width, final double height, final double cellSize) {
		if (cellSize <= 0) {
			throw new IllegalArgumentException("cellSize must be > 0");
		}

		final List<PEdge> cuts = new ArrayList<>();
		final double x = 0, y = 0;

		// boundary
		final PVector A = new PVector((float) x, (float) y);
		final PVector B = new PVector((float) (x + width), (float) y);
		final PVector C = new PVector((float) (x + width), (float) (y + height));
		final PVector D = new PVector((float) x, (float) (y + height));

		cuts.add(new PEdge(A, B));
		cuts.add(new PEdge(B, C));
		cuts.add(new PEdge(C, D));
		cuts.add(new PEdge(D, A));

		// vertical grid lines
		for (double xx = x + cellSize; xx < x + width; xx += cellSize) {
			final PVector p1 = new PVector((float) xx, (float) y);
			final PVector p2 = new PVector((float) xx, (float) (y + height));
			cuts.add(new PEdge(p1, p2));
		}

		// horizontal grid lines
		for (double yy = y + cellSize; yy < y + height; yy += cellSize) {
			final PVector p1 = new PVector((float) x, (float) yy);
			final PVector p2 = new PVector((float) (x + width), (float) yy);
			cuts.add(new PEdge(p1, p2));
		}

		return PGS.polygonizeEdges(cuts);
	}

	/**
	 * Randomly subdivides the plane into equal-width strips having varying lengths.
	 *
	 * @param width      width of the subdivision plane
	 * @param height     height of the subdivision plane
	 * @param gridCountX horizontal grid count
	 * @param gridCountY vertical grid count
	 * @param seed       the random seed
	 * @return a GROUP PShape, where each child shape is a face of the subdivision
	 * @since 1.3.0
	 */
	public static PShape hatchSubdivision(final double width, final double height, final int gridCountX, final int gridCountY, final long seed) {
		final HatchTiling ht = new HatchTiling((int) width, (int) height, gridCountX, gridCountY);
		final PShape tiling = ht.getTiling(seed);
		PGS_Conversion.setAllStrokeColor(tiling, Colors.PINK, 4);
		return tiling;
	}

	/**
	 * Divides the plane into randomly “sliced” polygonal regions.
	 * <p>
	 * {@code slices} is the number of random interior <em>cuts</em> (line segments)
	 * to add across the plane (i.e., the number of cuts, <strong>not</strong> the
	 * number of resulting regions/pieces). These {@code slices} cuts are generated
	 * over a w×h rectangle at (0,0); each cut connects a random point on one side
	 * of the rectangle to a random point on another side. If {@code forceOpposite}
	 * is true, each cut always connects opposite sides; otherwise the two sides are
	 * chosen at random (but never the same side). The final number of polygonal
	 * regions depends on how the cuts intersect and partition the rectangle.
	 * </p>
	 * <p>
	 * <strong>In practice:</strong>
	 * <ul>
	 * <li>forceOpposite == <code>true</code> → mostly long, quadrilateral strips
	 * that span the full width or height of the rectangle.</li>
	 * <li>forceOpposite == <code>false</code> → a richer variety of cell shapes
	 * (triangles, trapezoids, L-shapes, etc.) that may not stretch all the way
	 * across.</li>
	 * </ul>
	 * </p>
	 *
	 * @param width         the width of the plane
	 * @param height        the height of the plane
	 * @param slices        the number of random interior cuts to perform
	 * @param forceOpposite if true, each cut connects opposite sides of the
	 *                      rectangle; if false, cuts connect any two distinct sides
	 * @param seed          the random seed for reproducible slice placement
	 * @return a GROUP PShape containing the subdivided polygonal regions
	 * @since 2.1
	 */
	public static PShape sliceDivision(final double width, final double height, final int slices, final boolean forceOpposite, final long seed) {
		final List<PEdge> cuts = new ArrayList<>(slices + 4);
		final double x = 0, y = 0;
		final PVector A = new PVector((float) x, (float) y);
		final PVector B = new PVector((float) (x + width), (float) y);
		final PVector C = new PVector((float) (x + width), (float) (y + height));
		final PVector D = new PVector((float) x, (float) (y + height));

		cuts.add(new PEdge(A, B));
		cuts.add(new PEdge(B, C));
		cuts.add(new PEdge(C, D));
		cuts.add(new PEdge(D, A));

		final SplittableRandom r = new SplittableRandom(seed);
		for (int i = 0; i < slices; i++) {
			final int s1 = r.nextInt(4);
			int s2;
			if (forceOpposite) {
				// always pick the side directly opposite s1
				s2 = (s1 + 2) % 4;
			} else {
				// pick any side except s1
				do {
					s2 = r.nextInt(4);
				} while (s2 == s1);
			}

			final var p1 = PGS.toPVector(pointOnSide(s1, r, x, y, width, height));
			final var p2 = PGS.toPVector(pointOnSide(s2, r, x, y, width, height));
			final PEdge cut = new PEdge(p1, p2);
			cuts.add(cut);
		}

		return PGS.polygonizeEdges(cuts);
	}

	/**
	 * Creates a cellular partition of the plane using arcs formed by circles seeded
	 * along its boundary. Each circle’s radius is chosen large enough to guarantee
	 * it intersects at least two distinct sides of the plane, forming an arc cut.
	 * <p>
	 * <strong>In practice:</strong>
	 * <ul>
	 * <li>You get a “cellular” subdivision where each circle carves out roughly
	 * circular holes or bulges against the rectangle boundary.</li>
	 * <li>Because every radius ≥ the minimum distance to a second side, each circle
	 * always spans at least two sides (forming an arc).</li>
	 * </ul>
	 * </p>
	 * 
	 * @param width        the width of the plane
	 * @param height       the height of the plane
	 * @param arcs         the number of circles to seed along the boundary
	 * @param circlePoints the number of linear segments used to approximate each
	 *                     circle
	 * @param seed         the random seed for reproducible circle placement & radii
	 * @return a GROUP PShape containing the polygonal faces formed by the plane
	 *         plus the seeded circles
	 * @since 2.1
	 */
	public static PShape arcDivision(final double width, final double height, final int arcs, final long seed) {
		final SplittableRandom rnd = new SplittableRandom(seed);
		final double maxDim = Math.max(width, height);
		final double x = 0, y = 0;
		final var e = new Envelope(x, x + width, y, y + height);
		final RingClipper clipper = new RingClipper(e);

		final List<Geometry> polys = new ArrayList<>(arcs);
		polys.add(((Polygon) GEOM_FACTORY.toGeometry(e)).getExteriorRing());

		// 2) Seed 'seeds' circles along random sides
		for (int i = 0; i < arcs; i++) {
			// pick a side 0=top,1=right,2=bottom,3=left
			final int side = rnd.nextInt(4);
			// pick a random point along that side
			final Coordinate center = pointOnSide(side, rnd, x, y, width, height);

			// compute min distance from center to any *other* side
			double minReq = Double.POSITIVE_INFINITY;
			// top edge y=y, bottom y=y+h, left x=x, right x=x+w
			final double cx = center.x, cy = center.y;
			if (side != 0) {
				minReq = Math.min(minReq, Math.abs(cy - y));
			}
			if (side != 2) {
				minReq = Math.min(minReq, Math.abs(cy - (y + height)));
			}
			if (side != 3) {
				minReq = Math.min(minReq, Math.abs(cx - x));
			}
			if (side != 1) {
				minReq = Math.min(minReq, Math.abs(cx - (x + width)));
			}

			final double radius = minReq + rnd.nextDouble() * (maxDim - minReq);

			final var circle = PGS_Construction.createCirclePoly(cx, cy, radius);
			final var clip = clipper.clip(circle.getCoordinates());
			polys.add(GEOM_FACTORY.createLineString(clip));

		}

		final Polygonizer polygonizer = new Polygonizer();
		polygonizer.setCheckRingsValid(false);
		polygonizer.add(UnaryUnionOp.union(polys));
		@SuppressWarnings("unchecked")
		Collection<Polygon> faces = polygonizer.getPolygons();
		return PGS_Conversion.toPShape(faces);
	}

	/**
	 * Divides the plane into organic, marbled regions by recursively splitting it
	 * along curves that follow a simplex-noise direction field.
	 * <p>
	 * Starting from the whole plane, each region is split in two by a curve traced
	 * through the noise field, alternating between roughly horizontal and roughly
	 * vertical splits at each level. A region stops splitting once it reaches the
	 * maximum depth or becomes too small or too thin. The result resembles marbled
	 * paper or a stretched, flowing tessellation of a few hundred cells.
	 * <p>
	 * The defaults are scaled to the plane's dimensions, so the result looks the
	 * same at any size: a noise feature size of 30% of the shorter side, 2 octaves,
	 * a maximum depth of 9 (up to 512 cells), a maximum thinness of 18 and a
	 * minimum cell size of 3% of the shorter side. The cells cover the plane
	 * without overlapping. Cells that would pinch into lobes touching at a single
	 * point are returned as separate cells, so every cell is a valid polygon.
	 *
	 * @param width  the width of the plane
	 * @param height the height of the plane
	 * @param seed   the random seed for the noise field (results are reproducible)
	 * @return a GROUP PShape, where each child shape is one cell of the division
	 * @see #noiseFieldDivision(double, double, double, int, int, double, double,
	 *      long)
	 * @since 2.3
	 */
	public static PShape noiseFieldDivision(double width, double height, long seed) {
		final double minDim = Math.min(width, height);
		return noiseFieldDivision(width, height, 0.3 * minDim, 2, 9, 18, 0.03 * minDim, seed);
	}

	/**
	 * Divides the plane into organic, marbled regions by recursively splitting it
	 * along curves that follow a simplex-noise direction field, with control over
	 * the noise field and the stopping rules.
	 * <p>
	 * Starting from the whole plane, each region is split in two by a curve traced
	 * through the noise field, alternating between roughly horizontal and roughly
	 * vertical splits at each level. A region stops splitting once it reaches
	 * {@code maxDepth}, becomes thinner than {@code maxThinness}, or becomes
	 * smaller than {@code minCellSize}.
	 * <p>
	 * The cells cover the plane without overlapping. Cells that would pinch into
	 * lobes touching at a single point are returned as separate cells, so every
	 * cell is a valid polygon (at the float precision of PShape vertices).
	 *
	 * @param width       the width of the plane
	 * @param height      the height of the plane
	 * @param featureSize the approximate distance over which the noise field
	 *                    changes direction. Smaller values give tighter swirls;
	 *                    larger values give broad, sweeping flows. Must be
	 *                    positive. 30% of the plane's shorter side is a good
	 *                    starting point.
	 * @param octaves     the number of noise octaves to combine (at least 1). More
	 *                    octaves add finer wobble to the split curves.
	 * @param maxDepth    the maximum recursion depth. The division has at most
	 *                    2<sup>maxDepth</sup> cells; around 9 to 12 is typical.
	 * @param maxThinness the thinness, as {@code perimeter / sqrt(area)}, above
	 *                    which a cell is not split further. A square is 4 and a
	 *                    circle about 3.5; values below 4 prevent almost all
	 *                    splits. Low values (e.g. 8) leave large unsplit regions
	 *                    beside dense ones; high values (e.g. 40) split elongated
	 *                    cells further, giving a more uniform texture.
	 * @param minCellSize the minimum cell size: a cell whose bounding box is
	 *                    narrower than this, or whose area is below
	 *                    {@code 2 * minCellSize²}, is not split further. Use 0 to
	 *                    rely on the other limits only.
	 * @param seed        the random seed for the noise field (results are
	 *                    reproducible)
	 * @return a GROUP PShape, where each child shape is one cell of the division
	 * @see #noiseFieldDivision(double, double, long)
	 * @since 2.3
	 */
	public static PShape noiseFieldDivision(double width, double height, double featureSize, int octaves, int maxDepth, double maxThinness, double minCellSize,
			long seed) {
		if (featureSize <= 0) {
			throw new IllegalArgumentException("featureSize must be positive");
		}
		if (octaves < 1) {
			throw new IllegalArgumentException("octaves must be at least 1");
		}
		final SimplexParams sp = new SimplexParams(featureSize, featureSize, octaves);
		/*
		 * The trace step is relative to the longest side, so a split curve (traced in
		 * at most 1000 steps) can always cross the plane.
		 */
		final double curveStep = 0.002 * Math.max(width, height);
		final double minSide = Math.max(0, minCellSize);
		final PartitionParams pp = new PartitionParams(Math.max(0, maxDepth), 2 * minSide * minSide, maxThinness, curveStep, minSide);
		final NoisePlanePartition npp = new NoisePlanePartition(width, height, seed, sp, pp);

		final List<Geometry> cells = new ArrayList<>();
		for (Polygon cell : npp.partitionParallel()) {
			/*
			 * Validate at float precision (as stored by PShape): nearly parallel split
			 * curves can come closer than float precision, so a cell that is valid in
			 * double precision may self-intersect once converted.
			 */
			roundToFloat(cell);
			if (cell.isValid()) {
				cells.add(cell);
			} else {
				// a split curve can pass through a narrow neck, pinching a cell into
				// lobes that touch at a point; split such cells into valid lobes
				for (Object part : PolygonExtracter.getPolygons(GeometryFixer.fix(cell))) {
					final Polygon p = (Polygon) part;
					roundToFloat(p);
					if (!p.isEmpty() && p.isValid()) {
						cells.add(p);
					}
				}
			}
		}

		PShape division = toPShape(cells);
		division = PGS_Conversion.setAllFillColor(division, Colors.WHITE);
		division = PGS_Conversion.setAllStrokeColor(division, Colors.PINK, 2);
		return division;
	}

	/**
	 * Rounds a geometry's coordinates, in place, to float precision (the precision
	 * of PShape vertices).
	 */
	private static void roundToFloat(Geometry g) {
		g.apply(new org.locationtech.jts.geom.CoordinateSequenceFilter() {
			@Override
			public void filter(org.locationtech.jts.geom.CoordinateSequence seq, int i) {
				seq.setOrdinate(i, 0, (float) seq.getX(i));
				seq.setOrdinate(i, 1, (float) seq.getY(i));
			}

			@Override
			public boolean isDone() {
				return false;
			}

			@Override
			public boolean isGeometryChanged() {
				return true;
			}
		});
	}

	/**
	 * Divides the plane into polygonal regions using a "substrate" crack growth
	 * algorithm (inspired by Jared Tarbell's <i>Substrate</i>).
	 * <p>
	 * Cracks are grown sequentially: a handful of seed cracks begin at random
	 * locations with random directions, then every subsequent crack begins at a
	 * random point on a randomly chosen existing crack and travels
	 * (near-)perpendicularly to it until it collides with another crack or the
	 * plane boundary. The result resembles cracked pavement or urban street grids.
	 * <p>
	 * {@code minCrackSpacing} limits how finely the plane is subdivided. A
	 * candidate crack is rejected if it would start within this distance of either
	 * end of its parent crack or of an existing junction, if it would run alongside
	 * another crack closer than this distance, or if it would be shorter than this
	 * distance.
	 *
	 * @param width           the width of the plane
	 * @param height          the height of the plane
	 * @param cracks          the number of cracks to grow; the number of resulting
	 *                        faces is of a similar magnitude
	 * @param minCrackSpacing minimum spacing between cracks and junctions, in the
	 *                        same units as {@code width} and {@code height}; larger
	 *                        values give coarser, more evenly sized faces (and may
	 *                        yield fewer cracks than requested). 0 disables the
	 *                        spacing constraint. Must be non-negative.
	 * @param seed            the random seed for reproducible crack placement
	 * @return a GROUP PShape, where each child shape is a face bounded by the
	 *         cracks
	 * @see #substrateDivision(double, double, int, int, double, double, long)
	 * @since 2.3
	 */
	public static PShape substrateDivision(final double width, final double height, final int cracks, double minCrackSpacing, final long seed) {
		return substrateDivision(width, height, 3, cracks, Math.toRadians(2), minCrackSpacing, seed);
	}

	/**
	 * Divides the plane into polygonal regions using a "substrate" crack growth
	 * algorithm (inspired by Jared Tarbell's <i>Substrate</i>), with parameterised
	 * seed crack count and spawn angle deviation.
	 * <p>
	 * Cracks are grown sequentially: {@code initialCracks} seed cracks begin at
	 * random locations with random directions, then every subsequent crack begins
	 * at a random point on a randomly chosen existing crack (weighted by crack
	 * length) and travels perpendicularly to it — deviated by up to
	 * {@code angleVariance} radians — until it collides with another crack or the
	 * plane boundary.
	 * <p>
	 * An {@code angleVariance} of 0 produces strictly perpendicular cracks; since
	 * seed cracks have random directions, the pattern comprises
	 * {@code initialCracks} interlocking rectangular grids at random orientations.
	 * Larger values (0.1+) produce progressively more chaotic, shard-like faces.
	 *
	 * @param width           the width of the plane
	 * @param height          the height of the plane
	 * @param initialCracks   number of seed cracks grown from random interior
	 *                        points at random angles (at least 1)
	 * @param cracks          the number of cracks to grow; the number of resulting
	 *                        faces is of a similar magnitude
	 * @param angleVariance   maximum absolute deviation, in radians, from a perfect
	 *                        right angle when a crack spawns from its parent
	 * @param minCrackSpacing minimum spacing between cracks and junctions, in the
	 *                        same units as {@code width} and {@code height}; 0
	 *                        disables the spacing constraint. Must be non-negative.
	 *                        See
	 *                        {@link #substrateDivision(double, double, int, double, long)}
	 *                        for details.
	 * @param seed            the random seed for reproducible crack placement
	 * @return a GROUP PShape, where each child shape is a face bounded by the
	 *         cracks
	 * @since 2.3
	 */
	public static PShape substrateDivision(final double width, final double height, final int initialCracks, final int cracks, final double angleVariance,
			final double minCrackSpacing, final long seed) {
		final List<PEdge> edges = new SubstrateCracks(width, height, initialCracks, angleVariance, minCrackSpacing, seed).getCracks(cracks);

		final PVector A = new PVector(0, 0);
		final PVector B = new PVector((float) width, 0);
		final PVector C = new PVector((float) width, (float) height);
		final PVector D = new PVector(0, (float) height);
		edges.add(new PEdge(A, B));
		edges.add(new PEdge(B, C));
		edges.add(new PEdge(C, D));
		edges.add(new PEdge(D, A));

		PShape division = PGS.polygonizeEdges(edges);
		division = PGS_Conversion.setAllFillColor(division, Colors.WHITE);
		division = PGS_Conversion.setAllStrokeColor(division, Colors.PINK, 2);
		return division;
	}

	/**
	 * Generates a classic <i>Gilbert tessellation</i> (also known as a random crack
	 * network).
	 * <p>
	 * Cracks nucleate at random seed points, each with a random orientation, and
	 * propagate simultaneously in two opposite directions at equal speed; a crack
	 * stops growing (in a given direction) when it collides with a
	 * previously-formed crack or the plane boundary. The resulting faces model
	 * naturally-occurring processes such as mudcrack formation and needle-shaped
	 * crystal growth.
	 *
	 * @param width  the width of the plane
	 * @param height the height of the plane
	 * @param cracks the number of crack seed points; sets pattern density (more
	 *               cracks, smaller faces)
	 * @param seed   the random seed for reproducible crack placement
	 * @return a GROUP PShape, where each child shape is a face bounded by the
	 *         cracks
	 * @see #gilbertTessellation(double, double, int, int, double, double, long)
	 *      parameterised gilbertTessellation()
	 * @since 2.3
	 */
	public static PShape gilbertTessellation(final double width, final double height, final int cracks, final long seed) {
		return gilbertTessellation(width, height, cracks, 2, 0, 0, seed);
	}

	/**
	 * Generates a generalised <i>Gilbert tessellation</i>, parameterised by crack
	 * arm count, growth speed variation and crack curvature.
	 * <p>
	 * Cracks nucleate at random seed points and propagate simultaneously outwards
	 * as {@code arms} rays fanned evenly around each seed; a ray stops growing when
	 * it collides with a previously-formed crack or the plane boundary. Since
	 * cracks grow concurrently, the outcome of each collision depends on growth
	 * timing (and hence on relative crack velocities).
	 *
	 * @param width             the width of the plane
	 * @param height            the height of the plane
	 * @param cracks            the number of crack seed points; sets pattern
	 *                          density (more cracks, smaller faces)
	 * @param arms              number of rays grown from each seed, fanned evenly
	 *                          around it (at least 1). 2 is the classic model (long
	 *                          cracks, T-junctions); 3 gives rounder, paving-like
	 *                          cells; 4+ gives star junctions with wedge-shaped
	 *                          faces. 1 leaves cracks dangling, so few faces form
	 * @param velocityVariation crack growth speed variation, in [0, 1); speeds are
	 *                          sampled from <code>[1-v, 1+v]</code>. Higher values
	 *                          mix large panels with thin slivers. 0 is the classic
	 *                          equal-speed model
	 * @param curviness         maximum crack turn rate (1 = one full turn over
	 *                          <code>max(width, height)</code>); each seed samples
	 *                          from <code>[-curviness, curviness]</code>. 0 gives
	 *                          straight fractures, ~1 rounded organic cells, 2+ a
	 *                          tightly curled, marbled texture
	 * @param seed              the random seed for reproducible crack placement
	 * @return a GROUP PShape, where each child shape is a face bounded by the
	 *         cracks
	 * @since 2.3
	 */
	public static PShape gilbertTessellation(final double width, final double height, final int cracks, final int arms, final double velocityVariation,
			final double curviness, final long seed) {
		final GilbertTessellation gt = new GilbertTessellation(width, height, cracks, arms, null, velocityVariation, curviness, 0.5, seed);
		return PGS_Conversion.toPShape(gt.computePolygons());
	}

	/**
	 * Generates a Doyle spiral. A Doyle spiral fills the plane with closely packed
	 * circles, where the radius of each circle in a packing is proportional to the
	 * distance of its centre from a central point. Each circle is tangent to six
	 * others that surround it by a ring of tangent circles
	 *
	 * @param centerX   x coordinate of the center of the spiral
	 * @param centerY   y coordinate of the center of the spiral
	 * @param p         at least 2
	 * @param q         at least p + 1
	 * @param maxRadius the maximum radius of the packing arrangement (the maximum
	 *                  distance a circle centroid can be from the center of the
	 *                  arrangement)
	 * @return A list of PVectors, each representing one circle in the spiral: (.x,
	 *         .y) represent the center point and .z represents radius.
	 */
	public static List<PVector> doyleSpiral(final double centerX, final double centerY, final int p, final int q, final double maxRadius) {
		final DoyleSpiral doyleSpiral = new DoyleSpiral(p, q, maxRadius);
		doyleSpiral.getCircles().forEach(c -> c.add((float) centerX, (float) centerY));
		return new ArrayList<>(doyleSpiral.getCircles());
	}

	/**
	 * Generates a hexagonal tiling of the plane.
	 * <p>
	 * Each hexagon is constructed independently, so the tiling is not a noded mesh:
	 * corners shared by neighbouring hexagons are separate vertices, whose
	 * coordinates may differ by float rounding error. Merge vertices with a small
	 * tolerance if a connected mesh is needed. Hexagons are placed from the origin
	 * until their position exceeds {@code width}/{@code height}, so the tiling
	 * covers the plane and generally extends past its right and bottom edges (it is
	 * not clipped).
	 *
	 * @param width      width of the tiling plane
	 * @param height     height of the tiling plane
	 * @param sideLength side length of each hexagon
	 * @param flat       determines the orientation of the hexagons -- whether the
	 *                   top is flat, or pointy
	 * @return a GROUP PShape, where each child shape is a hexagon of the tiling
	 */
	public static PShape hexTiling(final double width, final double height, final double sideLength, final boolean flat) {
		final double span = sideLength * ROOT3;
		final PShape tiling = new PShape(PConstants.GROUP);
		double x = 0;
		double y = 0;

		int row = 0;
		while (y < height) {
			int column = 0;

			if (row % 2 == 0 || flat) {
				x = 0;
			} else {
				x = span / 2;
			}

			while (x < width) {
				if (flat) {
					y = span * row;
					if (column % 2 != 0) {
						y += span / 2;
					}
				}
				tiling.addChild(hexagon(x, y, sideLength, flat));
				x += flat ? sideLength * 1.5 : span;
				column++;
			}
			y += flat ? span / 2 : sideLength * 1.5;
			row++;
		}

		return tiling;
	}

	/**
	 * Generates an "islamic-style" (Girih) tiling of the plane.
	 *
	 * @param width  width of the tiling plane
	 * @param height height of the tiling plane
	 * @param w
	 * @param h
	 * @return a GROUP PShape, where each child shape is a tile of the tiling
	 */
	public static PShape islamicTiling(final double width, final double height, final double w, final double h) {
		// adapted from https://openprocessing.org/sketch/320133
		final double[] vector = { -w, 0, w, -h, w, 0, -w, h };
		var s = PGS.prepareLinesPShape(null, null, null);
		for (int x = 0; x < width; x += w * 2) {
			for (int y = 0; y < height; y += h * 2) {
				for (int i = 0; i <= vector.length; i++) {
					s.vertex((float) (vector[i % vector.length] + x + w), (float) (vector[(i + 6) % vector.length] + y + h));
					s.vertex((float) (vector[(i + 1) % vector.length] + x + w), (float) (vector[(i + 1 + 6) % vector.length] + y + h));
				}
			}
		}
		s.endShape();
		return PGS_Processing.polygonize(s);
	}

	/**
	 * Generates a Penrose Tiling (consisting of rhombi).
	 *
	 * @param centerX x coordinate of the center/origin of the tiling
	 * @param centerY y coordinate of the center/origin of the tiling
	 * @param radius  maximum radius of the tiling (measured from the center)
	 * @param steps   number of tiling subdivisions
	 * @return a GROUP PShape, where each child shape is a face of the tiling
	 */
	public static PShape penroseTiling(final double centerX, final double centerY, final double radius, final int steps) {
		final PenroseTiling pr = new PenroseTiling(centerX, centerY, radius, steps);
		return PGS.polygonizeNodedEdges(pr.getEdges());
	}

	/**
	 * Generates a non-periodic tiling, comprising squares and equilateral
	 * triangles.
	 *
	 * @param width    width of the tiling plane
	 * @param height   height of the tiling plane
	 * @param tileSize diameter of each tile
	 * @return a GROUP PShape, where each child shape is a tile of the tiling
	 * @since 1.3.0
	 */
	public static PShape squareTriangleTiling(final double width, final double height, final double tileSize) {
		return squareTriangleTiling(width, height, tileSize, System.nanoTime());
	}

	/**
	 * Generates a non-periodic tiling, comprising squares and equilateral
	 * triangles, having a given seed.
	 *
	 * @param width    width of the tiling plane
	 * @param height   height of the tiling plane
	 * @param tileSize diameter of each tile
	 * @param seed     the random seed
	 * @return a GROUP PShape, where each child shape is a tile of the tiling
	 * @since 1.3.0
	 */
	public static PShape squareTriangleTiling(final double width, final double height, final double tileSize, final long seed) {
		final SquareTriangleTiling stt = new SquareTriangleTiling(width, height, tileSize);
		return stt.getTiling(seed);
	}

	/**
	 * Builds a tiling of interlocking cells that form an auxetic structure.
	 *
	 * <p>
	 * An <i>auxetic structure</i> tends to widen when stretched (it can show a
	 * negative <i>Poisson’s ratio</i>). This method builds a fabric/weave-like
	 * layout of horizontal and vertical segments then runs a Voronoi-like
	 * construction on those line segments. The resulting cell boundaries are made
	 * of straight and gently curved pieces, producing an interlocking tiling (which
	 * would have auxetic properties if physical).
	 * </p>
	 *
	 * <h3>The A–B–C parameters</h3>
	 * <p>
	 * The A-B-C parameters affect the underlying segment generation. Each row
	 * follows A cells with the horizontal (weft) thread on top, then B cells with
	 * the vertical (warp) thread on top. Each next row is shifted right by C cells
	 * (wraps around modulo P).
	 * </p>
	 * <h3>What features appear, and when</h3>
	 * <p>
	 * The Voronoi construction produces a small set of recurring unit-cell types.
	 * Below is a short, non-technical guide to what those features look like and
	 * the simple conditions that cause them to appear (using C' = C mod (A+B)):
	 * </p>
	 *
	 * <ul>
	 * <li><b>Quad</b> - four-armed vertex (a small “X-like” quad). Appears when the
	 * row-shift aligns with a run boundary: typically when {@code A == C'} or
	 * {@code B == C'}.</li>
	 *
	 * <li><b>Tri-adjacent</b> - the most common cell: two curved (parabolic) arcs
	 * meeting at a vertex plus a short straight edge. This cell shows up in nearly
	 * every weave except when the shift exactly matches a run length: it is absent
	 * if {@code A == C'} or {@code B == C'}.</li>
	 *
	 * <li><b>Tri-across</b> - a rarer symmetric three-armed cell formed by two
	 * mirrored parabolas and a straight ray across the vertex. It typically
	 * requires both runs to be at least length 2 and the shift to fall inside the
	 * interior of the repeat: occurs when {@code A > 1}, {@code B > 1}, and
	 * {@code 1 < C' < A + B - 2}.</li>
	 *
	 * <li><b>Straight</b> - long straight edges (horizontal or vertical) with a
	 * relatively small offset. These happen when the shift produces a significant
	 * mismatch with a run length, e.g. when {@code |C' - A| > 1} (horizontal
	 * straight) or {@code |C' - B| > 1} (vertical straight). Note that straight
	 * elements by themselves are not auxetic; changing how many straight elements
	 * occur can change the mechanical character of the cell but does not trivially
	 * predict Poisson’s ratio.</li>
	 * </ul>
	 *
	 * @param width    domain width
	 * @param height   domain height
	 * @param cellSize size of a grid cell (world units), must be &gt; 0
	 * @param A        number of consecutive cells where the horizontal
	 *                 (<i>weft</i>) thread is on top (A &gt;= 1)
	 * @param B        number of consecutive cells where the vertical (<i>warp</i>)
	 *                 thread is on top (B &gt;= 1)
	 * @param C        per-row horizontal shift (in cells), applied modulo
	 *                 {@code A + B}
	 * @return a {@link PShape} containing the Voronoi-derived cell boundaries (a
	 *         weave-based auxetic lattice)
	 * @since 2.2
	 * @see PGS_SegmentSet#weaveSegments(double, double, double, int, int, int)
	 *      weaveSegments()
	 * @throws IllegalArgumentException if {@code cellSize <= 0} or {@code A <= 0}
	 *                                  or {@code B <= 0}
	 */
	public static PShape auxeticTiling(final double width, final double height, final double cellSize, final int A, final int B, final int C) {
		var segs = PGS_SegmentSet.weaveSegments(width, height, cellSize, A, B, C);
		var shape = PGS_SegmentSet.toPShape(segs);
		return PGS_Voronoi.compoundVoronoi(shape);
	}

	/**
	 * Generates a geometric arrangement composed of annular-sector bricks arranged
	 * in concentric circular rings. Rings progressively expand from the inside out
	 * based on the growth rates provided. Brick sizes (arc length) adapt radially
	 * according to growth factors.
	 *
	 * @param nRings      Number of annular rings to generate.
	 * @param cx          The x-coordinate of the center of the generated pattern.
	 * @param cy          The y-coordinate of the center of the generated pattern.
	 * @param innerRadius The radius of the innermost ring in pixels.
	 * @param ringGrowth  The growth factor of each successive ring radius; values
	 *                    greater than 1.0 cause rings to expand radially outward.
	 * @param segGrowth   The growth factor controlling segment (brick) arc length
	 *                    adjustment along each ring; values greater than 1.0
	 *                    increase brick length progressively outward.
	 * @return A single flattened {@code PShape} consisting of annular-sector bricks
	 *         forming concentric rings around the specified center point
	 *         ({@code cx}, {@code cy}).
	 * @since 2.1
	 */
	public static PShape annularBricks(final int nRings, final double cx, final double cy, final double innerRadius, double ringGrowth, double segGrowth) {
		segGrowth = Math.max(segGrowth, 1e-6);
		ringGrowth = Math.max(ringGrowth, 1e-6);
		final List<PShape> bricks = new ArrayList<>();
		final double GOLDEN_ANGLE = 2.0 * Math.PI * 0.38196601125;
		double segSize = innerRadius;
		final double maxDev = 0.25; // max chord sagitta in pixels

		for (int i = 0; i < nRings; i++) {
			// ring geometry in double
			final double r = innerRadius * Math.pow(ringGrowth, i);
			final double dr = (r * (ringGrowth - 1.0)) * 0.90;
			final double perim = 2.0 * Math.PI * r;
			final int count = (int) Math.max(1.0, Math.floor(perim / segSize));
			final double dang = 2.0 * Math.PI / count;
			final double gapAng = (dr / 6.0) / perim * 2.0 * Math.PI;
			final double offset = (i * GOLDEN_ANGLE) % (2.0 * Math.PI);

			// tile this ring
			for (int k = 0; k < count; k++) {
				final double a0 = offset + k * dang + 0.5 * gapAng;
				final double a1 = offset + (k + 1) * dang - 0.5 * gapAng;

				final List<PVector> outer = PGS_Construction.arcPoints(cx, cy, r + dr, a0, a1, maxDev);

				// generate inner in the same direction and reverse it
				final List<PVector> inner = PGS_Construction.arcPoints(cx, cy, r, a0, a1, maxDev);
				Collections.reverse(inner);

				outer.addAll(inner);
				outer.add(outer.get(0)); // close the loop

				final PShape brick = PGS_Conversion.fromPVector(outer);
				brick.setStroke(false);
				bricks.add(brick);
			}

			segSize *= segGrowth;
			segSize = Math.max(segSize, 1);
		}

		return PGS_Conversion.flatten(bricks);
	}

	/**
	 * Produces a random domino tiling of the <b>Aztec diamond</b> of the given
	 * {@code order}.
	 *
	 * <p>
	 * The generated arrangement is positioned so that {@code (originX, originY)} is
	 * the <b>center</b> of the Aztec diamond. The tiling is generated on a unit
	 * grid and scaled by {@code cellSize}.
	 * </p>
	 *
	 * <p>
	 * Each child shape is one domino. The child {@link PShape#getName() name}
	 * encodes an integer “class” identifying one of four standard domino types
	 * (horizontal/vertical orientation and checkerboard parity).
	 * </p>
	 *
	 * @param originX  x-coordinate of the <b>center</b> of the generated tiling.
	 * @param originY  y-coordinate of the <b>center</b> of the generated tiling.
	 * @param order    Aztec diamond order {@code n}; must be {@code >= 1}.
	 * @param cellSize width/height of underlying grid cells; must be {@code > 0}.
	 * @param seed     seed used to initialise the RNG for reproducible tilings.
	 * @return a flattened {@link PShape} whose child faces are axis-aligned domino
	 *         rectangles tiling the Aztec diamond; each child’s {@code name}
	 *         encodes one of four domino classes.
	 * @since 2.2
	 */
	public static PShape aztecDiamond(double originX, double originY, int order, double cellSize, long seed) {
		AztecDiamond a = new AztecDiamond(order, GEOM_FACTORY, new Random(seed));
		var polys = a.toMultiPolygon(cellSize, originX, originY);
		var out = PGS.extractPolygons(polys).stream().map(poly -> {
			var s = toPShape(poly);
			int id = (int) poly.getUserData();
			s.setName(String.valueOf(id));
			return s;
		}).toList();
		return PGS_Conversion.flatten(out);
	}

	/**
	 * Generates a softened (curved) version of a tiling using the <i>SoftCells</i>
	 * edge-bending algorithm.
	 *
	 * <p>
	 * The input mesh straight edges are softened into smooth, Bezier-like curves
	 * according to the supplied parameters. The resulting shape preserves the mesh
	 * topology (combinatorial adjacency) while altering the geometry to produce the
	 * characteristic "soft cell" appearance.
	 * </p>
	 *
	 * <p>
	 * The implementation samples random directions once per vertex (not per edge)
	 * when a stochastic tangent mode is selected. The {@code seed} only influences
	 * the following TangentMode values:
	 * </p>
	 * <ul>
	 * <li>{@code RANDOM} - a random unit direction (one angle) is chosen once per
	 * vertex;</li>
	 * <li>{@code RANDOM_DIAGONAL} - one of the two diagonal directions (diag1 or
	 * diag2) is chosen once per vertex;</li>
	 * <li>{@code RANDOM_60DEG} - one of three 60° directions is selected once per
	 * vertex.</li>
	 * </ul>
	 * 
	 * @param mesh  the input PShape representing the base tiling to be softened;
	 *              must not be null. The input is not modified — a new PShape is
	 *              returned.
	 * @param ratio a floating-point control for the amount of softening/edge
	 *              bending. Typical usage treats this as a normalised factor
	 *              (commonly in the [0,1] range) where smaller values produce
	 *              subtler curvature and larger values produce stronger softening
	 *              (values much larger than may lead to face self-intersection).
	 * @param mode  the TangentMode that selects how half-tangents / edge directions
	 *              are chosen and aligned during the edge-bending process; see
	 *              <code>TangentMode</code> for available modes and behaviour.
	 * @param seed  random seed used to initialise the RNG. The seed only affects
	 *              the stochastic tangent modes listed above; using the same seed
	 *              with the same input mesh and parameters yields deterministic,
	 *              repeatable output.
	 * @return a new PShape containing the softened tessellation (curved/soft cells)
	 *         corresponding to the input mesh and parameters.
	 * @since 2.2
	 */
	public static PShape softCells(PShape mesh, double ratio, TangentMode mode, long seed) {
		SoftCells sc = new SoftCells(seed);
		mesh = PGS_Optimisation.hilbertSortFaces(mesh);
		var cells = sc.generate(mesh, mode, (float) ratio);
		cells = PGS_Conversion.setAllStrokeColor(cells, Colors.PINK, 2);
		return cells;
	}

	/**
	 * Generates a hexagon shape.
	 *
	 * @param x          x-position of hexagon envelope's top left corner
	 * @param y          y-position of hexagon envelope's top left corner
	 * @param sideLength hexagon side length
	 * @param flat       the orientation of the hexagon (whether the top is flat, or
	 *                   pointy)
	 * @return a PATH PShape
	 */
	private static PShape hexagon(final double x, final double y, final double sideLength, final boolean flat) {
		final double span = sideLength * ROOT3;
		final PShape hexagon = new PShape(PShape.PATH);
		hexagon.setStroke(true);
		hexagon.setStroke(Colors.PINK);
		hexagon.setStrokeWeight(2);
		hexagon.setFill(true);
		hexagon.setFill(Colors.WHITE);

		hexagon.beginShape();
		if (flat) {
			hexagon.vertex((float) (x + 0.5 * sideLength), (float) (y + span));
			hexagon.vertex((float) (x + 1.5 * sideLength), (float) (y + span));
			hexagon.vertex((float) (x + 2.0 * sideLength), (float) (y + span / 2.0));
			hexagon.vertex((float) (x + 1.5 * sideLength), (float) y);
			hexagon.vertex((float) (x + 0.5 * sideLength), (float) y);
			hexagon.vertex((float) x, (float) (y + span / 2.0));
		} else {
			hexagon.vertex((float) (x + 0.5 * span), (float) (y + 2.0 * sideLength));
			hexagon.vertex((float) (x + span), (float) (y + 1.5 * sideLength));
			hexagon.vertex((float) (x + span), (float) (y + 0.5 * sideLength));
			hexagon.vertex((float) (x + 0.5 * span), (float) y);
			hexagon.vertex((float) x, (float) (y + 0.5 * sideLength));
			hexagon.vertex((float) x, (float) (y + 1.5 * sideLength));
		}
		hexagon.endShape(PConstants.CLOSE);

		return hexagon;
	}

	private static void divideRect(final PVector p1, final PVector p2, final PVector p3, final PVector p4, int n, final PShape parent,
			final SplittableRandom r) {
		n--;
		if (n == 0) {
			final PShape division = new PShape(PShape.PATH);
			division.setStrokeJoin(PConstants.MITER);
			division.beginShape();
			division.vertex(p1.x, p1.y);
			division.vertex(p2.x, p2.y);
			division.vertex(p3.x, p3.y);
			division.vertex(p4.x, p4.y);
			division.endShape(PConstants.CLOSE);
			parent.addChild(division);
		} else if (n > 0) {
			final float w = PVector.dist(p1, p2) + PVector.dist(p3, p4);
			final float h = PVector.dist(p1, p4) + PVector.dist(p2, p3);
			final int t = 3;
			final float r1 = (1f / t) * r.nextInt(1, t);
			final float r2 = (1f / t) * r.nextInt(1, t);
			if (w < h) {
				final PVector v1 = PVector.lerp(p1, p4, r1);
				final PVector v2 = PVector.lerp(p2, p3, r2);
				divideRect(p1, p2, v2, v1, n, parent, r);
				divideRect(v1, v2, p3, p4, n, parent, r);
			} else {
				final PVector v1 = PVector.lerp(p1, p2, r1);
				final PVector v2 = PVector.lerp(p3, p4, r2);
				divideRect(p1, v1, v2, p4, n, parent, r);
				divideRect(v1, p2, p3, v2, n, parent, r);
			}
		}
	}

	/**
	 * Returns a random point on one of the four sides of the rectangle. side =
	 * 0→top, 1→right, 2→bottom, 3→left.
	 */
	private static Coordinate pointOnSide(final int side, final SplittableRandom r, final double x, final double y, final double w, final double h) {
		double px, py;
		switch (side) {
			case 0 : // top
				px = x + r.nextDouble() * w;
				py = y;
				break;
			case 1 : // right
				px = x + w;
				py = y + r.nextDouble() * h;
				break;
			case 2 : // bottom
				px = x + r.nextDouble() * w;
				py = y + h;
				break;
			default : // left
				px = x;
				py = y + r.nextDouble() * h;
				break;
		}
		return new Coordinate(px, py);
	}

}
