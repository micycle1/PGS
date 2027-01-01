package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;

import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.geom.util.GeometryFixer;
import org.locationtech.jts.geom.util.LinearComponentExtracter;
import org.locationtech.jts.operation.union.UnaryUnionOp;
import org.locationtech.jts.triangulate.polygon.PolygonTriangulator;

import micycle.pgs.PGS_Conversion;
import net.jafama.FastMath;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * Shape morphing using discrete quadratic optimal transport.
 * <p>
 * Shapes are interpreted as uniform probability distributions over their
 * interiors. An equal number of evenly spaced (blue noise) samples is drawn from
 * each domain, and an optimal one-to-one assignment is computed using
 * squared Euclidean transport cost.
 * <p>
 * Intermediate shapes are reconstructed using displacement interpolation,
 * adaptive Gaussian kernel density estimation and Marching Squares.
 * <p>
 * Supports polygonal domains with holes and multiple disconnected components.
 * No correspondence between input vertices or boundary components is required.
 * <p>
 * Construction is relatively expensive, but the resulting transport map can be
 * reused for arbitrary interpolation parameters.
 */
public final class OptimalTransportMorph {

	private static final double TWO_PI = 2 * Math.PI;
	private static final double GOLDEN_RATIO = (1 + Math.sqrt(5)) / 2;

	/**
	 * Gaussian kernel truncation radius, in standard deviations.
	 */
	private static final double CUTOFF = 3.5;

	/**
	 * Default Gaussian standard deviation, relative to interparticle spacing. Blue
	 * noise samples are even enough to need far less smoothing than random ones.
	 */
	private static final double DEFAULT_SMOOTHING = 0.8;

	/**
	 * Number of neighbours used to estimate local particle spacing.
	 */
	private static final int NEIGHBOURS = 8;

	/**
	 * Lloyd relaxation: dense samples per site, and number of iterations.
	 */
	private static final int LLOYD_DENSITY = 32;
	private static final int LLOYD_ITERATIONS = 30;

	/**
	 * Smallest amounts that potentials change by in each round of the auction,
	 * relative to the spread of costs between nearby particles.
	 */
	private static final double[] AUCTION_INCREMENTS = { 0.3, 0.03, 0.003 };

	private final int n;

	/*
	 * Source particles and corresponding displacement vectors.
	 *
	 * Particle position at time t:
	 *
	 * x(t) = x[i] + t * dx[i] y(t) = y[i] + t * dy[i]
	 *
	 * These (and all reconstruction) are in the local frame, which is mapped to
	 * world coordinates by the frame transform. The two are identical unless the
	 * morph is rotation-aligned.
	 */
	private final double[] x;
	private final double[] y;

	private final double[] dx;
	private final double[] dy;

	/**
	 * Optimal potential of the target particle matched to each source particle.
	 */
	private final double[] potential;

	/**
	 * Squared particle spacing at t=0.5, in excess of the value found by linearly
	 * interpolating the source and target spacing.
	 */
	private final double[] excess;
	private final double maxExcess;

	private final Geometry source;
	private final Geometry target;

	private final double sourceArea;
	private final double targetArea;

	private final double sourceSpacing;
	private final double targetSpacing;

	private final double minX;
	private final double minY;
	private final double maxX;
	private final double maxY;

	private final double transportCost;

	private final Frame frame;

	/**
	 * Most recently used endpoint residuals (these are the same for every t).
	 */
	private volatile Residuals residuals;

	private OptimalTransportMap map;

	/**
	 * Constructs an optimal transport morph using 768 particles.
	 */
	public OptimalTransportMorph(PShape source, PShape target) {
		this(source, target, 768);
	}

	/**
	 * Constructs an optimal transport morph.
	 *
	 * @param source    source polygonal shape
	 * @param target    destination polygonal shape
	 * @param particles number of equal-mass transport particles. Values between 256
	 *                  and 1500 are recommended initially.
	 */
	public OptimalTransportMorph(PShape source, PShape target, int particles) {

		this(source, target, particles, false);
	}

	/**
	 * Constructs an optimal transport morph, optionally factoring out rotation.
	 *
	 * @param source    source polygonal shape
	 * @param target    destination polygonal shape
	 * @param particles number of equal-mass transport particles
	 * @param align     if true, the best-fitting translation, rotation and scale
	 *                  between the shapes is animated separately, and only the
	 *                  remaining difference is transported. Shapes then turn into
	 *                  place, rather than collapsing and expanding.
	 */
	public OptimalTransportMorph(PShape source, PShape target, int particles, boolean align) {

		this(PGS_Conversion.fromPShape(source), PGS_Conversion.fromPShape(target), particles, align);
	}

	/**
	 * Constructs an optimal transport morph directly from JTS geometries.
	 */
	public OptimalTransportMorph(Geometry source, Geometry target, int particles) {

		this(source, target, particles, false);
	}

	/**
	 * Constructs an optimal transport morph directly from JTS geometries,
	 * optionally factoring out rotation.
	 *
	 * @see #OptimalTransportMorph(PShape, PShape, int, boolean)
	 */
	public OptimalTransportMorph(Geometry source, Geometry target, int particles, boolean align) {

		if (particles < 1) {
			throw new IllegalArgumentException("particles must be positive");
		}

		this.n = particles;

		Geometry a = polygonalDomain(source);
		Geometry b = polygonalDomain(target);

		sourceArea = a.getArea();
		targetArea = b.getArea();

		if (align) {
			frame = Frame.align(a, b);
			a = frame.sourceToLocal().transform(a);
			b = frame.targetToLocal().transform(b);
		} else {
			frame = null;
		}

		this.source = a;
		this.target = b;

		sourceSpacing = Math.sqrt(a.getArea() / n);
		targetSpacing = Math.sqrt(b.getArea() / n);

		var ea = a.getEnvelopeInternal();
		var eb = b.getEnvelopeInternal();

		minX = Math.min(ea.getMinX(), eb.getMinX());
		minY = Math.min(ea.getMinY(), eb.getMinY());

		maxX = Math.max(ea.getMaxX(), eb.getMaxX());
		maxY = Math.max(ea.getMaxY(), eb.getMaxY());

		Samples sourceSamples = sample(a, n);
		Samples targetSamples = sample(b, n);

		x = sourceSamples.x;
		y = sourceSamples.y;

		dx = new double[n];
		dy = new double[n];

		potential = new double[n];

		Assignment solution = solve(sourceSamples, targetSamples);
		int[] assignment = solution.target;

		double cost = 0;

		for (int i = 0; i < n; i++) {
			int j = assignment[i];

			dx[i] = targetSamples.x[j] - x[i];
			dy[i] = targetSamples.y[j] - y[i];
			potential[i] = solution.v[j];

			cost += dx[i] * dx[i] + dy[i] * dy[i];
		}

		transportCost = cost / n;

		excess = excessSpacing();
		maxExcess = Arrays.stream(excess).max().getAsDouble();
	}

	/**
	 * Returns the reconstructed intermediate shape using automatic reconstruction
	 * parameters.
	 * <p>
	 * The output matches the source shape at t=0, and the target shape at t=1.
	 *
	 * @param t interpolation parameter in [0, 1]
	 * @return contour paths describing the intermediate silhouette
	 */
	public PShape interpolate(double t) {
		return interpolate(t, Math.min(sourceSpacing, targetSpacing) / 5.0);
	}

	/**
	 * Returns the reconstructed intermediate shape at a given resolution.
	 * <p>
	 * Particles alone lose corners, thin features and small components. That lost
	 * detail is measured at both endpoints, carried along by the transport, and
	 * faded out as the shape moves away from each endpoint. The output is therefore
	 * accurate to the grid at t=0 and t=1, and changes continuously in between.
	 *
	 * @param t           interpolation parameter in [0, 1]
	 * @param gridSpacing sampling distance
	 * @return contour paths describing the intermediate silhouette
	 */
	public PShape interpolate(double t, double gridSpacing) {

		Field field = splat(t, gridSpacing, DEFAULT_SMOOTHING, true);
		DensityGrid grid = field.grid;
		Residuals r = residuals(gridSpacing);

		float[] z = grid.values;

		/*
		 * Acceptable variance in displacement: the squared particle spacing, in grid
		 * units.
		 */
		double tolerance = sourceSpacing * targetSpacing / (gridSpacing * gridSpacing);

		for (int iy = 0, i = 0; iy < grid.ny; iy++) {
			for (int ix = 0; ix < grid.nx; ix++, i++) {

				double ux = 0;
				double uy = 0;
				double variance = 0;

				if (z[i] > 0) {
					ux = field.ux[i] / (z[i] * gridSpacing);
					uy = field.uy[i] / (z[i] * gridSpacing);
					variance = Math.max(0, field.uu[i] / (z[i] * gridSpacing * gridSpacing) - ux * ux - uy * uy);
				}

				/*
				 * Where nearby particles move apart, their mean displacement does not lead
				 * back to a meaningful place, so trust it less.
				 */
				double spread = variance / tolerance;
				double trustSource = 1 / (1 + t * t * spread);
				double trustTarget = 1 / (1 + (1 - t) * (1 - t) * spread);

				/*
				 * Look up where the material at this grid sample came from, and where it is
				 * going.
				 */
				double s = (1 - t) * trustSource * bilinear(r.source, grid.nx, grid.ny, ix - t * ux, iy - t * uy);
				double e = t * trustTarget * bilinear(r.target, grid.nx, grid.ny, ix + (1 - t) * ux, iy + (1 - t) * uy);

				z[i] += (float) (s + e);
			}
		}

		return contour(grid, 0.5, t);
	}

	/**
	 * Returns the reconstructed intermediate shape, using particle density alone.
	 * Unlike {@link #interpolate(double, double)}, corners are rounded and small
	 * details may be lost, even at the endpoints.
	 *
	 * @param t           interpolation parameter in [0, 1]
	 * @param gridSpacing sampling distance
	 * @param smoothing   Gaussian standard deviation as a multiple of the estimated
	 *                    interparticle spacing
	 * @param threshold   normalised density threshold. 0.5 is a useful
	 *                    approximation of the boundary of a uniformly sampled
	 *                    domain.
	 * @return contour paths describing the intermediate silhouette
	 */
	public PShape interpolate(double t, double gridSpacing, double smoothing, double threshold) {

		if (!(threshold > 0) || !Double.isFinite(threshold)) {
			throw new IllegalArgumentException("threshold must be positive and finite");
		}

		return contour(density(t, gridSpacing, smoothing), threshold, t);
	}

	/**
	 * Extracts the threshold contour of a grid (modifying its values), in world
	 * coordinates.
	 */
	private PShape contour(DensityGrid grid, double threshold, double t) {

		float[] z = grid.values;

		for (int i = 0; i < z.length; i++) {
			z[i] -= (float) threshold;
		}

		Map<PShape, Float> contours = MarchingSquares.isolineZero(z, grid.nx, grid.ny, grid.bounds);

		if (frame != null) {

			AffineTransformation toWorld = frame.localToWorld(t);
			Coordinate c = new Coordinate();

			for (PShape contour : contours.keySet()) {
				for (int i = 0; i < contour.getVertexCount(); i++) {

					c.setX(contour.getVertexX(i));
					c.setY(contour.getVertexY(i));
					toWorld.transform(c, c);
					contour.setVertex(i, (float) c.x, (float) c.y);
				}
			}
		}

		return toShape(contours);
	}

	/**
	 * Returns a continuous version of the transport map, which can move any point of
	 * the source shape (not only the particles), and so carry patterns, meshes and
	 * linework through the morph. This is created on first use.
	 */
	public synchronized OptimalTransportMap map() {

		if (map == null) {

			double[] tx = new double[n];
			double[] ty = new double[n];

			for (int i = 0; i < n; i++) {
				tx[i] = x[i] + dx[i];
				ty[i] = y[i] + dy[i];
			}

			map = new OptimalTransportMap(this, source, target, sourceSpacing, targetSpacing, x, y, tx, ty, potential);
		}

		return map;
	}

	/**
	 * Transforms a pattern drawn inside the source shape, along with the morph.
	 * <p>
	 * To animate a pattern, call {@code map().embed(pattern)} once, and interpolate
	 * the result. This is much faster than calling this method for every frame.
	 *
	 * @param pattern any shape (or group) lying within the source shape
	 * @param t       interpolation parameter in [0, 1]
	 * @see OptimalTransportMap#embed(PShape)
	 */
	public PShape map(PShape pattern, double t) {

		checkTime(t);

		return map().embed(pattern).interpolate(t);
	}

	/**
	 * Transform from the source's coordinates to the local frame.
	 */
	AffineTransformation sourceToLocal() {
		return frame == null ? new AffineTransformation() : frame.sourceToLocal();
	}

	AffineTransformation localToWorld(double t) {
		return frame == null ? new AffineTransformation() : frame.localToWorld(t);
	}

	/**
	 * Interpolates the transport particles without reconstructing the silhouette.
	 *
	 * @param t interpolation parameter in [0, 1]
	 */
	public List<PVector> interpolatePoints(double t) {

		float[] xy = new float[2 * n];
		interpolatePoints(t, xy);

		List<PVector> points = new ArrayList<>(n);

		for (int i = 0; i < n; i++) {
			points.add(new PVector(xy[2 * i], xy[2 * i + 1]));
		}

		return points;
	}

	/**
	 * Writes interpolated particle coordinates into an existing array. Coordinates
	 * are interleaved as x0,y0,x1,y1,...
	 * <p>
	 * Avoids allocating PVector objects during animation.
	 */
	public void interpolatePoints(double t, float[] xy) {

		checkTime(t);

		if (xy.length < 2L * n) {
			throw new IllegalArgumentException("xy must contain at least 2 * particles elements");
		}

		AffineTransformation toWorld = frame == null ? null : frame.localToWorld(t);
		Coordinate c = new Coordinate();

		for (int i = 0; i < n; i++) {

			c.setX(x[i] + t * dx[i]);
			c.setY(y[i] + t * dy[i]);

			if (toWorld != null) {
				toWorld.transform(c, c);
			}

			xy[2 * i] = (float) c.x;
			xy[2 * i + 1] = (float) c.y;
		}
	}

	/**
	 * Reconstructs the interpolated particle distribution using Gaussian kernel
	 * density estimation.
	 * <p>
	 * Each particle's kernel follows its local spacing, such that the interior
	 * density is approximately 1 throughout the morph, including where transport
	 * spreads the particles out.
	 * <p>
	 * If the morph is rotation-aligned, the grid is in the aligned frame rather
	 * than in world coordinates.
	 *
	 * @param t           interpolation parameter
	 * @param gridSpacing grid spacing
	 * @param smoothing   kernel width relative to interparticle spacing
	 */
	public DensityGrid density(double t, double gridSpacing, double smoothing) {
		return splat(t, gridSpacing, smoothing, false).grid;
	}

	/**
	 * Splats particles onto a grid, optionally with their (density-weighted)
	 * displacements.
	 */
	private Field splat(double t, double gridSpacing, double smoothing, boolean displacements) {

		checkTime(t);

		if (!(gridSpacing > 0) || !Double.isFinite(gridSpacing)) {
			throw new IllegalArgumentException("gridSpacing must be positive and finite");
		}

		if (!(smoothing > 0) || !Double.isFinite(smoothing)) {
			throw new IllegalArgumentException("smoothing must be positive and finite");
		}

		/*
		 * Interpolate the characteristic linear scale rather than interpolating the
		 * area directly.
		 */
		double spacing = sourceSpacing + t * (targetSpacing - sourceSpacing);

		/*
		 * Use constant bounds throughout the animation to avoid temporal artefacts
		 * caused by changing grid alignment.
		 */
		double maxSpacing = Math.max(sourceSpacing, targetSpacing);
		double maxSigma = smoothing * Math.sqrt(maxSpacing * maxSpacing + maxExcess);

		double padding = CUTOFF * maxSigma + 2 * gridSpacing;

		double x0 = minX - padding;
		double y0 = minY - padding;

		double x1 = maxX + padding;
		double y1 = maxY + padding;

		double width = Math.ceil((x1 - x0) / gridSpacing) + 1;
		double height = Math.ceil((y1 - y0) / gridSpacing) + 1;

		if (!Double.isFinite(width) || !Double.isFinite(height) || width * height > Integer.MAX_VALUE - 8) {

			throw new IllegalArgumentException("Reconstruction grid is too large");
		}

		int nx = (int) width;
		int ny = (int) height;

		float[] z = new float[nx * ny];
		float[] ux = displacements ? new float[nx * ny] : null;
		float[] uy = displacements ? new float[nx * ny] : null;
		float[] uu = displacements ? new float[nx * ny] : null;

		/*
		 * Gaussian splatting.
		 *
		 * Instead of evaluating all particles at every grid point, each particle only
		 * contributes to samples within a small neighbourhood.
		 */
		double invSpacing = 1.0 / gridSpacing;

		/*
		 * Each particle represents an area of approximately spacing^2. Gaussian kernels
		 * integrate to 2*pi*sigma^2. Sigma is proportional to spacing, so this is the
		 * same for every particle.
		 */
		double normalisation = 1 / (TWO_PI * smoothing * smoothing);

		/*
		 * Preallocate reusable 1D Gaussian kernels. Gaussian separability avoids
		 * evaluating exp() for every individual 2D grid sample.
		 */
		int kernelSize = (int) Math.min(Math.max(nx, ny), Math.ceil(2 * CUTOFF * maxSigma * invSpacing) + 3);

		double[] kernelX = new double[kernelSize];
		double[] kernelY = new double[kernelSize];

		for (int i = 0; i < n; i++) {

			double px = x[i] + t * dx[i];
			double py = y[i] + t * dy[i];

			/*
			 * The area element of a transport map with a symmetric Jacobian is quadratic
			 * in t, so it is fully determined by its values at t = 0, 0.5 and 1.
			 */
			double sigma = smoothing * Math.sqrt(spacing * spacing + 4 * t * (1 - t) * excess[i]);
			double radius = CUTOFF * sigma;
			double exponent = -0.5 / (sigma * sigma);

			int ix0 = Math.max(0, (int) Math.ceil((px - radius - x0) * invSpacing));

			int iy0 = Math.max(0, (int) Math.ceil((py - radius - y0) * invSpacing));

			int ix1 = Math.min(nx - 1, (int) Math.floor((px + radius - x0) * invSpacing));

			int iy1 = Math.min(ny - 1, (int) Math.floor((py + radius - y0) * invSpacing));

			for (int ix = ix0; ix <= ix1; ix++) {

				double d = x0 + ix * gridSpacing - px;

				kernelX[ix - ix0] = FastMath.exp(d * d * exponent);
			}

			for (int iy = iy0; iy <= iy1; iy++) {

				double d = y0 + iy * gridSpacing - py;

				kernelY[iy - iy0] = FastMath.exp(d * d * exponent) * normalisation;
			}

			for (int iy = iy0; iy <= iy1; iy++) {

				int index = iy * nx + ix0;

				double ky = kernelY[iy - iy0];

				for (int ix = ix0; ix <= ix1; ix++, index++) {

					float w = (float) (kernelX[ix - ix0] * ky);
					z[index] += w;

					if (displacements) {
						ux[index] += w * (float) dx[i];
						uy[index] += w * (float) dy[i];
						uu[index] += w * (float) (dx[i] * dx[i] + dy[i] * dy[i]);
					}
				}
			}
		}

		/*
		 * MarchingSquares expects the bounds to span exactly the first and last grid
		 * samples.
		 */
		double[] bounds = { x0, y0, x0 + (nx - 1) * gridSpacing, y0 + (ny - 1) * gridSpacing };

		return new Field(new DensityGrid(z, nx, ny, bounds), ux, uy, uu);
	}

	/**
	 * Differences between the endpoint shapes and their particle reconstructions.
	 */
	private Residuals residuals(double gridSpacing) {

		Residuals r = residuals;

		if (r == null || r.gridSpacing != gridSpacing) {
			r = new Residuals(gridSpacing, residual(source, 0, gridSpacing), residual(target, 1, gridSpacing));
			residuals = r;
		}

		return r;
	}

	private float[] residual(Geometry shape, double t, double gridSpacing) {

		DensityGrid grid = density(t, gridSpacing, DEFAULT_SMOOTHING);
		float[] z = coverage(shape, grid, gridSpacing);

		for (int i = 0; i < z.length; i++) {
			z[i] -= grid.values[i];
		}

		return z;
	}

	/**
	 * Rasterises a shape: 1 inside, 0 outside, with a linear ramp across the
	 * boundary such that the 0.5 contour follows it.
	 */
	private static float[] coverage(Geometry shape, DensityGrid grid, double h) {

		int nx = grid.nx;
		int ny = grid.ny;
		double x0 = grid.bounds[0];
		double y0 = grid.bounds[1];

		/*
		 * Grid cells crossed by the boundary have corners up to a cell diagonal from
		 * it.
		 */
		double ramp = 1.5 * h;

		float[] distance = new float[nx * ny];
		Arrays.fill(distance, (float) ramp);

		/*
		 * Cumulative parity of boundary crossings along each row.
		 */
		boolean[] crossing = new boolean[nx * ny];

		for (Object line : LinearComponentExtracter.getLines(shape)) {

			Coordinate[] coords = ((LineString) line).getCoordinates();

			for (int k = 1; k < coords.length; k++) {

				Coordinate a = coords[k - 1];
				Coordinate b = coords[k];

				double ax = (a.x - x0) / h;
				double ay = (a.y - y0) / h;
				double bx = (b.x - x0) / h;
				double by = (b.y - y0) / h;

				double pad = ramp / h;
				int iy0 = Math.max(0, (int) Math.ceil(Math.min(ay, by) - pad));
				int iy1 = Math.min(ny - 1, (int) Math.floor(Math.max(ay, by) + pad));

				double ex = bx - ax;
				double ey = by - ay;
				double length = Math.sqrt(ex * ex + ey * ey);

				if (length == 0) {
					continue;
				}

				for (int iy = iy0; iy <= iy1; iy++) {

					/*
					 * Restrict the row to the part of it that is near the edge.
					 */
					double lo = Math.min(ax, bx);
					double hi = Math.max(ax, bx);

					if (Math.abs(ey) > 1e-9) {
						double mid = ax + (iy - ay) * ex / ey;
						double reach = pad * length / Math.abs(ey);
						lo = Math.max(lo, mid - reach);
						hi = Math.min(hi, mid + reach);
					}

					int ix0 = Math.max(0, (int) Math.ceil(lo - pad));
					int ix1 = Math.min(nx - 1, (int) Math.floor(hi + pad));

					for (int ix = ix0; ix <= ix1; ix++) {

						double s = ((ix - ax) * ex + (iy - ay) * ey) / (length * length);
						s = Math.max(0, Math.min(1, s));

						double qx = ax + s * ex - ix;
						double qy = ay + s * ey - iy;
						float d = (float) (h * Math.sqrt(qx * qx + qy * qy));

						if (d < distance[iy * nx + ix]) {
							distance[iy * nx + ix] = d;
						}
					}

					if (ay > iy != by > iy) {
						int ix = (int) Math.ceil(ax + (iy - ay) * ex / ey);
						crossing[iy * nx + Math.max(0, Math.min(nx - 1, ix))] ^= true;
					}
				}
			}
		}

		for (int iy = 0, i = 0; iy < ny; iy++) {

			boolean inside = false;

			for (int ix = 0; ix < nx; ix++, i++) {
				inside ^= crossing[i];
				double d = distance[i] / (2 * ramp);
				distance[i] = (float) (inside ? 0.5 + d : 0.5 - d);
			}
		}

		return distance;
	}

	/**
	 * Bilinear lookup, being zero outside the grid.
	 */
	private static double bilinear(float[] z, int nx, int ny, double gx, double gy) {

		if (!(gx >= 0 && gy >= 0 && gx <= nx - 1 && gy <= ny - 1)) {
			return 0;
		}

		int ix = Math.min((int) gx, nx - 2);
		int iy = Math.min((int) gy, ny - 2);
		double fx = gx - ix;
		double fy = gy - iy;
		int i = iy * nx + ix;

		return (1 - fy) * ((1 - fx) * z[i] + fx * z[i + 1]) + fy * ((1 - fx) * z[i + nx] + fx * z[i + nx + 1]);
	}

	/**
	 * Measures how far particles have spread out by t=0.5, beyond linear
	 * interpolation of their spacing.
	 */
	private double[] excessSpacing() {

		double[] excess = new double[n];
		int k = Math.min(NEIGHBOURS, n - 1);

		if (k == 0) {
			return excess;
		}

		int[] neighbours = new int[n * k];
		double[] start = neighbourDistances(0, k, neighbours);
		double[] end = neighbourDistances(1, k, neighbours);
		double[] mid = neighbourDistances(0.5, k, neighbours);

		/*
		 * Neighbour distances are larger near the shape's boundary. The endpoint
		 * spacing is known, so use it to cancel this bias.
		 */
		double[] spacing = new double[n];

		for (int i = 0; i < n; i++) {
			spacing[i] = mid[i] * Math.sqrt(sourceSpacing / start[i] * targetSpacing / end[i]);
		}

		double linear = (sourceSpacing + targetSpacing) / 2;
		double[] local = new double[k + 1];

		for (int i = 0; i < n; i++) {

			for (int j = 0; j < k; j++) {
				local[j] = spacing[neighbours[i * k + j]];
			}

			local[k] = spacing[i];
			Arrays.sort(local);

			/*
			 * Transport between uniform densities never compresses, so there is no
			 * negative excess.
			 */
			double median = local[(k + 1) / 2];
			excess[i] = Math.max(0, median * median - linear * linear);
		}

		return excess;
	}

	/**
	 * Finds the distance from each particle to its k-th nearest neighbour.
	 */
	private double[] neighbourDistances(double t, int k, int[] neighbours) {

		double[] result = new double[n];
		double[] nearest = new double[k];

		for (int i = 0; i < n; i++) {

			Arrays.fill(nearest, Double.POSITIVE_INFINITY);

			for (int j = 0; j < n; j++) {

				double ex = x[j] - x[i] + t * (dx[j] - dx[i]);
				double ey = y[j] - y[i] + t * (dy[j] - dy[i]);
				double d = ex * ex + ey * ey;

				if (j == i || d >= nearest[k - 1]) {
					continue;
				}

				int slot = k - 1;

				while (slot > 0 && nearest[slot - 1] > d) {
					nearest[slot] = nearest[slot - 1];
					neighbours[i * k + slot] = neighbours[i * k + slot - 1];
					slot--;
				}

				nearest[slot] = d;
				neighbours[i * k + slot] = j;
			}

			result[i] = Math.sqrt(nearest[k - 1]);
		}

		return result;
	}

	/**
	 * Returns a PShape joining the start and end position of every particle.
	 */
	public PShape trajectories() {

		PShape trajectories = new PShape();
		trajectories.setFamily(PShape.GEOMETRY);

		trajectories.beginShape(PConstants.LINES);

		List<PVector> start = interpolatePoints(0);
		List<PVector> end = interpolatePoints(1);

		for (int i = 0; i < n; i++) {
			trajectories.vertex(start.get(i).x, start.get(i).y);
			trajectories.vertex(end.get(i).x, end.get(i).y);
		}

		trajectories.endShape();

		return trajectories;
	}

	/**
	 * Returns the optimal mean squared displacement between the sampled probability
	 * distributions. If the morph is rotation-aligned, this measures only the
	 * difference that remains after alignment.
	 */
	public double transportCost() {
		return transportCost;
	}

	/**
	 * Returns the quadratic Wasserstein distance between the two empirical point
	 * distributions.
	 */
	public double wassersteinDistance() {
		return Math.sqrt(transportCost);
	}

	/**
	 * Returns the number of transport particles.
	 */
	public int size() {
		return n;
	}

	/**
	 * Returns the nominal source area.
	 */
	public double sourceArea() {
		return sourceArea;
	}

	/**
	 * Returns the nominal target area.
	 */
	public double targetArea() {
		return targetArea;
	}

	static void checkTime(double t) {
		if (!(t >= 0 && t <= 1)) {
			throw new IllegalArgumentException("t must be in [0, 1]");
		}
	}

	/**
	 * Extracts and unions the polygonal components of an input geometry, repairing
	 * invalid polygonal geometry where possible.
	 */
	private static Geometry polygonalDomain(Geometry geometry) {

		if (geometry == null || geometry.isEmpty()) {
			throw new IllegalArgumentException("Input geometry is empty");
		}

		Geometry fixed = GeometryFixer.fix(geometry);

		List<Polygon> polygons = new ArrayList<>();

		collectPolygons(fixed, polygons);

		if (polygons.isEmpty()) {
			throw new IllegalArgumentException("Input must contain polygonal geometry");
		}

		Geometry domain = polygons.size() == 1 ? polygons.get(0) : UnaryUnionOp.union(polygons);

		if (domain == null || domain.isEmpty() || !(domain.getArea() > 0) || !Double.isFinite(domain.getArea())) {

			throw new IllegalArgumentException("Input must have positive finite area");
		}

		return domain;
	}

	private static void collectPolygons(Geometry geometry, List<Polygon> polygons) {

		if (geometry instanceof Polygon polygon) {

			if (!polygon.isEmpty()) {
				polygons.add(polygon);
			}

		} else if (geometry instanceof GeometryCollection collection) {

			for (int i = 0; i < collection.getNumGeometries(); i++) {
				collectPolygons(collection.getGeometryN(i), polygons);
			}
		}
	}

	/**
	 * Samples a polygonal domain with evenly spaced (blue noise) points. Every
	 * component receives at least one point, provided there are enough to go round.
	 */
	private static Samples sample(Geometry domain, int n) {

		List<Geometry> components = new ArrayList<>();

		for (int i = 0; i < domain.getNumGeometries(); i++) {
			components.add(domain.getGeometryN(i));
		}

		components.sort(Comparator.comparingDouble(Geometry::getArea).reversed());

		if (components.size() > n) {
			components = components.subList(0, n);
		}

		int[] counts = allocate(components, n);

		double[] x = new double[n];
		double[] y = new double[n];
		int offset = 0;

		for (int i = 0; i < counts.length; i++) {

			Samples s = relax(components.get(i), counts[i]);

			System.arraycopy(s.x, 0, x, offset, counts[i]);
			System.arraycopy(s.y, 0, y, offset, counts[i]);
			offset += counts[i];
		}

		return new Samples(x, y);
	}

	/**
	 * Divides n samples between components in proportion to area, with at least one
	 * each.
	 */
	private static int[] allocate(List<Geometry> components, int n) {

		int count = components.size();
		double total = components.stream().mapToDouble(Geometry::getArea).sum();

		double[] ideal = new double[count];
		int[] counts = new int[count];
		int sum = 0;

		for (int i = 0; i < count; i++) {
			ideal[i] = n * components.get(i).getArea() / total;
			counts[i] = Math.max(1, (int) ideal[i]);
			sum += counts[i];
		}

		while (sum != n) {

			int step = sum < n ? 1 : -1;
			int best = -1;

			for (int i = 0; i < count; i++) {

				if (step < 0 && counts[i] == 1) {
					continue;
				}

				if (best < 0 || step * (ideal[i] - counts[i]) > step * (ideal[best] - counts[best])) {
					best = i;
				}
			}

			counts[best] += step;
			sum += step;
		}

		return counts;
	}

	/**
	 * Samples a single polygon using a centroidal Voronoi tessellation, found with
	 * Lloyd's algorithm over a dense set of low-discrepancy samples.
	 */
	private static Samples relax(Geometry polygon, int n) {

		Samples sites = halton(polygon, n);
		Samples dense = halton(polygon, n * LLOYD_DENSITY);
		int m = dense.x.length;

		Envelope e = polygon.getEnvelopeInternal();
		double cell = Math.max(Math.sqrt(polygon.getArea() / n), Math.max(e.getWidth(), e.getHeight()) / 1024);
		int nx = (int) (e.getWidth() / cell) + 1;
		int ny = (int) (e.getHeight() / cell) + 1;

		int[] head = new int[nx * ny];
		int[] next = new int[n];
		int[] owner = new int[m];

		/*
		 * Lower bound on the distance from each dense sample to every site other than
		 * its owner. Sites soon barely move, so this usually shows that the owner can't
		 * have changed, avoiding a search.
		 */
		double[] bound = new double[m];
		double moved = 0;

		for (int iteration = 0; iteration < LLOYD_ITERATIONS; iteration++) {

			Arrays.fill(head, -1);

			for (int i = 0; i < n; i++) {
				int c = bucket(sites.y[i] - e.getMinY(), cell, ny) * nx + bucket(sites.x[i] - e.getMinX(), cell, nx);
				next[i] = head[c];
				head[c] = i;
			}

			double[] sx = new double[n];
			double[] sy = new double[n];
			int[] size = new int[n];

			boolean first = iteration == 0;
			double shift = moved;

			IntStream.range(0, m).parallel().forEach(j -> {

				int i = owner[j];
				bound[j] -= shift;

				double ox = sites.x[i] - dense.x[j];
				double oy = sites.y[i] - dense.y[j];

				if (first || bound[j] <= 0 || ox * ox + oy * oy >= bound[j] * bound[j]) {
					nearest(j, dense, sites, e, cell, nx, ny, head, next, owner, bound);
				}
			});

			for (int j = 0; j < m; j++) {
				int i = owner[j];
				sx[i] += dense.x[j];
				sy[i] += dense.y[j];
				size[i]++;
			}

			double furthest = 0;

			for (int i = 0; i < n; i++) {
				if (size[i] > 0) {
					double cx = sx[i] / size[i];
					double cy = sy[i] / size[i];
					double ex = cx - sites.x[i];
					double ey = cy - sites.y[i];
					furthest = Math.max(furthest, ex * ex + ey * ey);
					sites.x[i] = cx;
					sites.y[i] = cy;
				}
			}

			moved = Math.sqrt(furthest) * (1 + 1e-12);
		}

		/*
		 * Centroids of cells that wrap around a concavity can lie outside the shape.
		 * Move these to the closest interior sample.
		 */
		var locator = new IndexedPointInAreaLocator(polygon);
		Coordinate c = new Coordinate();

		for (int i = 0; i < n; i++) {

			c.setX(sites.x[i]);
			c.setY(sites.y[i]);

			if (locator.locate(c) != Location.EXTERIOR) {
				continue;
			}

			double best = Double.POSITIVE_INFINITY;

			for (int j = 0; j < m; j++) {

				double ex = dense.x[j] - c.x;
				double ey = dense.y[j] - c.y;
				double d = ex * ex + ey * ey;

				if (owner[j] == i && d < best) {
					best = d;
					sites.x[i] = dense.x[j];
					sites.y[i] = dense.y[j];
				}
			}
		}

		return sites;
	}

	private static int bucket(double offset, double cell, int count) {
		return Math.max(0, Math.min(count - 1, (int) (offset / cell)));
	}

	/**
	 * Finds the site nearest to a dense sample, searching outwards over a grid of
	 * buckets.
	 *
	 * @param owner receives the nearest site
	 * @param bound receives the distance to the second-nearest site
	 */
	private static void nearest(int j, Samples dense, Samples sites, Envelope e, double cell, int nx, int ny, int[] head, int[] next,
			int[] owner, double[] bound) {

		double px = dense.x[j];
		double py = dense.y[j];

		int cx = bucket(px - e.getMinX(), cell, nx);
		int cy = bucket(py - e.getMinY(), cell, ny);

		/*
		 * Distance from the point to the closest edge of its bucket.
		 */
		double fx = px - e.getMinX() - cx * cell;
		double fy = py - e.getMinY() - cy * cell;
		double inset = Math.max(0, Math.min(Math.min(fx, cell - fx), Math.min(fy, cell - fy)));

		int best = -1;
		double bestDistance = Double.POSITIVE_INFINITY;
		double secondDistance = Double.POSITIVE_INFINITY;

		for (int r = 0; r <= Math.max(nx, ny); r++) {

			/*
			 * Everything in ring r is at least (r - 1) cells beyond the point's bucket.
			 */
			double reach = (r - 1) * cell + inset;

			if (r > 0 && reach * reach > secondDistance) {
				break;
			}

			for (int iy = Math.max(0, cy - r); iy <= Math.min(ny - 1, cy + r); iy++) {

				int step = Math.abs(iy - cy) == r ? 1 : Math.max(1, 2 * r);

				for (int ix = cx - r; ix <= cx + r; ix += step) {

					if (ix < 0 || ix >= nx) {
						continue;
					}

					for (int i = head[iy * nx + ix]; i >= 0; i = next[i]) {

						double ex = sites.x[i] - px;
						double ey = sites.y[i] - py;
						double d = ex * ex + ey * ey;

						if (d < bestDistance) {
							secondDistance = bestDistance;
							bestDistance = d;
							best = i;
						} else if (d < secondDistance) {
							secondDistance = d;
						}
					}
				}
			}
		}

		owner[j] = best;
		bound[j] = Math.sqrt(secondDistance) * (1 - 1e-12);
	}

	/**
	 * Samples a polygonal domain using area-weighted triangle selection and
	 * low-discrepancy barycentric coordinates.
	 */
	private static Samples halton(Geometry domain, int n) {

		Geometry triangles = PolygonTriangulator.triangulate(domain);

		int count = triangles.getNumGeometries();

		if (count == 0) {
			throw new IllegalArgumentException("Could not triangulate domain");
		}

		double[] cumulativeArea = new double[count];

		Coordinate[] a = new Coordinate[count];
		Coordinate[] b = new Coordinate[count];
		Coordinate[] c = new Coordinate[count];

		double totalArea = 0;

		for (int i = 0; i < count; i++) {

			Geometry triangle = triangles.getGeometryN(i);

			Coordinate[] coords = triangle.getCoordinates();

			a[i] = coords[0];
			b[i] = coords[1];
			c[i] = coords[2];

			totalArea += triangle.getArea();

			cumulativeArea[i] = totalArea;
		}

		if (!(totalArea > 0)) {
			throw new IllegalArgumentException("Triangulation has zero area");
		}

		double[] x = new double[n];
		double[] y = new double[n];

		for (int i = 0; i < n; i++) {

			/*
			 * Three-dimensional Halton sequence:
			 *
			 * Dimension 1: area-weighted triangle selection Dimension 2: barycentric
			 * coordinate Dimension 3: barycentric coordinate
			 */
			double r = radicalInverse(i + 1, 2) * totalArea;

			int triangle = Arrays.binarySearch(cumulativeArea, r);

			if (triangle < 0) {
				triangle = -triangle - 1;
			}

			triangle = Math.min(triangle, count - 1);

			double u = Math.sqrt(radicalInverse(i + 1, 3));
			double v = radicalInverse(i + 1, 5);

			double wa = 1 - u;
			double wb = u * (1 - v);
			double wc = u * v;

			x[i] = wa * a[triangle].x + wb * b[triangle].x + wc * c[triangle].x;

			y[i] = wa * a[triangle].y + wb * b[triangle].y + wc * c[triangle].y;
		}

		return new Samples(x, y);
	}

	/**
	 * Radical inverse used to generate Halton samples.
	 */
	private static double radicalInverse(int index, int base) {

		double inverseBase = 1.0 / base;
		double factor = inverseBase;
		double value = 0;

		while (index > 0) {
			value += (index % base) * factor;
			index /= base;
			factor *= inverseBase;
		}

		return value;
	}

	/**
	 * Computes a minimum-cost perfect matching under squared Euclidean distance
	 * using the Jonker-Volgenant algorithm.
	 *
	 * @return destination index for each source particle
	 */
	private static int[] optimalAssignment(Samples source, Samples target) {
		return solve(source, target).target;
	}

	private static Assignment solve(Samples source, Samples target) {

		int n = source.x.length;

		if ((long) n * n > Integer.MAX_VALUE - 8) {
			throw new IllegalArgumentException("Too many particles for the dense assignment solver");
		}

		/*
		 * Row-major cost matrix.
		 */
		double[] cost = new double[n * n];

		for (int i = 0; i < n; i++) {

			double x = source.x[i];
			double y = source.y[i];

			int offset = i * n;

			for (int j = 0; j < n; j++) {

				double dx = x - target.x[j];
				double dy = y - target.y[j];

				double d = dx * dx + dy * dy;

				if (!Double.isFinite(d)) {
					throw new IllegalArgumentException("Non-finite transport cost");
				}

				cost[offset + j] = d;
			}
		}
		return solveAssignment(cost, n, potentials(source, target));
	}

	/**
	 * Estimates the optimal column potentials by solving a smaller problem (over a
	 * subset of the samples), and extending its solution to every target sample.
	 * This does not affect the optimality of the full solution, only how quickly it
	 * is found.
	 */
	private static double[] potentials(Samples source, Samples target) {

		int n = source.x.length;
		double[] v = new double[n];

		if (n < 64) {
			return v;
		}

		int m = n / 4;
		Samples p = subset(source, m);
		Samples q = subset(target, m);
		double[] w = solve(p, q).v;
		double[] u = new double[m];

		for (int i = 0; i < m; i++) {

			u[i] = Double.POSITIVE_INFINITY;

			for (int j = 0; j < m; j++) {

				double ex = p.x[i] - q.x[j];
				double ey = p.y[i] - q.y[j];
				u[i] = Math.min(u[i], ex * ex + ey * ey - w[j]);
			}
		}

		for (int j = 0; j < n; j++) {

			v[j] = Double.POSITIVE_INFINITY;

			for (int i = 0; i < m; i++) {

				double ex = p.x[i] - target.x[j];
				double ey = p.y[i] - target.y[j];
				v[j] = Math.min(v[j], ex * ex + ey * ey - u[i]);
			}
		}

		return v;
	}

	/**
	 * Selects m well-spread samples: one from each run of consecutive samples, at
	 * an irregular offset (a fixed stride would resonate with the low-discrepancy
	 * sequence that samples are generated from).
	 */
	private static Samples subset(Samples s, int m) {

		double stride = s.x.length / (double) m;
		double[] x = new double[m];
		double[] y = new double[m];

		for (int i = 0; i < m; i++) {
			int k = (int) ((i + i * GOLDEN_RATIO % 1) * stride);
			x[i] = s.x[k];
			y[i] = s.y[k];
		}

		return new Samples(x, y);
	}

	/**
	 * Solves the dense linear assignment problem exactly, using the Jonker-Volgenant
	 * algorithm. An approximate auction first finds near-optimal potentials. Given
	 * these, a cheap reduction step assigns almost all rows; the remainder are
	 * assigned using shortest augmenting paths.
	 * <p>
	 * Each row mostly looks only at a shortlist of its cheapest columns. Potentials
	 * never increase, so columns left off a shortlist never get cheaper than they
	 * were when it was made; the whole row is searched only when one of them could
	 * matter. The result is therefore the same as that of a full search.
	 *
	 * @param cost row-major n*n cost matrix
	 * @param v    initial column potentials; modified
	 * @return the assignment, and optimal column potentials
	 */
	static Assignment solveAssignment(double[] cost, int n, double[] v) {

		int[] rowToCol = new int[n];
		int[] colToRow = new int[n];

		Arrays.fill(rowToCol, -1);
		Arrays.fill(colToRow, -1);

		Shortlists lists = new Shortlists(cost, n, v);

		if (n >= 64) {
			auction(cost, n, v, lists);
		}

		int[] free = new int[n];
		int freeCount = n;

		for (int i = 0; i < n; i++) {
			free[i] = i;
		}

		/*
		 * Augmenting row reduction. Each free row takes its cheapest column, evicting
		 * any current owner. The number of evictions is capped, as rounding can
		 * otherwise make rows trade columns indefinitely.
		 */
		for (int pass = 0; pass < 2; pass++) {

			int remaining = 0;
			int k = 0;
			long budget = 20L * n;

			while (k < freeCount) {

				int i = free[k++];
				lists.search(i);

				double u1 = lists.u1;
				double u2 = lists.u2;
				int j1 = lists.j1;
				int j2 = lists.j2;

				int evicted = colToRow[j1];
				double lowered = j2 < 0 ? v[j1] : v[j1] - (u2 - u1);
				boolean improves = lowered < v[j1];

				if (improves) {
					v[j1] = lowered;
				} else if (evicted >= 0 && j2 >= 0) {
					j1 = j2;
					evicted = colToRow[j1];
				}

				rowToCol[i] = j1;
				colToRow[j1] = i;

				if (evicted >= 0) {

					rowToCol[evicted] = -1;

					if (improves && budget-- > 0) {
						free[--k] = evicted;
					} else {
						free[remaining++] = evicted;
					}
				}
			}

			freeCount = remaining;
		}

		/*
		 * Augment along the shortest alternating path from each remaining free row.
		 */
		double[] distance = new double[n];
		int[] previous = new int[n];
		int[] columns = new int[n];

		for (int f = 0; f < freeCount; f++) {

			int start = free[f];

			for (int j = 0; j < n; j++) {
				distance[j] = cost[start * n + j] - v[j];
				previous[j] = start;
				columns[j] = j;
			}

			int scanned = 0;
			int end = -1;
			double shortest = 0;

			while (end < 0) {

				int best = scanned;

				for (int k = scanned + 1; k < n; k++) {
					if (distance[columns[k]] < distance[columns[best]]) {
						best = k;
					}
				}

				int j = columns[best];
				columns[best] = columns[scanned];
				columns[scanned] = j;
				shortest = distance[j];

				if (!Double.isFinite(shortest)) {
					throw new ArithmeticException("Assignment solver failed to find a finite update");
				}

				if (colToRow[j] < 0) {
					end = j;
					break;
				}

				scanned++;

				int i = colToRow[j];
				double offset = shortest - (cost[i * n + j] - v[j]);

				for (int k = scanned; k < n; k++) {

					int c = columns[k];
					double d = cost[i * n + c] - v[c] + offset;

					if (d < distance[c]) {
						distance[c] = d;
						previous[c] = i;
					}
				}
			}

			for (int k = 0; k < scanned; k++) {
				v[columns[k]] += distance[columns[k]] - shortest;
			}

			int i;

			do {
				i = previous[end];
				colToRow[end] = i;
				int j = rowToCol[i];
				rowToCol[i] = end;
				end = j;
			} while (i != start);
		}

		return new Assignment(rowToCol, v);
	}

	/**
	 * Brings column potentials close to their optimal values, by auction: each row
	 * in turn takes its cheapest column, evicting any current owner and lowering the
	 * column's potential until the row is almost indifferent to its second choice.
	 * Successive rounds repeat this with ever smaller increments.
	 * <p>
	 * The assignments themselves are only approximate, and are discarded. Without
	 * this step, the last few rows to be assigned exactly each need a search that
	 * spans most of the problem.
	 */
	private static void auction(double[] cost, int n, double[] v, Shortlists lists) {

		/*
		 * Typical spread of costs within a shortlist.
		 */
		double scale = 0;

		for (int i = 0; i < n; i++) {
			lists.search(i);
			scale += (lists.bound[i] - lists.u1) / n;
		}

		if (!(scale > 0) || !Double.isFinite(scale)) {
			return;
		}

		int[] owner = new int[n];
		int[] free = new int[n];

		for (double increment : AUCTION_INCREMENTS) {

			Arrays.fill(owner, -1);

			for (int i = 0; i < n; i++) {
				free[i] = i;
			}

			int count = n;

			/*
			 * The number of bids is capped, as this step is only worthwhile if quick.
			 */
			for (long bids = 100L * n; count > 0 && bids > 0; bids--) {

				int i = free[--count];
				lists.search(i);

				int j = lists.j1;
				int evicted = owner[j];

				v[j] -= lists.u2 - lists.u1 + increment * scale;
				owner[j] = i;

				if (evicted >= 0) {
					free[count++] = evicted;
				}
			}
		}
	}

	/**
	 * The cheapest columns of every row, given the column potentials at the time
	 * each list was made.
	 */
	private static final class Shortlists {

		private static final int SIZE = 24;

		private final double[] cost;
		private final double[] v;
		private final int n;

		/** Number of columns listed per row. */
		private final int size;
		/** Listed columns, row by row. */
		private final int[] columns;
		/** Lower bound on the reduced cost of each row's unlisted columns. */
		final double[] bound;

		private final double[] heap;

		/** The cheapest two columns found by the last search, and their reduced costs. */
		int j1;
		int j2;
		double u1;
		double u2;

		Shortlists(double[] cost, int n, double[] v) {

			this.cost = cost;
			this.n = n;
			this.v = v;

			size = Math.min(n, SIZE);
			columns = new int[n * size];
			bound = new double[n];
			heap = new double[size];

			for (int i = 0; i < n; i++) {
				rebuild(i);
			}
		}

		/**
		 * Finds the two cheapest columns of a row at the current potentials.
		 */
		void search(int i) {

			scan(i);

			if (u2 > bound[i]) {
				rebuild(i);
				scan(i);
			}
		}

		private void scan(int i) {

			int row = i * n;
			int first = -1;
			int second = -1;
			double least = Double.POSITIVE_INFINITY;
			double next = Double.POSITIVE_INFINITY;

			for (int k = i * size, end = k + size; k < end; k++) {

				int j = columns[k];
				double h = cost[row + j] - v[j];

				if (h < next) {
					if (h < least) {
						next = least;
						second = first;
						least = h;
						first = j;
					} else {
						next = h;
						second = j;
					}
				}
			}

			j1 = first;
			j2 = second;
			u1 = least;
			u2 = next;
		}

		/**
		 * Lists the cheapest columns of a row, using a max-heap of the best so far.
		 */
		private void rebuild(int i) {

			int row = i * n;
			int base = i * size;
			double rest = Double.POSITIVE_INFINITY;

			for (int j = 0; j < size; j++) {
				heap[j] = cost[row + j] - v[j];
				columns[base + j] = j;
			}

			for (int k = size / 2 - 1; k >= 0; k--) {
				sink(base, k, heap[k], columns[base + k]);
			}

			for (int j = size; j < n; j++) {

				double h = cost[row + j] - v[j];

				if (h < heap[0]) {
					rest = heap[0];
					sink(base, 0, h, j);
				} else if (h < rest) {
					rest = h;
				}
			}

			bound[i] = rest;
		}

		private void sink(int base, int k, double key, int column) {

			for (int child = 2 * k + 1; child < size; child = 2 * k + 1) {

				if (child + 1 < size && heap[child + 1] > heap[child]) {
					child++;
				}

				if (heap[child] <= key) {
					break;
				}

				heap[k] = heap[child];
				columns[base + k] = columns[base + child];
				k = child;
			}

			heap[k] = key;
			columns[base + k] = column;
		}
	}

	/**
	 * Converts extracted contours to a single PATH or GROUP PShape.
	 */
	private static PShape toShape(Map<PShape, Float> contours) {

		if (contours.size() == 1) {
			return contours.keySet().iterator().next();
		}

		PShape group = new PShape(PConstants.GROUP);

		for (PShape contour : contours.keySet()) {
			contour.setStrokeWeight(4);
			group.addChild(contour);
		}

		return group;
	}

	/**
	 * Similarity transform between two shapes, interpolated separately from the
	 * transport. The local frame is centred on the source's centroid, with the
	 * target centred, turned and scaled to match.
	 */
	private record Frame(Coordinate source, Coordinate target, double angle, double scale) {

		private static final int SAMPLES = 128;
		private static final int ANGLES = 72;

		/**
		 * Finds the rotation (about the centroids) having the lowest transport cost,
		 * preferring the smallest of those that are practically equivalent.
		 */
		static Frame align(Geometry a, Geometry b) {

			Coordinate ca = a.getCentroid().getCoordinate();
			Coordinate cb = b.getCentroid().getCoordinate();
			double scale = Math.sqrt(b.getArea() / a.getArea());

			Samples p = centre(sample(a, SAMPLES), ca, 1);
			Samples q = centre(sample(b, SAMPLES), cb, scale);

			double[] angles = new double[ANGLES];
			double[] costs = new double[ANGLES];

			for (int k = 0; k < ANGLES; k++) {
				angles[k] = 2 * Math.PI * k / ANGLES;
				costs[k] = cost(p, q, angles[k], optimalAssignment(p, rotate(q, -angles[k])));
			}

			double[] refined = new double[ANGLES + 1];
			double[] refinedCosts = new double[ANGLES + 1];
			Arrays.fill(refinedCosts, Double.POSITIVE_INFINITY);

			/*
			 * No rotation is always a candidate.
			 */
			refinedCosts[ANGLES] = costs[0];
			double lowest = costs[0];

			for (int k = 0; k < ANGLES; k++) {

				if (costs[k] > costs[(k + 1) % ANGLES] || costs[k] > costs[(k + ANGLES - 1) % ANGLES]) {
					continue;
				}

				/*
				 * Alternate between the best assignment for an angle, and the best angle for
				 * an assignment.
				 */
				double angle = angles[k];
				double cost = costs[k];

				for (int iteration = 0; iteration < 10; iteration++) {

					int[] assignment = optimalAssignment(p, rotate(q, -angle));
					double dot = 0;
					double cross = 0;

					for (int i = 0; i < SAMPLES; i++) {
						int j = assignment[i];
						dot += p.x[i] * q.x[j] + p.y[i] * q.y[j];
						cross += p.x[i] * q.y[j] - p.y[i] * q.x[j];
					}

					double next = Math.atan2(cross, dot);
					double nextCost = cost(p, q, next, assignment);

					if (!(nextCost < cost - 1e-9 * a.getArea())) {
						break;
					}

					angle = next;
					cost = nextCost;
				}

				refined[k] = Math.IEEEremainder(angle, 2 * Math.PI);
				refinedCosts[k] = cost;
				lowest = Math.min(lowest, cost);
			}

			/*
			 * Costs closer than this are either indistinguishable at this sampling density,
			 * or too similar to justify turning the shape further.
			 */
			double tolerance = 0.25 * a.getArea() / SAMPLES + 0.05 * lowest;
			double best = Double.NaN;

			for (int k = 0; k <= ANGLES; k++) {
				if (refinedCosts[k] <= lowest + tolerance && !(Math.abs(refined[k]) >= Math.abs(best))) {
					best = refined[k];
				}
			}

			return new Frame(ca, cb, best, scale);
		}

		private static Samples centre(Samples s, Coordinate c, double scale) {

			for (int i = 0; i < s.x.length; i++) {
				s.x[i] = (s.x[i] - c.x) / scale;
				s.y[i] = (s.y[i] - c.y) / scale;
			}

			return s;
		}

		private static Samples rotate(Samples s, double angle) {

			double cos = Math.cos(angle);
			double sin = Math.sin(angle);
			double[] x = new double[s.x.length];
			double[] y = new double[s.x.length];

			for (int i = 0; i < x.length; i++) {
				x[i] = cos * s.x[i] - sin * s.y[i];
				y[i] = sin * s.x[i] + cos * s.y[i];
			}

			return new Samples(x, y);
		}

		private static double cost(Samples p, Samples q, double angle, int[] assignment) {

			Samples r = rotate(q, -angle);
			double cost = 0;

			for (int i = 0; i < assignment.length; i++) {
				double ex = r.x[assignment[i]] - p.x[i];
				double ey = r.y[assignment[i]] - p.y[i];
				cost += ex * ex + ey * ey;
			}

			return cost / assignment.length;
		}

		AffineTransformation sourceToLocal() {
			return AffineTransformation.translationInstance(-source.x, -source.y);
		}

		AffineTransformation targetToLocal() {
			return AffineTransformation.translationInstance(-target.x, -target.y).rotate(-angle).scale(1 / scale, 1 / scale);
		}

		AffineTransformation localToWorld(double t) {

			double s = 1 + t * (scale - 1);

			return AffineTransformation.scaleInstance(s, s).rotate(t * angle).translate(source.x + t * (target.x - source.x),
					source.y + t * (target.y - source.y));
		}
	}

	/**
	 * Particle density, with the density-weighted displacement of particles and its
	 * squared length.
	 */
	private record Field(DensityGrid grid, float[] ux, float[] uy, float[] uu) {
	}

	/**
	 * Column assigned to each row, and the column potentials.
	 */
	record Assignment(int[] target, double[] v) {
	}

	private record Residuals(double gridSpacing, float[] source, float[] target) {
	}

	/**
	 * Internal point representation.
	 */
	private record Samples(double[] x, double[] y) {
	}

	/**
	 * A regular scalar density grid compatible with MarchingSquares.
	 *
	 * @param values row-major grid values
	 * @param nx     number of horizontal samples
	 * @param ny     number of vertical samples
	 * @param bounds [xmin, ymin, xmax, ymax]
	 */
	public record DensityGrid(float[] values, int nx, int ny, double[] bounds) {
	}

}
