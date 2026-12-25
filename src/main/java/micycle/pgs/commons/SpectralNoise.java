package micycle.pgs.commons;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;
import java.util.SplittableRandom;

import micycle.pgs.PGS_PointSet.SpectralNoiseType;
import processing.core.PVector;

/**
 * Two-dimensional polynomial phasor simulation from Venu and Padrón-Griffe
 * (<a href="https://doi.org/10.2312/sr.20261006">EGSR 2026</a>), sections 3 and
 * 5, Figure 4 and supplemental section 1.2. Positions are fractions of the
 * periodic domain. Distances are measured in units of sqrt(area / n), so a
 * rectangular domain retains isotropic repulsion.
 */
public final class SpectralNoise {

	// Numerical integration choices for PGS. Several repulsion passes allow
	// spacing to recover between successive rotations of the flow.
	private static final double ADVECTION_STEP = 0.25;
	private static final int REPULSION_PASSES = 8;
	private static final double CENTRE_RELAXATION = 0.01;

	private final double amplitude, radius, strength, phase;
	private final Attractors pink, red;
	private final double width, height;
	private final double[] x, y, dx, dy;
	private final int cols, rows;
	private final int[] head, next;
	private final SplittableRandom random;

	public static List<PVector> simulate(Collection<PVector> points, double xMin, double yMin, double xMax, double yMax, SpectralNoiseType type, int iterations,
			long seed) {
		double blend = switch (type) {
			case BLUE -> 0;
			case PINK -> 0.5;
			case RED -> 1;
		};
		return simulate(points, xMin, yMin, xMax, yMax, blend, iterations, seed);
	}

	public static List<PVector> simulate(Collection<PVector> points, double xMin, double yMin, double xMax, double yMax, double blend, int iterations,
			long seed) {
		// Blue to pink introduces attraction alone. Pink to red additionally
		// increases advection and reduces the range of repulsion.
		double advection = Math.max(0.5, blend);
		return simulate(points, xMin, yMin, xMax, yMax, advection, 1.5 - advection, blend, iterations, seed);
	}

	public static List<PVector> simulate(Collection<PVector> points, double xMin, double yMin, double xMax, double yMax, double advection, double repulsion,
			double attraction, int iterations, long seed) {
		if (!(advection >= 0 && advection <= 1 && repulsion >= 0 && repulsion <= 1 && attraction >= 0 && attraction <= 1)) {
			throw new IllegalArgumentException("Spectral noise controls must be in [0, 1]");
		}
		double w = xMax - xMin, h = yMax - yMin;
		if (!(w > 0 && h > 0) || !Double.isFinite(w) || !Double.isFinite(h) || iterations < 0) {
			throw new IllegalArgumentException("Expected finite positive dimensions and a non-negative iteration count");
		}
		List<PVector> result = new ArrayList<>(points.size());
		if (points.isEmpty()) {
			return result;
		}
		SpectralNoise simulation = new SpectralNoise(points.size(), w, h, advection, repulsion, attraction, seed);
		for (PVector p : points) {
			if (!Float.isFinite(p.x) || !Float.isFinite(p.y)) {
				throw new IllegalArgumentException("Particle coordinates must be finite");
			}
			int i = result.size();
			simulation.x[i] = wrap((p.x - xMin) / w);
			simulation.y[i] = wrap((p.y - yMin) / h);
			result.add(p.copy());
		}
		simulation.run(iterations);
		for (int i = 0; i < result.size(); i++) {
			PVector p = result.get(i);
			p.x = (float) (xMin + simulation.x[i] * w);
			p.y = (float) (yMin + simulation.y[i] * h);
		}
		return result;
	}

	private SpectralNoise(int n, double w, double h, double advection, double repulsion, double attraction, long seed) {
		// Each knob maps 0, 0.5 and 1 to off, the lower preset value and
		// the higher preset value, respectively (paper, Fig. 4).
		amplitude = interpolate(advection, 1, 1.85);
		radius = interpolate(repulsion, 0.32, 0.87);
		strength = interpolate(repulsion, 0.49, 0.5);
		// Keep the field and attractors independent of the initial point sequence.
		random = new SplittableRandom(seed).split();
		phase = random.nextDouble(2 * Math.PI);
		// Crossfade the two Gaussian fields instead of rounding a cluster count.
		// Replay the same stream for red so both fields keep their seeded
		// centres and jitter as their contributions vary.
		double redWeight = Math.max(0, 2 * attraction - 1);
		double pinkWeight = Math.min(2 * attraction, 1 - redWeight);
		pink = pinkWeight == 0 ? null : new Attractors(random, 6, 0.18, 0.3 * pinkWeight);
		SplittableRandom redRandom = random;
		if (pink != null && redWeight > 0) {
			redRandom = new SplittableRandom(seed).split();
			redRandom.nextDouble(); // phase
		}
		red = redWeight == 0 ? null : new Attractors(redRandom, 20, 0.042, 0.35 * redWeight);
		width = Math.sqrt(n * w / h);
		height = Math.sqrt(n * h / w);
		x = new double[n];
		y = new double[n];
		dx = new double[n];
		dy = new double[n];
		// Bound grid storage even as the repulsion radius tends to zero.
		double cellSize = strength == 0 ? Double.POSITIVE_INFINITY : Math.max(0.32, radius);
		cols = Math.max(1, Math.min(n, (int) (width / cellSize)));
		rows = Math.max(1, Math.min(n, (int) (height / cellSize)));
		head = new int[cols * rows];
		next = new int[n];
	}

	private static double interpolate(double control, double middle, double end) {
		return control <= 0.5 ? 2 * control * middle : (2 - 2 * control) * middle + (2 * control - 1) * end;
	}

	private void run(int iterations) {
		if (amplitude == 0 && strength == 0 && pink == null && red == null) {
			return;
		}
		for (int t = 0; t < iterations; t++) {
			// Taper the step size over the final 30% to settle oscillations
			// caused by the fixed-length kicks in Eq. 12.
			double step = Math.min(1, (iterations - t) / (0.3 * iterations));
			if (amplitude > 0 || pink != null || red != null) {
				advect(phase + t, step);
			}
			if (strength > 0) {
				for (int s = 0; s < REPULSION_PASSES; s++) {
					repel(strength * step);
				}
			}
		}
	}

	private void advect(double angle, double step) {
		if (amplitude > 0) {
			double cos = Math.cos(angle), sin = Math.sin(angle);
			for (int i = 0; i < x.length; i++) {
				double vx = Field.sample(Field.X, x[i], y[i]);
				double vy = Field.sample(Field.Y, x[i], y[i]);
				double scale = ADVECTION_STEP * step * amplitude / Math.max(1e-12, Math.sqrt(vx * vx + vy * vy));
				dx[i] = (cos * vx - sin * vy) * scale / width;
				dy[i] = (sin * vx + cos * vy) * scale / height;
			}
		} else {
			Arrays.fill(dx, 0);
			Arrays.fill(dy, 0);
		}
		if (pink != null) {
			pink.apply(step);
		}
		if (red != null) {
			red.apply(step);
		}
		for (int i = 0; i < x.length; i++) {
			x[i] = wrap(x[i] + dx[i]);
			y[i] = wrap(y[i] + dy[i]);
		}
	}

	private static double wrap(double u) {
		double fraction = u - Math.floor(u);
		return fraction == 1 ? 0 : fraction; // rounding for tiny negative inputs
	}

	private static double delta(double u) {
		return u - Math.rint(u);
	}

	// Equations 10-13. Build linked cell lists and compute all displacements
	// before moving any particle. Visit each cell only once even on narrow grids.
	private void repel(double strength) {
		Arrays.fill(head, -1);
		Arrays.fill(dx, 0);
		Arrays.fill(dy, 0);
		int nx = Math.min(3, cols), ny = Math.min(3, rows);
		for (int i = 0; i < x.length; i++) {
			int col = (int) (x[i] * cols), row = (int) (y[i] * rows);
			// Only earlier particles are indexed, so each pair contributes once.
			for (int v = 0; v < ny; v++) {
				int base = ((row + rows - 1 + v) % rows) * cols;
				for (int u = 0; u < nx; u++) {
					int cell = base + (col + cols - 1 + u) % cols;
					for (int j = head[cell]; j >= 0; j = next[j]) {
						double rx = delta(x[i] - x[j]) * width;
						double ry = delta(y[i] - y[j]) * height;
						if (rx * rx + ry * ry < radius * radius) {
							if (rx == 0 && ry == 0) {
								// Coincident particles have no preferred direction.
								double angle = random.nextDouble(2 * Math.PI);
								rx = Math.cos(angle);
								ry = Math.sin(angle);
							}
							dx[i] += rx;
							dy[i] += ry;
							dx[j] -= rx;
							dy[j] -= ry;
						}
					}
				}
			}
			int cell = row * cols + col;
			next[i] = head[cell];
			head[cell] = i;
		}
		// Normalisation cancels the centroid's 1/count factor.
		for (int i = 0; i < x.length; i++) {
			double length = Math.sqrt(dx[i] * dx[i] + dy[i] * dy[i]);
			if (length > 0) {
				double scale = strength / length;
				x[i] = wrap(x[i] + dx[i] * scale / width);
				y[i] = wrap(y[i] + dy[i] * scale / height);
			}
		}
	}

	private final class Attractors {
		final SplittableRandom random;
		final int k;
		final double sigma, attraction;
		final double[] cx, cy, weight, sumX, sumY, mass;

		Attractors(SplittableRandom random, int k, double sigma, double attraction) {
			this.random = random;
			this.k = k;
			this.sigma = sigma;
			this.attraction = attraction;
			cx = new double[k];
			cy = new double[k];
			weight = new double[k];
			sumX = new double[k];
			sumY = new double[k];
			mass = new double[k];
			for (int j = 0; j < k; j++) {
				cx[j] = random.nextDouble();
				cy[j] = random.nextDouble();
			}
		}

		void apply(double step) {
			Arrays.fill(sumX, 0);
			Arrays.fill(sumY, 0);
			Arrays.fill(mass, 0);
			double variance = sigma * sigma * x.length;
			// Scale the pull in nominal spacings, avoiding collapse as n grows.
			// Use the attraction coefficient as the standard deviation of eta.
			double pull = 1.5 * attraction / Math.sqrt(x.length);
			double jitter = attraction * step;
			for (int i = 0; i < x.length; i++) {
				dx[i] += random.nextGaussian() * jitter / width;
				dy[i] += random.nextGaussian() * jitter / height;
				double min = Double.POSITIVE_INFINITY;
				for (int j = 0; j < k; j++) {
					double rx = delta(cx[j] - x[i]) * width;
					double ry = delta(cy[j] - y[i]) * height;
					weight[j] = rx * rx + ry * ry;
					min = Math.min(min, weight[j]);
				}
				// Subtract the minimum squared distance to avoid underflow
				// in the normalised Gaussian weights (supplement, Eq. 3).
				double total = 0;
				for (int j = 0; j < k; j++) {
					weight[j] = Math.exp((min - weight[j]) / (2 * variance));
					total += weight[j];
				}
				for (int j = 0; j < k; j++) {
					double a = weight[j] / total;
					double rx = a * delta(cx[j] - x[i]);
					double ry = a * delta(cy[j] - y[i]);
					dx[i] += pull * rx;
					dy[i] += pull * ry;
					sumX[j] -= rx;
					sumY[j] -= ry;
					mass[j] += a;
				}
			}
			// The paper leaves the centre update unspecified. Relax each
			// towards its local weighted centroid using the same assignments.
			for (int j = 0; j < k; j++) {
				if (mass[j] > 0) {
					cx[j] = wrap(cx[j] + CENTRE_RELAXATION * sumX[j] / mass[j]);
					cy[j] = wrap(cy[j] + CENTRE_RELAXATION * sumY[j] / mass[j]);
				}
			}
		}
	}

	// A uniform rotation commutes with Gaussian filtering. Cache the spatial
	// field once, bilinearly sample it, then rotate by t and renormalise.
	private static final class Field {
		static final int SIZE = 128;
		static final double[] X = new double[SIZE * SIZE], Y = new double[SIZE * SIZE];

		static {
			// Eq. 7 with the first 20 primes in increasing total degree.
			// The constant term is absorbed into the initial phase.
			int[] primes = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71 };
			for (int i = 0; i < X.length; i++) {
				double x = (i % SIZE) / (double) SIZE - 0.5;
				double y = (i / SIZE) / (double) SIZE - 0.5;
				double phase = 0;
				int k = 0;
				for (int d = 1; d <= 5; d++) {
					for (int m = 0; m <= d; m++) {
						phase += primes[k++] * Math.pow(x, m) * Math.pow(y, d - m);
					}
				}
				X[i] = Math.cos(phase);
				Y[i] = Math.sin(phase);
			}
			smooth(X);
			smooth(Y);
		}

		// Separable three-tap Gaussian, with periodic boundaries.
		private static void smooth(double[] field) {
			double[] tmp = new double[field.length];
			for (int i = 0; i < field.length; i++) {
				int col = i % SIZE;
				int left = col == 0 ? i + SIZE - 1 : i - 1;
				int right = col == SIZE - 1 ? i - SIZE + 1 : i + 1;
				tmp[i] = (field[left] + 2 * field[i] + field[right]) / 4;
			}
			for (int i = 0; i < field.length; i++) {
				field[i] = (tmp[(i + field.length - SIZE) % field.length] + 2 * tmp[i] + tmp[(i + SIZE) % field.length]) / 4;
			}
		}

		static double sample(double[] field, double x, double y) {
			double u = x * SIZE, v = y * SIZE;
			int col = (int) u, row = (int) v;
			int left = row * SIZE + col, right = row * SIZE + (col + 1) % SIZE;
			double a = u - col, b = v - row;
			double top = (1 - a) * field[left] + a * field[right];
			double bottom = (1 - a) * field[(left + SIZE) % field.length] + a * field[(right + SIZE) % field.length];
			return top + b * (bottom - top);
		}
	}
}
