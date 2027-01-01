package micycle.pgs.commons;

import java.util.Arrays;
import java.util.Comparator;
import java.util.concurrent.ThreadLocalRandom;

import org.apache.commons.math3.exception.TooManyEvaluationsException;
import org.apache.commons.math3.optim.InitialGuess;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.nonlinear.scalar.ObjectiveFunction;
import org.apache.commons.math3.optim.nonlinear.scalar.noderiv.NelderMeadSimplex;
import org.apache.commons.math3.optim.nonlinear.scalar.noderiv.SimplexOptimizer;
import org.locationtech.jts.algorithm.construct.MaximumInscribedCircle;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateSequence;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;

import net.jafama.FastMath;
import net.metaopt.swarm.FitnessFunction;
import net.metaopt.swarm.pso.Particle;
import net.metaopt.swarm.pso.Swarm;

/**
 * Finds an approximate maximum-area rectangle of arbitrary orientation
 * inscribed in a polygon using particle swarm optimisation and Nelder-Mead
 * refinement.
 *
 * <p>
 * The search operates in four dimensions:
 *
 * <pre>
 * [centreX, centreY, logAspectRatio, angle]
 * </pre>
 *
 * For each candidate, the maximum feasible rectangle scale is determined using
 * a bounded binary search. This eliminates one optimisation dimension and
 * provides meaningful fitness values for interior candidate centres.
 *
 * <p>
 * Supports concave polygons and polygons containing holes. Boundary contact is
 * permitted.
 *
 * @author Michael Carleton
 */
public class MaximumInscribedRectangle {

	private static final int DIMENSIONS = 4;

	private static final int SWARM_SIZE = 256;
	private static final int MAX_GENERATIONS = 256;
	private static final int STAGNATION_LIMIT = 32;

	private static final int MAX_REFINEMENT_EVALUATIONS = 500;

	private static final double RELATIVE_TOLERANCE = 1e-7;
	private static final double QUARTER_PI = Math.PI / 4;
	private static final double LOG_2 = Math.log(2);

	private final Polygon polygon;
	private final Swarm swarm;
	private final RectangleFitness fitnessFunction;

	private final double[] initialCandidate;
	private final double maxLogAspect;

	/**
	 * Creates a maximum inscribed rectangle solver.
	 *
	 * @param polygon a valid, non-empty polygon with positive area
	 */
	public MaximumInscribedRectangle(Polygon polygon) {
		if (polygon == null || polygon.isEmpty() || !(polygon.getArea() > 0)) {
			throw new IllegalArgumentException("Polygon must be non-empty and have positive area.");
		}

		this.polygon = polygon;

		/*
		 * An axis-aligned rectangular polygon is already its own maximum inscribed
		 * rectangle.
		 */
		if (polygon.isRectangle()) {
			swarm = null;
			fitnessFunction = null;
			initialCandidate = null;
			maxLogAspect = 0;
			return;
		}

		final Envelope e = polygon.getEnvelopeInternal();

		final double width = e.getWidth();
		final double height = e.getHeight();
		final double diagonal = Math.hypot(width, height);

		/*
		 * Use a geometry-relative tolerance for the maximum inscribed circle.
		 */
		final double tolerance = Math.min(width, height) * 0.001;

		final MaximumInscribedCircle mic = new MaximumInscribedCircle(polygon, tolerance);

		final Coordinate centre = mic.getCenter().getCoordinate();
		final double radius = mic.getRadiusLine().getLength();

		if (!(radius > 0)) {
			throw new IllegalArgumentException("Unable to determine a positive inscribed circle radius.");
		}

		/*
		 * The maximum inscribed circle provides a feasible square of area 2r².
		 *
		 * No rectangle edge can exceed the envelope diagonal D.
		 *
		 * Therefore a potentially optimal rectangle cannot have an aspect ratio greater
		 * than D² / (2r²).
		 *
		 * Calculate in logarithmic space to avoid squaring large values.
		 */
		maxLogAspect = Math.max(LOG_2, 2 * (Math.log(diagonal) - Math.log(radius)) - LOG_2);

		/*
		 * logAspectRatio = 0 corresponds to a square.
		 */
		initialCandidate = new double[] { centre.x, centre.y, 0, 0 };
		fitnessFunction = new RectangleFitness(polygon, maxLogAspect);

		swarm = new ParallelSwarm(SWARM_SIZE, new RectangleCandidate(), fitnessFunction);
		swarm.setMinPosition(new double[] { e.getMinX(), e.getMinY(), -maxLogAspect, -QUARTER_PI });
		swarm.setMaxPosition(new double[] { e.getMaxX(), e.getMaxY(), maxLogAspect, QUARTER_PI });
		swarm.init();

		initializeSwarm(e, centre, radius);
	}

	/**
	 * Initializes the population using a mixture of local exploration around the
	 * inscribed circle, envelope-derived candidates and global exploration.
	 */
	private void initializeSwarm(Envelope e, Coordinate centre, double radius) {

		final ThreadLocalRandom random = ThreadLocalRandom.current();

		final Particle[] particles = swarm.getParticles();

		final double minX = e.getMinX();
		final double minY = e.getMinY();

		final double width = e.getWidth();
		final double height = e.getHeight();

		final double envelopeAspect = clamp(Math.log(width) - Math.log(height), -maxLogAspect, maxLogAspect);

		/*
		 * Include promising deterministic candidates before introducing random
		 * exploration.
		 */
		setParticle(particles[0], initialCandidate.clone());

		setParticle(particles[1], new double[] { centre.x, centre.y, envelopeAspect, 0 });

		setParticle(particles[2], new double[] { minX + width * 0.5, minY + height * 0.5, envelopeAspect, 0 });

		setParticle(particles[3], new double[] { centre.x, centre.y, 0, QUARTER_PI });

		final int localCount = particles.length / 3;
		final int envelopeCount = 2 * particles.length / 3;

		for (int i = 4; i < particles.length; i++) {
			final double[] p = new double[DIMENSIONS];

			if (i < localCount) {
				/*
				 * Sample centres inside the maximum inscribed circle. Using sqrt(U) produces
				 * approximately uniform sampling by area.
				 */
				final double angle = random.nextDouble() * Math.PI * 2;
				final double distance = radius * Math.sqrt(random.nextDouble()) * 0.95;

				p[0] = centre.x + distance * FastMath.cos(angle);
				p[1] = centre.y + distance * FastMath.sin(angle);

				/*
				 * Concentrate some particles around moderate aspect ratios while retaining
				 * orientation diversity.
				 */
				final double range = Math.min(maxLogAspect, 2.0);

				p[2] = random.nextDouble(-range, range);
				p[3] = random.nextDouble(-QUARTER_PI, QUARTER_PI);

			} else if (i < envelopeCount) {
				/*
				 * Explore shapes with aspect ratios similar to the input envelope.
				 */
				p[0] = minX + random.nextDouble() * width;
				p[1] = minY + random.nextDouble() * height;

				p[2] = clamp(envelopeAspect + random.nextDouble(-1.0, 1.0), -maxLogAspect, maxLogAspect);

				p[3] = (i & 3) == 0 ? 0 : random.nextDouble(-QUARTER_PI, QUARTER_PI);

			} else {
				/*
				 * Unrestricted global exploration.
				 */
				p[0] = minX + random.nextDouble() * width;
				p[1] = minY + random.nextDouble() * height;

				p[2] = random.nextDouble(-maxLogAspect, maxLogAspect);
				p[3] = random.nextDouble(-QUARTER_PI, QUARTER_PI);
			}

			setParticle(particles[i], p);
		}
	}

	private static void setParticle(Particle particle, double[] position) {
		particle.setPosition(position);
		particle.setVelocity(new double[DIMENSIONS]);
		particle.setBestPosition(position.clone());
	}

	/**
	 * Computes an approximate maximum-area inscribed rectangle.
	 *
	 * @return an inscribed rectangle
	 */
	public Polygon computeMIR() {
		if (swarm == null) {
			return (Polygon) polygon.copy();
		}

		final BestCandidate best = new BestCandidate();

		fitnessFunction.evaluate(initialCandidate, best);

		if (best.position == null) {
			throw new IllegalStateException("Unable to construct an initial inscribed rectangle.");
		}

		evolveSwarm();

		final double[] swarmBest = swarm.getBestPosition();

		if (swarmBest != null) {
			fitnessFunction.evaluate(swarmBest, best);
		}

		refineCandidate(best);

		return fitnessFunction.createRectangle(best.position, best.scale);
	}

	/**
	 * Evolves the swarm until the best solution stops improving significantly.
	 */
	private void evolveSwarm() {
		int stagnantGenerations = 0;
		double previousBest = 0;

		for (int generation = 0; generation < MAX_GENERATIONS; generation++) {
			swarm.evolve();

			final double fitness = swarm.getBestFitness();

			if (fitness > previousBest * (1 + RELATIVE_TOLERANCE)) {
				previousBest = fitness;
				stagnantGenerations = 0;
			} else if (++stagnantGenerations >= STAGNATION_LIMIT) {
				break;
			}
		}
	}

	/**
	 * Refines the candidate using a scale-aware four-dimensional Nelder-Mead
	 * simplex.
	 */
	private void refineCandidate(BestCandidate best) {
		final double[] start = best.position.clone();

		final double ratio = FastMath.exp(-Math.abs(start[2]));

		final double translationStep = best.scale * ratio * 0.05;
		final double angularStep = 0.04 * ratio;

		final double[][] simplex = new double[DIMENSIONS + 1][DIMENSIONS];

		simplex[1][0] = translationStep;
		simplex[2][1] = translationStep;

		simplex[3][2] = start[2] > 0 ? -0.04 : 0.04;
		simplex[4][3] = start[3] > 0 ? -angularStep : angularStep;

		final SimplexOptimizer optimizer = new SimplexOptimizer(1e-10, best.area * 1e-12);

		try {
			optimizer.optimize(new MaxEval(MAX_REFINEMENT_EVALUATIONS), new ObjectiveFunction(point -> fitnessFunction.evaluate(point, best)),
					GoalType.MAXIMIZE, new InitialGuess(start), new NelderMeadSimplex(simplex));
		} catch (TooManyEvaluationsException ignored) {
			// Improvements have already been recorded.
		}
	}

	private static double clamp(double value, double min, double max) {
		return Math.max(min, Math.min(max, value));
	}

	/**
	 * Stores the strongest feasible solution encountered during high-precision
	 * evaluation and local optimisation.
	 *
	 * Not shared between parallel swarm workers.
	 */
	private static final class BestCandidate {

		private final Workspace workspace = new Workspace();
		private double[] position;
		private double scale;
		private double area;

		void update(double[] candidate, double scale, double area) {
			if (area > this.area) {
				if (position == null) {
					position = new double[DIMENSIONS];
				}

				System.arraycopy(candidate, 0, position, 0, DIMENSIONS);

				this.scale = scale;
				this.area = area;
			}
		}
	}

	/**
	 * Evaluates rectangle candidates analytically using the minimum anisotropic
	 * Chebyshev distance to the polygon boundary.
	 *
	 * No JTS rectangle construction or containment predicates are performed during
	 * fitness evaluation.
	 */
	private static final class RectangleFitness extends FitnessFunction {

		private final IndexedPointInAreaLocator locator;
		private final PreparedGeometry geometry;
		private final GeometryFactory factory;

		private final BoundaryIndex boundary;

		private final double minX;
		private final double maxX;
		private final double minY;
		private final double maxY;

		private final double polygonArea;
		private final double maxLogAspect;

		RectangleFitness(Polygon polygon, double maxLogAspect) {
			this.maxLogAspect = maxLogAspect;

			factory = polygon.getFactory();
			geometry = PreparedGeometryFactory.prepare(polygon);
			locator = new IndexedPointInAreaLocator(polygon);

			boundary = new BoundaryIndex(polygon);

			final Envelope e = polygon.getEnvelopeInternal();

			minX = e.getMinX();
			maxX = e.getMaxX();
			minY = e.getMinY();
			maxY = e.getMaxY();

			polygonArea = polygon.getArea();
		}

		@Override
		public double evaluate(Particle particle) {
			// Each particle is evaluated once per generation, so its workspace is exclusive.
			final RectangleCandidate candidate = (RectangleCandidate) particle;
			final double fitness = evaluate(candidate.getPosition(), null, candidate.workspace);
			candidate.setFitness(fitness, isMaximize());
			return fitness;
		}

		@Override
		public double evaluate(double[] p) {
			return evaluate(p, null, new Workspace());
		}

		double evaluate(double[] p, BestCandidate best) {
			return evaluate(p, best, best.workspace);
		}

		private double evaluate(double[] p, BestCandidate best, Workspace ws) {
			final double x = p[0];
			final double y = p[1];
			final double logAspect = p[2];
			final double angle = p[3];

			// Reject invalid candidates.
			if (!(x > minX && x < maxX && y > minY && y < maxY && Math.abs(logAspect) <= maxLogAspect && Double.isFinite(angle))) {
				return 0;
			}

			ws.centre.x = x;
			ws.centre.y = y;

			// The centre of a positive-area inscribed rectangle must be interior.
			if (locator.locate(ws.centre) != Location.INTERIOR) {
				return 0;
			}

			ws.prepare(x, y, logAspect, angle);

			// Maximum possible scale allowed by the polygon envelope.
			final double dx = Math.min(x - minX, maxX - x);
			final double dy = Math.min(y - minY, maxY - y);

			double scale = Math.min(dx / ws.extentX, dy / ws.extentY);

			// Maximum possible scale allowed by polygon area.
			scale = Math.min(scale, Math.sqrt(polygonArea / ws.areaFactor));

			if (!(scale > 0 && Double.isFinite(scale))) {
				return 0;
			}

			/*
			 * Direct analytical boundary query.
			 *
			 * Replaces the entire iterative JTS containment search.
			 */
			scale = boundary.maximumScale(ws, scale);

			if (!(scale > 0)) {
				return 0;
			}

			final double area = ws.areaFactor * scale * scale;

			if (best != null) {
				best.update(p, scale, area);
			}

			return area;
		}

		/**
		 * Constructs and verifies the final solution.
		 *
		 * JTS containment is only required here, rather than during every fitness
		 * evaluation.
		 */
		Polygon createRectangle(double[] p, double scale) {
			final Workspace ws = new Workspace();

			ws.prepare(p[0], p[1], p[2], p[3]);

			Polygon rectangle = buildRectangle(ws, scale);

			if (isFeasible(rectangle)) {
				return rectangle;
			}

			/*
			 * Compensate for floating-point errors at boundary contacts.
			 */
			rectangle = buildRectangle(ws, scale * (1 - 1e-12));

			if (isFeasible(rectangle)) {
				return rectangle;
			}

			/*
			 * Numerical fallback. Only executed for the final result.
			 */
			double lower = 0;
			double upper = scale;

			Polygon feasible = null;

			for (int i = 0; i < 50; i++) {
				final double mid = lower + (upper - lower) * 0.5;

				rectangle = buildRectangle(ws, mid);

				if (isFeasible(rectangle)) {
					lower = mid;
					feasible = rectangle;
				} else {
					upper = mid;
				}
			}

			if (feasible == null) {
				throw new IllegalStateException("Unable to construct a feasible rectangle.");
			}

			return feasible;
		}

		private boolean isFeasible(Polygon rectangle) {
			return rectangle.getArea() > 0 && rectangle.isValid() && geometry.covers(rectangle);
		}

		private Polygon buildRectangle(Workspace ws, double scale) {
			final double ux = ws.ux * scale;
			final double uy = ws.uy * scale;
			final double vx = ws.vx * scale;
			final double vy = ws.vy * scale;

			final double x = ws.x;
			final double y = ws.y;

			return factory.createPolygon(new Coordinate[] { new Coordinate(x - ux - vx, y - uy - vy), new Coordinate(x + ux - vx, y + uy - vy),
					new Coordinate(x + ux + vx, y + uy + vy), new Coordinate(x - ux + vx, y - uy + vy), new Coordinate(x - ux - vx, y - uy - vy) });
		}
	}

	/**
	 * Reusable storage for candidate-specific calculations.
	 */
	private static final class Workspace {

		private final Coordinate centre = new Coordinate();

		private double x;
		private double y;

		// Normalized rectangle half-edge vectors.
		private double ux;
		private double uy;
		private double vx;
		private double vy;

		// World-to-normalized-rectangle transformation.
		private double m00;
		private double m01;
		private double m10;
		private double m11;

		// Axis-aligned half-extents at unit scale.
		private double extentX;
		private double extentY;

		private double areaFactor;

		void prepare(double x, double y, double logAspect, double angle) {

			this.x = x;
			this.y = y;

			final double ratio = FastMath.exp(-Math.abs(logAspect));

			final double halfWidth = logAspect >= 0 ? 1 : ratio;
			final double halfHeight = logAspect >= 0 ? ratio : 1;

			final double cos = FastMath.cos(angle);
			final double sin = FastMath.sin(angle);

			ux = halfWidth * cos;
			uy = halfWidth * sin;

			vx = -halfHeight * sin;
			vy = halfHeight * cos;

			/*
			 * Inverse transformation mapping world-space coordinates into a normalized,
			 * axis-aligned square.
			 */
			m00 = cos / halfWidth;
			m01 = sin / halfWidth;

			m10 = -sin / halfHeight;
			m11 = cos / halfHeight;

			extentX = Math.abs(ux) + Math.abs(vx);
			extentY = Math.abs(uy) + Math.abs(vy);

			areaFactor = 4 * ratio;
		}
	}

	/**
	 * Immutable bounding volume hierarchy over polygon boundary segments.
	 *
	 * Supports parallel, allocation-free maximum-scale queries.
	 */
	private static final class BoundaryIndex {

		private static final int LEAF_SIZE = 8;

		private static final Comparator<Edge> SORT_X = Comparator.comparingDouble(e -> e.x0 + e.x1);
		private static final Comparator<Edge> SORT_Y = Comparator.comparingDouble(e -> e.y0 + e.y1);

		private final Edge[] edges;
		private final Node root;

		BoundaryIndex(Polygon polygon) {
			int count = polygon.getExteriorRing().getNumPoints() - 1;

			for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
				count += polygon.getInteriorRingN(i).getNumPoints() - 1;
			}

			final Edge[] segments = new Edge[count];

			int index = appendEdges(polygon.getExteriorRing(), segments, 0);

			for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
				index = appendEdges(polygon.getInteriorRingN(i), segments, index);
			}

			if (index == 0) {
				throw new IllegalArgumentException("Polygon contains no non-degenerate boundary segments.");
			}

			edges = index == count ? segments : Arrays.copyOf(segments, index);

			root = build(0, edges.length);
		}

		private static int appendEdges(LineString ring, Edge[] edges, int index) {

			final CoordinateSequence seq = ring.getCoordinateSequence();

			double x0 = seq.getX(0);
			double y0 = seq.getY(0);

			for (int i = 1; i < seq.size(); i++) {
				final double x1 = seq.getX(i);
				final double y1 = seq.getY(i);

				if (x0 != x1 || y0 != y1) {
					edges[index++] = new Edge(x0, y0, x1, y1);
				}

				x0 = x1;
				y0 = y1;
			}

			return index;
		}

		/**
		 * Recursively partitions segments along the longest spatial axis.
		 */
		private Node build(int start, int end) {
			final Node node = new Node();

			node.start = start;
			node.end = end;

			for (int i = start; i < end; i++) {
				final Edge e = edges[i];

				node.minX = Math.min(node.minX, e.minX);
				node.minY = Math.min(node.minY, e.minY);

				node.maxX = Math.max(node.maxX, e.maxX);
				node.maxY = Math.max(node.maxY, e.maxY);
			}

			if (end - start > LEAF_SIZE) {
				final double width = node.maxX - node.minX;
				final double height = node.maxY - node.minY;

				Arrays.sort(edges, start, end, width >= height ? SORT_X : SORT_Y);

				final int mid = (start + end) >>> 1;

				node.left = build(start, mid);
				node.right = build(mid, end);
			}

			return node;
		}

		/**
		 * Determines the maximum rectangle scale without constructing intermediate
		 * geometries.
		 */
		double maximumScale(Workspace ws, double upper) {
			return query(root, ws, upper);
		}

		/**
		 * Traverses the BVH, visiting nearer nodes first to improve pruning.
		 */
		private double query(Node node, Workspace ws, double best) {
			final double dx = Math.max(node.minX - ws.x, ws.x - node.maxX);

			final double dy = Math.max(node.minY - ws.y, ws.y - node.maxY);

			/*
			 * If the node lies outside the current rectangle's envelope, none of its
			 * segments can reduce the maximum feasible scale.
			 */
			if (dx >= best * ws.extentX || dy >= best * ws.extentY) {
				return best;
			}

			if (node.left == null) {
				return queryLeaf(node, ws, best);
			}

			final Node left = node.left;
			final Node right = node.right;

			/*
			 * Visit the nearer child first. Finding a small scale early allows more
			 * aggressive pruning of the remaining tree.
			 */
			final double leftDistance = distanceSquared(left, ws.x, ws.y);
			final double rightDistance = distanceSquared(right, ws.x, ws.y);

			if (leftDistance < rightDistance) {
				best = query(left, ws, best);
				best = query(right, ws, best);
			} else {
				best = query(right, ws, best);
				best = query(left, ws, best);
			}

			return best;
		}

		/**
		 * Evaluates individual boundary segments analytically.
		 */
		private double queryLeaf(Node node, Workspace ws, double best) {
			final double x = ws.x;
			final double y = ws.y;

			final double m00 = ws.m00;
			final double m01 = ws.m01;
			final double m10 = ws.m10;
			final double m11 = ws.m11;

			double ex = best * ws.extentX;
			double ey = best * ws.extentY;

			for (int i = node.start; i < node.end; i++) {
				final Edge e = edges[i];

				/*
				 * Cheap world-space envelope rejection.
				 */
				if (e.minX - x >= ex || x - e.maxX >= ex || e.minY - y >= ey || y - e.maxY >= ey) {
					continue;
				}

				final double rx = e.x0 - x;
				final double ry = e.y0 - y;

				/*
				 * Transform the segment into normalized rectangle space.
				 */
				final double ax = m00 * rx + m01 * ry;
				final double dx = m00 * e.dx + m01 * e.dy;
				final double bx = ax + dx;

				/*
				 * Reject segments lying entirely outside the current normalized square along
				 * the first axis.
				 */
				if ((ax >= best && bx >= best) || (ax <= -best && bx <= -best)) {
					continue;
				}

				final double ay = m10 * rx + m11 * ry;
				final double dy = m10 * e.dx + m11 * e.dy;
				final double by = ay + dy;

				/*
				 * Reject along the second axis.
				 */
				if ((ay >= best && by >= best) || (ay <= -best && by <= -best)) {
					continue;
				}

				/*
				 * Distance from the origin to the interval projections.
				 */
				final double gapX = Math.max(Math.min(ax, bx), -Math.max(ax, bx));
				final double gapY = Math.max(Math.min(ay, by), -Math.max(ay, by));

				/*
				 * Chebyshev distance to the supporting line.
				 *
				 * |cross(A, B)| / (|dx| + |dy|)
				 *
				 * Since B = A + D, cross(A, B) = cross(A, D).
				 */
				final double denominator = Math.abs(dx) + Math.abs(dy);
				final double lineDistance = denominator > 0 ? Math.abs(ax * dy - ay * dx) / denominator : 0;

				/*
				 * Exact minimum Chebyshev distance to the finite segment in real arithmetic.
				 */
				final double distance = Math.max(lineDistance, Math.max(gapX, gapY));

				if (distance < best) {
					best = distance;

					if (best <= 0) {
						return 0;
					}

					/*
					 * Tighten the remaining segment rejection bounds.
					 */
					ex = best * ws.extentX;
					ey = best * ws.extentY;
				}
			}

			return best;
		}

		/**
		 * Squared Euclidean distance from a point to a node envelope. Used only for
		 * traversal ordering.
		 */
		private static double distanceSquared(Node node, double x, double y) {
			final double dx = Math.max(0, Math.max(node.minX - x, x - node.maxX));
			final double dy = Math.max(0, Math.max(node.minY - y, y - node.maxY));

			return dx * dx + dy * dy;
		}

		private static final class Edge {

			final double x0;
			final double y0;
			final double x1;
			final double y1;

			final double dx;
			final double dy;

			final double minX;
			final double minY;
			final double maxX;
			final double maxY;

			Edge(double x0, double y0, double x1, double y1) {
				this.x0 = x0;
				this.y0 = y0;
				this.x1 = x1;
				this.y1 = y1;

				dx = x1 - x0;
				dy = y1 - y0;

				minX = Math.min(x0, x1);
				minY = Math.min(y0, y1);
				maxX = Math.max(x0, x1);
				maxY = Math.max(y0, y1);
			}
		}

		private static final class Node {

			double minX = Double.POSITIVE_INFINITY;
			double minY = Double.POSITIVE_INFINITY;

			double maxX = Double.NEGATIVE_INFINITY;
			double maxY = Double.NEGATIVE_INFINITY;

			int start;
			int end;

			Node left;
			Node right;
		}
	}

	/**
	 * Four-dimensional particle.
	 */
	private static final class RectangleCandidate extends Particle {

		private final Workspace workspace = new Workspace();

		RectangleCandidate() {
			super(DIMENSIONS);
		}

		@Override
		public Object selfFactory() {
			return new RectangleCandidate();
		}
	}
}
