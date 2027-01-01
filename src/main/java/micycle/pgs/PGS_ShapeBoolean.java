package micycle.pgs;

import static micycle.pgs.PGS_Conversion.fromPShape;
import static micycle.pgs.PGS_Conversion.toPShape;

import java.util.Arrays;
import java.util.Collection;
import java.util.List;
import java.util.Objects;
import java.util.stream.Collectors;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.PrecisionModel;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.geom.util.GeometryFixer;
import org.locationtech.jts.geom.util.LinearComponentExtracter;
import org.locationtech.jts.noding.Noder;
import org.locationtech.jts.noding.SegmentString;
import org.locationtech.jts.noding.SegmentStringDissolver;
import org.locationtech.jts.noding.SegmentStringUtil;
import org.locationtech.jts.noding.snapround.SnapRoundingNoder;
import org.locationtech.jts.operation.overlay.OverlayOp;
import org.locationtech.jts.operation.overlayng.CoverageUnion;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.polygonize.Polygonizer;
import org.locationtech.jts.operation.union.UnaryUnionOp;
import org.locationtech.jts.util.GeometricShapeFactory;

import com.github.micycle1.geoblitz.CircleUnion;

import micycle.pgs.commons.FastOverlapRegions;
import micycle.pgs.commons.Nullable;
import micycle.pgs.commons.OcclusionSubtract;
import processing.core.PConstants;
import processing.core.PShape;
import processing.core.PVector;

/**
 * Boolean set-operations for 2D shapes.
 *
 * @author Michael Carleton
 *
 */
public final class PGS_ShapeBoolean {

	private PGS_ShapeBoolean() {
	}

	/**
	 * Calculates the intersection of two shapes, producing a new shape representing
	 * the shared area.
	 * <p>
	 * When intersecting a polygon with a path or linestring, the method will trim
	 * the path to the polygon's boundaries.
	 * <p>
	 * Note: When intersecting a mesh-like shape with a polygon, the remaining
	 * intersecting parts of individual faces will be collapsed into a single area.
	 * To preserve individual faces during intersection, use
	 * {@link #intersectMesh(PShape, PShape) intersectMesh()}.
	 *
	 * @param a The first shape to be intersected.
	 * @param b The second shape to intersect with the first.
	 * @return A new shape representing the area of intersection between the two
	 *         input shapes. The resulting shape retains the style of the first
	 *         input shape, 'a'.
	 */
	public static PShape intersect(final PShape a, final PShape b) {
		Geometry shapeA = fromPShape(a);
		Geometry result = OverlayNG.overlay(shapeA, fromPShape(b), OverlayNG.INTERSECTION);
		result.setUserData(shapeA.getUserData()); // preserve shape style (if any)
		return toPShape(result);
	}

	/**
	 * Calculates the intersection of all provided shapes, producing a new shape
	 * representing the area shared by every input.
	 * <p>
	 * This is equivalent to {@code shapes[0] ∩ shapes[1] ∩ ...}.
	 *
	 * @param shapes the shapes to intersect (must contain at least 2 shapes)
	 * @return a new shape representing the intersection of all inputs; retains the
	 *         style of {@code shapes[0]}
	 * @throws IllegalArgumentException if fewer than 2 shapes are provided
	 * @since 2.2
	 */
	public static PShape intersect(final PShape... shapes) {
		if (shapes == null || shapes.length < 2) {
			throw new IllegalArgumentException("intersect requires at least 2 shapes");
		}
		PShape out = shapes[0];
		for (int i = 1; i < shapes.length; i++) {
			out = intersect(out, shapes[i]);
		}
		return out;
	}

	/**
	 * Performs an intersection operation between a mesh-like shape (a polygonal
	 * coverage) and a polygonal area, while preserving the individual features of
	 * the mesh during the operation.
	 * <p>
	 * When a mesh-like shape or polygonal coverage is intersected with a polygon
	 * using the general {@link #intersect(PShape, PShape) intersect(a, b)} method,
	 * the result is a single polygon that consists of the unified or dissolved area
	 * of all intersecting mesh faces. Depending on the requirements of your task,
	 * this behavior may not be optimal. The current method addresses this issue by
	 * preserving the individual intersections of each mesh face.
	 * <p>
	 * This method performs faster than invoking the
	 * {@link #intersect(PShape, PShape) intersect(a, b)} method repeatedly for
	 * every face of a mesh-like shape <code>a</code> against an area
	 * <code>b</code>.
	 *
	 * @param mesh A mesh-like GROUP shape that will be intersected with the
	 *             polygonal area.
	 * @param area A polygonal shape with which the mesh will be intersected.
	 * @return A GROUP shape where each child shape represents the intersection of
	 *         one mesh face with the area. Faces that don't overlap the area are
	 *         omitted; if only one face remains, it is returned directly (rather
	 *         than in a GROUP).
	 * @since 1.3.0
	 */
	public static PShape intersectMesh(final PShape mesh, final PShape area) {
		final Geometry areaGeometry = fromPShape(area);
		final Envelope areaEnvelope = areaGeometry.getEnvelopeInternal();
		final PreparedGeometry preparedArea = PreparedGeometryFactory.prepare(areaGeometry);
		final PrecisionModel pm = areaGeometry.getPrecisionModel();

		List<Geometry> intersections = PGS_Conversion.getChildren(mesh).parallelStream().map(child -> {
			Geometry face = PGS_Conversion.fromPShape(child);

			// Skip faces whose envelopes don't intersect the area.
			if (!areaEnvelope.intersects(face.getEnvelopeInternal())) {
				return null;
			}

			/*
			 * Avoid overlay for fully contained faces, but apply the same precision model
			 * as OverlayNG to preserve shared vertex coordinates (i.e. conformity).
			 */
			if (preparedArea.containsProperly(face)) {
				return PGS.makePrecise(face);
			}

			if (preparedArea.intersects(face)) {
				Geometry intersection = OverlayNG.overlay(face, areaGeometry, OverlayNG.INTERSECTION, pm);

				// Keep areas only (edges that merely touch the area produce lines/points).
				List<Polygon> polygons = PGS.extractPolygons(intersection);
				polygons.removeIf(Polygon::isEmpty);
				if (!polygons.isEmpty()) {
					intersection = intersection.getFactory().buildGeometry(polygons);
					intersection.setUserData(face.getUserData());
					return intersection;
				}
			}

			return null;
		}).filter(Objects::nonNull).collect(Collectors.toList());

		return PGS_Conversion.toPShape(intersections);
	}

	/**
	 * Combines two shapes into a single new shape, representing the total area of
	 * both input shapes.
	 * <p>
	 * This method performs a geometric union operation, "gluing" the two input
	 * shapes together to create a new shape that encompasses the combined area of
	 * both inputs. If the input shapes overlap, the overlapping area is included
	 * only once in the resulting shape.
	 *
	 * @param a The first shape to be unified.
	 * @param b The second shape to be unified with the first.
	 * @return A new PShape representing the union of the two input shapes. The
	 *         resulting shape retains the style of the first input shape, 'a'.
	 * @see #union(PShape...) For union operations on multiple shapes.
	 */
	public static PShape union(final PShape a, final PShape b) {
		Geometry shapeA = fromPShape(a);
		Geometry result = OverlayNG.overlay(shapeA, fromPShape(b), OverlayNG.UNION);
		result.setUserData(shapeA.getUserData()); // preserve shape style (if any)
		return toPShape(result);
	}

	/**
	 * Performs a geometric union operation on a collection of shapes, merging them
	 * into a new shape that represents the total area of all the input shapes.
	 * Overlapping areas among the shapes are included only once in the resulting
	 * shape.
	 *
	 * @param shapes A list of PShapes to be unified.
	 * @return A new PShape object representing the union of the input shapes.
	 * @see #union(PShape, PShape) For a union operation on two shapes.
	 * @see #union(PShape...) For union operations on a variable number of shapes.
	 */
	public static PShape union(final Collection<PShape> shapes) {
		try {
			return toPShape(UnaryUnionOp.union(shapes.stream().map(s -> fromPShape(s)).toList()));
		} catch (Exception e) {
			return toPShape(UnaryUnionOp.union(shapes.stream().map(s -> GeometryFixer.fix(fromPShape(s))).toList()));
		}
	}

	/**
	 * Performs a geometric union operation on a variable number of shapes, merging
	 * them into a new shape that encompasses the total area of all input shapes.
	 * Overlapping areas among the shapes are included only once in the resulting
	 * shape.
	 *
	 * @param shapes A variable number of PShape instances to be unified.
	 * @return A new PShape object representing the union of the input shapes.
	 * @see #union(PShape, PShape) For a union operation on two shapes.
	 * @see #union(PShape...) For a union operation on a list of shapes.
	 */
	public static PShape union(PShape... shapes) {
		return union(Arrays.asList(shapes));
	}

	/**
	 * Performs a specialised union of circles represented by center/radius vectors.
	 * <p>
	 * This method is optimised for circular inputs and is typically much faster
	 * than constructing circle {@code PShape}s and passing them through the
	 * general-purpose {@link #union(Collection) union()} method. Internally, it
	 * operates directly on disk/arc segments rather than polygonised circle
	 * geometries.
	 * </p>
	 * <p>
	 * Each input {@link PVector} is interpreted as a circle definition, where
	 * {@code x} and {@code y} specify the circle center and {@code z} specifies the
	 * radius. The returned shape represents the combined area of all input circles,
	 * with overlapping regions included only once.
	 * </p>
	 *
	 * @param circles a collection of circle definitions as {@code PVector}s, where
	 *                {@code x} and {@code y} are the center coordinates and
	 *                {@code z} is the radius
	 * @return a new {@code PShape} representing the union of all input circles
	 * @since 2.2
	 * @see #union(Collection)
	 * @see #union(PShape...)
	 */
	public static PShape unionCircles(Collection<PVector> circles) {
		var disks = circles.stream().map(c -> PGS.coordFromPVector(c)).toList();
		var union = CircleUnion.union(disks, PGS_Conversion.BEZIER_SAMPLE_DISTANCE);

		return toPShape(union);
	}

	/**
	 * Unions the <b>linework</b> of two shapes, creating polygonal faces from their
	 * intersecting lines. This method focuses on the linework (linear components)
	 * of the input geometries rather than their areas. It differs from a standard
	 * polygon union operation, as it processes the lines to find intersections and
	 * generates new polygonal faces based on the resulting linework.
	 * <p>
	 * If {@code b} is {@code null}, only the linework from {@code a} is used.
	 * </p>
	 *
	 * @param a The first input geometry as a {@link PShape}.
	 * @param b The second input geometry as a {@link PShape}, or {@code null} to
	 *          use only {@code a}'s linework.
	 * @return A new {@link PShape} representing the polygonal faces created by the
	 *         union of the input geometries' linework. Returns an empty shape if
	 *         the input geometries do not produce any valid polygonal faces.
	 * @since 2.1
	 */
	public static PShape unionLines(PShape a, @Nullable PShape b) {
		var aG = fromPShape(a);
		var bG = b == null ? PGS.GEOM_FACTORY.createEmpty(2) : fromPShape(b);
		var lA = LinearComponentExtracter.getGeometry(aG);
		var lB = LinearComponentExtracter.getGeometry(bG);

		Polygonizer polygonizer = new Polygonizer(false);
		polygonizer.add(OverlayNG.overlay(lA, lB, OverlayOp.UNION, PGS.PM));

		return toPShape(polygonizer.getGeometry());
	}

	/**
	 * Unions the linework of the given shapes (varargs form).
	 * <p>
	 * This is a convenience overload that forwards to
	 * {@link #unionLines(Collection)}. Null entries in {@code shapes} are ignored
	 * by the collection overload.
	 * </p>
	 *
	 * @param shapes Zero or more {@link PShape} instances whose linework will be
	 *               unioned. May be empty.
	 * @return A new {@link PShape} representing polygonal faces created by the
	 *         union of the provided shapes' linework, or an empty shape if no valid
	 *         polygonal faces resulted.
	 * @since 2.1
	 */
	public static PShape unionLines(PShape... shapes) {
		return unionLines(Arrays.asList(shapes));
	}

	/**
	 * Unions the linework of a collection of shapes, creating polygonal faces from
	 * their intersecting lines.
	 * <p>
	 * This method focuses on the linework (linear components) of the input
	 * geometries rather than their areas. It differs from a standard polygon union
	 * operation, as it processes the lines to find intersections and generates new
	 * polygonal faces based on the resulting linework.
	 *
	 * @param shapes A collection of {@link PShape} instances to union. May contain
	 *               {@code null} elements which will be ignored. The collection
	 *               itself should not be {@code null}.
	 * @return A new {@link PShape} representing the polygonal faces created by the
	 *         union of the provided shapes' linework, or an empty shape if no valid
	 *         polygonal faces were produced.
	 * @since 2.1
	 */
	@SuppressWarnings("unchecked")
	public static PShape unionLines(Collection<PShape> shapes) {
		var totalSegs = shapes.stream().map(s -> fromPShape(s)).filter(Objects::nonNull)
				.flatMap(g -> ((List<SegmentString>) SegmentStringUtil.extractSegmentStrings(g)).stream()).toList();

		SegmentStringDissolver d = new SegmentStringDissolver();
		d.dissolve(totalSegs);
		var dissolvedSegs = d.getDissolved();

		Noder noder = new SnapRoundingNoder(PGS.PM);
		noder.computeNodes(dissolvedSegs);
		var nodedSegs = noder.getNodedSubstrings();

		var segmentGeometry = SegmentStringUtil.toGeometry(nodedSegs, PGS.GEOM_FACTORY);

		Polygonizer polygonizer = new Polygonizer();
		polygonizer.add(segmentGeometry);
		var polys = (List<Polygon>) polygonizer.getPolygons();
		return toPShape(polys);
	}

	/**
	 * Merges a collection of mesh faces into a single shape representing the
	 * outline of the whole mesh.
	 * <p>
	 * The faces should form a <i>coverage</i>: they don't overlap, and wherever two
	 * faces touch they share the same edges, with matching vertices (as produced by
	 * a triangulation, Voronoi diagram or any of the tilings in
	 * {@link PGS_Tiling}). Under that assumption the faces can be merged by simply
	 * discarding shared edges, which is much faster than a general-purpose union.
	 * If the coverage union throws an error, the method falls back to a slower
	 * general union. Note that overlapping faces or mismatched edges do not
	 * generally cause an error; in such cases the faces may be left unmerged and
	 * the output may be invalid. Use {@link #union(PShape...) union()} for inputs
	 * that don't form a coverage.
	 * <p>
	 * Holes in the mesh (regions enclosed by faces but not covered by any face)
	 * are kept as holes in the output. Faces that don't touch the rest of the
	 * mesh produce separate polygons, in which case the result is a GROUP shape
	 * with one child per connected component.
	 * <p>
	 * If the collection contains a single face, that face is returned as-is (not
	 * a copy).
	 *
	 * @param faces collection of polygonal faces comprising a mesh; faces should
	 *              not overlap, and adjacent faces should share edges exactly
	 * @return a polygon representing the outline of the mesh (including any holes),
	 *         or a GROUP of polygons if the mesh has several disconnected parts
	 * @see #unionMesh(PShape)
	 */
	public static PShape unionMesh(final Collection<PShape> faces) {
		return unionMesh(PGS_Conversion.flatten(faces));
	}

	/**
	 * Merges a mesh (a GROUP shape whose children are its faces) into a single
	 * shape representing the outline of the whole mesh.
	 * <p>
	 * The faces should form a <i>coverage</i>: they don't overlap, and wherever two
	 * faces touch they share the same edges, with matching vertices (as produced by
	 * a triangulation, Voronoi diagram or any of the tilings in
	 * {@link PGS_Tiling}). Under that assumption the faces can be merged by simply
	 * discarding shared edges, which is much faster than a general-purpose union.
	 * If the coverage union throws an error, the method falls back to a slower
	 * general union. Note that overlapping faces or mismatched edges do not
	 * generally cause an error; in such cases the faces may be left unmerged and
	 * the output may be invalid. Use {@link #union(PShape...) union()} for inputs
	 * that don't form a coverage.
	 * <p>
	 * Holes in the mesh (regions enclosed by faces but not covered by any face)
	 * are kept as holes in the output. Faces that don't touch the rest of the
	 * mesh produce separate polygons, in which case the result is a GROUP shape
	 * with one child per connected component.
	 * <p>
	 * If {@code mesh} has exactly one child, that child is returned as-is (not a
	 * copy). If {@code mesh} is not a GROUP shape, or has no children, it is
	 * returned unchanged.
	 *
	 * @param mesh a GROUP shape whose children are the polygonal faces of a mesh;
	 *             faces should not overlap, and adjacent faces should share edges
	 *             exactly
	 * @return a polygon representing the outline of the mesh (including any holes),
	 *         or a GROUP of polygons if the mesh has several disconnected parts
	 * @see #unionMesh(Collection)
	 * @since 1.2.0
	 */
	public static PShape unionMesh(final PShape mesh) {
		if (mesh.getChildCount() < 2 || mesh.getKind() != PConstants.GROUP) {
			if (mesh.getChildCount() == 1) {
				return mesh.getChild(0);
			}
			return mesh;
		}
		return unionMeshWithHoles(mesh);
	}

	private static PShape unionMeshWithHoles(final PShape mesh) {
		Geometry g = PGS_Conversion.fromPShape(mesh);
		try {
			return toPShape(CoverageUnion.union(g).norm());
		} catch (Exception e) {
			return toPShape(g.buffer(0));
		}
	}

	/**
	 * Finds all regions covered by at least two input shapes.
	 * <ul>
	 * <li>If {@code merged} is true, each child in the output is a disjoint
	 * component representing the union of all overlapping regions. No returned
	 * children overlap each other (multi-way overlaps are merged).</li>
	 * <li>If {@code merged} is false, each child is an individual pairwise overlap
	 * region. These children may themselves overlap (e.g., areas with three or more
	 * input overlaps will appear in multiple children).</li>
	 * </ul>
	 * Only regions covered by two or more inputs are included.
	 *
	 * Use {@code merged = true} for a clean, non-overlapping set of overlap regions
	 * (as merged maximal patches). Use {@code merged = false} to examine or style
	 * every individual pairwise overlap, noting that children may overlap.
	 *
	 * @param shapes input collection of {@code PShape} area shapes (e.g., polygons)
	 * @param merged if true, merges all overlapping regions into a minimal set of
	 *               disjoint (non-overlapping) children; if false, each child is a
	 *               pairwise overlap region, and children may mutually overlap in
	 *               areas covered by three or more inputs
	 * @return a group {@code PShape} with each child representing a
	 *         multiply-covered region
	 * @since 2.1
	 */
	public static PShape overlapRegions(Collection<PShape> shapes, boolean merged) {
		var worker = new FastOverlapRegions(fromPShape(PGS_Conversion.flatten(shapes)));
		return toPShape(worker.get(merged));
	}

	/**
	 * Subtracts one shape (b) from another shape (a) and returns the resulting
	 * shape. This procedure is also known as "difference".
	 * <p>
	 * Subtract is the opposite of {@link #union(PShape, PShape) union()}.
	 *
	 * @param a The PShape from which the other PShape will be subtracted.
	 * @param b The PShape that will be subtracted from the first PShape.
	 * @return A new PShape representing the difference between the two input
	 *         shapes; the new shape will have the style of shape a.
	 * @see #simpleSubtract(PShape, PShape)
	 */
	public static PShape subtract(final PShape a, final PShape b) {
		var geomA = fromPShape(a);
		var geomB = fromPShape(b);
		var result = OverlayNG.overlay(geomA, geomB, OverlayNG.DIFFERENCE);
		result.setUserData(geomA.getUserData()); // preserve shape style (if any)
		return toPShape(result);
	}

	/**
	 * Subtracts multiple shapes from a base shape and returns the resulting shape.
	 * This is equivalent to subtracting the union of {@code shapes} from {@code a}:
	 *
	 * <pre>{@code
	 * subtract(a, s1, s2, s3) == subtract(a, union(s1, s2, s3))
	 * }</pre>
	 *
	 * @param base   the {@code PShape} from which all subsequent shapes will be
	 *               subtracted
	 * @param shapes zero or more {@code PShape}s to subtract from {@code a}
	 * @return a new {@code PShape} representing {@code a \ (s1 ∪ s2 ∪ ...)}; the
	 *         returned shape has the style of {@code a}
	 * @since 2.2
	 * @see #subtract(PShape, PShape)
	 */
	public static PShape subtract(final PShape base, PShape... shapes) {
		return subtract(base, union(Arrays.asList(shapes)));
	}

	/**
	 * Subtracts <code>holes</code> from the <code>shell</code>, without geometric
	 * processing.
	 * <p>
	 * Rather than performing geometric overlay, this method simply appends the
	 * holes as contours to the shell. For this reason, it is faster than
	 * {@link #subtract(PShape, PShape) subtract()} but this method produces valid
	 * results only if <b>all holes lie inside the shell</b> and holes are <b>not
	 * nested</b>.
	 *
	 * @param shell polygonal shape
	 * @param holes single polygon, or GROUP shape, whose children are holes that
	 *              lie within the shell
	 * @since 1.4.0
	 * @see #subtract(PShape, PShape)
	 */
	public static PShape simpleSubtract(PShape shell, PShape holes) {
		final List<List<PVector>> holez = PGS_Processing.forEachShape(holes, PGS_Conversion::toPVector);

		return PGS_Conversion.fromContours(PGS_Conversion.toPVector(shell), holez);
	}

	/**
	 * Subtracts a polygonal area from a mesh-like shape or polygonal coverage,
	 * ensuring each individual face or feature of the mesh is preserved during the
	 * operation.
	 * <p>
	 * The behaviour of this method differs to {@link #subtract(PShape, PShape)
	 * subtract(a, b)} when <code>a</code> is a mesh; upon subtracting a polygon
	 * from a mesh, that method produces a single (unioned) polygon that represents
	 * the combined and dissolved area of all remaining mesh face parts. In
	 * contrast, this method preserves faces and how they are individually affected
	 * by the subtraction.
	 * <p>
	 * This method is more efficient than repeatedly calling
	 * {@link #subtract(PShape, PShape) subtract(a, b)} on each face of a mesh-like
	 * shape.
	 *
	 * @param mesh A GROUP PShape that represents a mesh-like shape.
	 * @param area A polygonal PShape to subtract from the mesh.
	 * @return A GROUP PShape, where each child shape is the result of the area
	 *         being subtracted from a single mesh face. Faces that are removed
	 *         entirely are omitted; if only one face remains, it is returned
	 *         directly (rather than in a GROUP).
	 * @since 1.3.0
	 */
	public static PShape subtractMesh(PShape mesh, PShape area) {
		final Geometry g = fromPShape(area);
		final PreparedGeometry cache = PreparedGeometryFactory.prepare(g);

		List<Geometry> faces = PGS_Conversion.getChildren(mesh).parallelStream().map(s -> {
			final Geometry f = PGS_Conversion.fromPShape(s);
			if (cache.containsProperly(f)) {
				return null; // inside -- remove
			} else {
				if (cache.disjoint(f)) {
					return PGS.makePrecise(f); // outside -- keep (rounded, to conform with overlaid faces)
				}
				// preserve the fill etc of the PShape during subtraction
				Geometry boundarySubtract = OverlayNG.overlay(f, g, OverlayNG.DIFFERENCE, PGS.PM);
				boundarySubtract.setUserData(f.getUserData());
				return boundarySubtract;
			}
		}).filter(f -> f != null && !f.isEmpty()).toList(); // drop faces that were removed entirely

		return PGS_Conversion.toPShape(faces);
	}

	/**
	 * Removes hidden areas from shapes contained in a <code>GROUP</code> shape,
	 * preserving only the visible portions of each shape.
	 * <p>
	 * This method processes a <code>GROUP</code> shape, aiming to create a set of
	 * shapes that represent only the areas visible to the viewer (a.k.a. hidden
	 * surface removal). The resulting geometry is useful for layering effects or
	 * limiting overdraw.
	 * <p>
	 * It's important to note that the order of shape layers in the input GROUP
	 * shape is significant. The method considers the last child shape of the input
	 * to be "on top" of all other shapes, as is the case visually. For each child,
	 * any area overlapped by subsequent (higher) children is subtracted from it.
	 * Only polygonal shapes act as occluders; lines and points do not occlude other
	 * shapes.
	 *
	 * @param shape A GROUP shape containing child shapes.
	 * @return A new shape (typically a {@code GROUP}) containing the visible
	 *         portions of the input components.
	 * @since 2.2
	 */
	public static PShape occlusionSubtract(PShape shape) {
		OcclusionSubtract o = new OcclusionSubtract(fromPShape(shape));
		return toPShape(o.subtractArealOcclusion());
	}

	/**
	 * Calculates the symmetric difference between two shapes. The symmetric
	 * difference is the set of regions that exist in either of the two shapes but
	 * not in their intersection.
	 *
	 * @param a The first shape.
	 * @param b The second shape.
	 * @return A new shape representing the symmetric difference between the two
	 *         input shapes; the new shape will have the style of shape a.
	 */
	public static PShape symDifference(PShape a, PShape b) {
		Geometry shapeA = fromPShape(a);
		Geometry result = OverlayNG.overlay(shapeA, fromPShape(b), OverlayNG.SYMDIFFERENCE);
		result.setUserData(shapeA.getUserData()); // preserve shape style (if any)
		return toPShape(result);
	}

	/**
	 * Calculates the complement (or inverse) of the provided shape within a
	 * rectangular boundary of specified width and height, anchored at (0, 0).
	 * <p>
	 * The resulting shape corresponds to the portion of the rectangle not covered
	 * by the input shape. The operation is essentially a subtraction of the input
	 * shape from the rectangle.
	 *
	 * @param shape  The input shape for which the complement is to be determined.
	 * @param width  The width of the rectangular boundary.
	 * @param height The height of the rectangular boundary.
	 * @return A new PShape representing the inverse of the input shape within the
	 *         specified rectangular boundary.
	 */
	public static PShape complement(PShape shape, double width, double height) {
		final GeometricShapeFactory shapeFactory = new GeometricShapeFactory();
		shapeFactory.setNumPoints(4);
		shapeFactory.setWidth(width);
		shapeFactory.setHeight(height);
		// unioning difference shape helps robustness (when it comprises overlapping
		// children)
		return toPShape(shapeFactory.createRectangle().difference(fromPShape(shape).union()));
	}

}
