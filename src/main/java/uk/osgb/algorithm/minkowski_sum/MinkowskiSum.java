/*
 *
 * version 0.3
 *
 * date: 2019-01-19
 *
 * author: Sheng Zhou (Sheng.Zhou@os.uk)
 *
 * Copyright (C) 2019 Ordnance Survey
 *
 * Licensed under the Open Government Licence v3.0 (the "License");
 *
 * you may not use this file except in compliance with the License.
 *
 * You may obtain a copy of the License at
 *
 *     http://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 */
package uk.osgb.algorithm.minkowski_sum;

import java.util.ArrayList;
import java.util.List;

import org.locationtech.jts.algorithm.ConvexHull;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.operation.union.CascadedPolygonUnion;
import org.locationtech.jts.operation.union.UnaryUnionOp;

import com.github.micycle1.geoblitz.HilbertParallelPolygonUnion;

import micycle.pgs.commons.KeilSnoeyinkConvexPartitioner;

/**
 * This is an experimental implementation of Minkowski sum and difference based
 * on JTS geometric functionality.
 * <p>
 * Current implementation supports Minkowski sums between a "source" geometry
 * (polygon/linestring/multipolygon/multilinestring/GeometryCollection) and a
 * "reference" geometry (polygon/linestring), and Minkowski difference between a
 * "source" geometry (polygon/multipolygon/GeometryCollection) and a "reference"
 * geometry (polygon/linestring)
 * <p>
 * Polygons may be concave. The "source" polygon may contain holes.
 * <p>
 * Any holes in "reference" polygon are ignored (in most cases it doesn't make
 * practical sense anyway).
 * <p>
 * Method: the source's boundary is swept by the reference. A concave reference
 * polygon is first split into convex pieces (Keil &amp; Snoeyink optimal
 * partition) since a convex piece swept along a segment is just the convex hull
 * of its two end copies; the sweep is the union of these hulls over all pieces
 * and source segments. A reference linestring is treated as its segments, each
 * one a (degenerate) convex piece.
 *
 * @author Sheng Zhou
 * @author Small improvements by Michael Carleton
 */
public class MinkowskiSum {

	private MinkowskiSum() {
	}

	private static GeometryFactory gf = new GeometryFactory();

	/**
	 * Minkowski sum of two general geometries, computed without any presumption
	 *
	 * @param src source geometry which might be
	 *            polygon/multipolygon/linestring/multilinestring
	 * @param ref reference geometry, which might be a polygon or a linestring
	 * @return minkowski sum of src and ref (or an empty geometry)
	 */
	public static Geometry minkSum(Geometry src, Geometry ref) {
		return minkSum(src, ref, false, false);
	}

	/**
	 * Minkowski sum of two general geometries, dispatched by manually testing types
	 *
	 * @param src          source geometry which might be
	 *                     polygon/multipolygon/linestring/multilinestring/point/GeometryCollection
	 * @param ref          reference geometry, which might be a polygon or a
	 *                     linestring
	 * @param doReflection If reflection over origin is performed first on reference
	 *                     polygon (e.g. for collision detection purpose).
	 * @param isRefConvex  true only if the reference polygon is known to be convex:
	 *                     it is then used as one piece (a concave one would be
	 *                     replaced by its hull). If false, it is partitioned into
	 *                     convex pieces (a convex one gives one piece).
	 * @return the sum or an empty polygon (for un-supported types)
	 */
	public static Geometry minkSum(Geometry src, Geometry ref, boolean doReflection, boolean isRefConvex) {
		if (src == null || ref == null) {
			return gf.createPolygon();
		}
		if (src.isEmpty() || ref.isEmpty()) {
			return src.getFactory().createPolygon();
		}
		if (doReflection) {
			ref = reflect(ref);
		}
		final Ref r = Ref.of(ref, isRefConvex);
		if (r == null) {
			return src.getFactory().createPolygon(); // unsupported reference type
		}
		return sum(src, r);
	}

	private static Geometry sum(Geometry src, Ref ref) {
		if (src.isEmpty()) {
			return src.getFactory().createPolygon();
		}
		if (src instanceof Polygon) {
			return compMinkSumPlg((Polygon) src, ref);
		} else if (src instanceof LineString) {
			return sweep(src.getCoordinates(), ref, src.getFactory());
		} else if (src instanceof Point) {
			Point p = (Point) src;
			return AffineTransformation.translationInstance(p.getX(), p.getY()).transform(ref.geom);
		} else if (src instanceof GeometryCollection) { // also MultiPolygon & MultiLineString
			final List<Geometry> parts = new ArrayList<>(src.getNumGeometries());
			for (int i = 0; i < src.getNumGeometries(); ++i) {
				parts.add(sum(src.getGeometryN(i), ref));
			}
			return unionAll(parts, src.getFactory());
		}
		return src.getFactory().createPolygon();
	}

	/**
	 * Minkowski sum of a polygon (may contain holes) and the reference: the
	 * expanded exterior, minus what remains of each hole.
	 */
	private static Geometry compMinkSumPlg(Polygon src, Ref ref) {
		if (ref.vertexRing == null) { // ref pieces cover ref (not just its boundary)
			final Coordinate[][] srcPieces = convexPiecesIfCheap(src, ref.pieces.length);
			if (srcPieces != null) {
				return pairwiseSum(srcPieces, ref.pieces, src.getFactory());
			}
		}
		final Coordinate[] extCoords = src.getExteriorRing().getCoordinates();
		Geometry extSum = expansionShell(gf.createPolygon(extCoords), ref);
		final int numHoles = src.getNumInteriorRing();
		if (numHoles > 0) {
			final List<Geometry> holeRemains = new ArrayList<>(numHoles);
			for (int k = 0; k < numHoles; ++k) {
				Geometry h = shrinkHole(gf.createPolygon(src.getInteriorRingN(k).getCoordinates()), ref);
				if (!h.isEmpty()) {
					holeRemains.add(h);
				}
			}
			if (!holeRemains.isEmpty()) {
				extSum = extSum.difference(unionAll(holeRemains, gf));
			}
		}
		return extSum;
	}

	/**
	 * Partitions src into convex pieces when that is expected to beat sweeping its
	 * boundary. The partition costs O(n³) in the vertex count n after dropping
	 * near-collinear vertices; the sweep costs O(n·kRef). Measured, they break
	 * even near n ≈ 70·√kRef, hence the threshold.
	 *
	 * @return closed rings of the pieces, or null to sweep instead
	 */
	private static Coordinate[][] convexPiecesIfCheap(Polygon src, int kRef) {
		if (src.getNumInteriorRing() == 0) {
			final double area = src.getArea();
			final double hullArea = src.convexHull().getArea();
			if (hullArea > 0 && hullArea - area <= 1e-9 * hullArea) {
				return new Coordinate[][] { src.getExteriorRing().getCoordinates() };
			}
		}
		final int maxVertices = (int) (70 * Math.sqrt(kRef));
		if (src.getNumPoints() > 20 * maxVertices) {
			return null; // too big even if most vertices are collinear: skip cleaning it
		}
		try {
			final GeometryFactory f = src.getFactory();
			final Coordinate[] shellCoords = Ref.dropNearCollinear(src.getExteriorRing().getCoordinates());
			int n = shellCoords.length - 1;
			final LinearRing[] holes = new LinearRing[src.getNumInteriorRing()];
			for (int i = 0; i < holes.length && n <= maxVertices; i++) {
				final Coordinate[] h = Ref.dropNearCollinear(src.getInteriorRingN(i).getCoordinates());
				n += h.length - 1;
				holes[i] = f.createLinearRing(h);
			}
			if (n > maxVertices) {
				return null;
			}
			final LinearRing shell = f.createLinearRing(shellCoords);
			final List<Polygon> parts = KeilSnoeyinkConvexPartitioner.convexPartition(f.createPolygon(shell, holes));
			final Coordinate[][] pieces = new Coordinate[parts.size()][];
			for (int i = 0; i < pieces.length; i++) {
				pieces[i] = parts.get(i).getExteriorRing().getCoordinates();
			}
			return pieces.length > 0 ? pieces : null;
		} catch (RuntimeException e) {
			return null; // e.g. invalid after cleanup: sweep instead
		}
	}

	/**
	 * A ⊕ B as the union of Aᵢ ⊕ Bⱼ over convex pieces of each. This handles holes
	 * in A exactly, with no hole classification.
	 */
	private static Geometry pairwiseSum(Coordinate[][] a, Coordinate[][] b, GeometryFactory gf) {
		final List<Polygon> parts = new ArrayList<>(a.length * b.length);
		for (Coordinate[] pa : a) {
			for (Coordinate[] pb : b) {
				final Polygon p = convexSum(pa, pb, gf);
				if (p != null) {
					parts.add(p);
				}
			}
		}
		if (parts.isEmpty()) {
			return gf.createPolygon();
		}
		return parts.size() == 1 ? parts.get(0) : unionParts(parts);
	}

	/**
	 * Minkowski sum of two convex pieces (closed rings, or two-point segments).
	 * Small pairs take the hull of all vertex sums; larger ones first collect the
	 * n+m candidate vertices by merging edges in angular order, then take their
	 * hull (which keeps the result convex and valid in the face of rounding).
	 *
	 * @return the sum, or null if it has no area
	 */
	private static Polygon convexSum(Coordinate[] a, Coordinate[] b, GeometryFactory gf) {
		final Coordinate[] candidates;
		if (Math.min(a.length, b.length) <= 4 || a.length * b.length <= 256) {
			candidates = new Coordinate[a.length * b.length];
			int k = 0;
			for (Coordinate p : a) {
				for (Coordinate q : b) {
					candidates[k++] = new Coordinate(p.x + q.x, p.y + q.y);
				}
			}
		} else {
			final Coordinate[] p = ccwFromLowest(a), q = ccwFromLowest(b);
			final int n = p.length, m = q.length;
			final List<Coordinate> out = new ArrayList<>(n + m);
			int i = 0, j = 0;
			while (i < n || j < m) {
				final Coordinate p0 = p[i % n], p1 = p[(i + 1) % n], q0 = q[j % m], q1 = q[(j + 1) % m];
				out.add(new Coordinate(p0.x + q0.x, p0.y + q0.y));
				if (i == n) {
					j++;
				} else if (j == m) {
					i++;
				} else {
					final double cross = (p1.x - p0.x) * (q1.y - q0.y) - (p1.y - p0.y) * (q1.x - q0.x);
					if (cross >= 0) {
						i++;
					}
					if (cross <= 0) {
						j++;
					}
				}
			}
			candidates = out.toArray(new Coordinate[0]);
		}
		final Geometry hull = new ConvexHull(candidates, gf).getConvexHull();
		return hull instanceof Polygon ? (Polygon) hull : null;
	}

	/**
	 * @return the open ring, counter-clockwise, starting at its lowest (then
	 *         leftmost) vertex
	 */
	private static Coordinate[] ccwFromLowest(Coordinate[] ring) {
		final int n = ring[0].equals2D(ring[ring.length - 1]) ? ring.length - 1 : ring.length;
		double area2 = 0;
		int lo = 0;
		for (int i = 0; i < n; i++) {
			final Coordinate c = ring[i], d = ring[(i + 1) % n];
			area2 += c.x * d.y - d.x * c.y;
			if (c.y < ring[lo].y || (c.y == ring[lo].y && c.x < ring[lo].x)) {
				lo = i;
			}
		}
		final Coordinate[] out = new Coordinate[n];
		for (int i = 0; i < n; i++) {
			out[i] = area2 >= 0 ? ring[(lo + i) % n] : ring[((lo - i) % n + n) % n];
		}
		return out;
	}

	/**
	 * Sweeps the exterior ring of src with the reference and returns the outer
	 * shell of the result, keeping only holes that lie outside the source (those
	 * inside it are covered by the source's interior).
	 */
	private static Geometry expansionShell(Polygon src, Ref ref) {
		if (src.isEmpty()) {
			return src;
		}
		final Coordinate[] extCoords = src.getExteriorRing().getCoordinates();
		final Geometry sum = sweep(extCoords, ref, src.getFactory());
		if (!(sum instanceof Polygon) || sum.isEmpty()) {
			return sum;
		}
		final Polygon sumPlg = (Polygon) sum;
		final int numHoles = sumPlg.getNumInteriorRing();
		final List<LinearRing> keep = new ArrayList<>();
		if (numHoles > 0) {
			final Polygon geomNoHole = gf.createPolygon(extCoords);
			for (int i = 0; i < numHoles; ++i) {
				final LinearRing hole = gf.createLinearRing(sumPlg.getInteriorRingN(i).getCoordinates());
				if (!geomNoHole.contains(holeProbe(hole, ref.anchor))) {
					keep.add(hole); // generated by expansion: part of the result as a hole
				}
			}
		}
		final LinearRing shell = gf.createLinearRing(sumPlg.getExteriorRing().getCoordinates());
		return gf.createPolygon(shell, keep.toArray(new LinearRing[0]));
	}

	/******************************************************************
	 *
	 * Minkowski Difference between Polygon/MultiPolygon and Polyon/LineString
	 *
	 *****************************************************************/

	public static Geometry minkDiff(Geometry src, Geometry ref) {
		return minkDiff(src, ref, false, false);
	}

	/**
	 * Minkowski difference of two geometries.
	 *
	 * @param src            Source geometry, may be polygon or multipolygon
	 * @param ref            Reference geometry, may be polygon or
	 *                       linestring/linearring
	 * @param isRefSymmetric true if ref is symmetric over origin (skips the
	 *                       reflection erosion otherwise needs)
	 * @param isRefConvex    see {@link #minkSum(Geometry, Geometry, boolean, boolean)}
	 */
	public static Geometry minkDiff(Geometry src, Geometry ref, boolean isRefSymmetric, boolean isRefConvex) {
		if (src == null) {
			return gf.createPolygon();
		} else if (ref == null || ref.isEmpty()) {
			return src;
		}
		if (src.isEmpty()) {
			return src.getFactory().createPolygon();
		}
		if (!isRefSymmetric) {
			ref = reflect(ref);
		}
		final Ref r = Ref.of(ref, isRefConvex);
		if (r == null) {
			return src.getFactory().createPolygon();
		}
		return diff(src, r);
	}

	private static Geometry diff(Geometry src, Ref ref) {
		if (src instanceof Polygon) {
			return src.isEmpty() ? src : compMinkDiffPlg((Polygon) src, ref);
		} else if (src instanceof GeometryCollection) { // also MultiPolygon
			final List<Geometry> parts = new ArrayList<>(src.getNumGeometries());
			for (int i = 0; i < src.getNumGeometries(); ++i) {
				parts.add(diff(src.getGeometryN(i), ref));
			}
			return unionAll(parts, src.getFactory());
		}
		return src.getFactory().createPolygon(); // unsupported source type
	}

	/**
	 * Minkowski difference of polygon (may contain holes) and the (already
	 * reflected) reference: the shrunk exterior minus the expanded holes.
	 */
	private static Geometry compMinkDiffPlg(Polygon src, Ref ref) {
		Geometry extDiff = shrinkHole(gf.createPolygon(src.getExteriorRing().getCoordinates()), ref);
		final int numHoles = src.getNumInteriorRing();
		if (numHoles > 0 && !extDiff.isEmpty()) {
			final List<Geometry> holeSums = new ArrayList<>(numHoles);
			for (int k = 0; k < numHoles; ++k) {
				holeSums.add(expansionShell(gf.createPolygon(src.getInteriorRingN(k).getCoordinates()), ref));
			}
			extDiff = extDiff.difference(unionAll(holeSums, gf));
		}
		return extDiff;
	}

	/**
	 * Sweeps the boundary of src (holes ignored) with the reference and returns
	 * what is left of src's interior: the holes of the sweep that lie inside src.
	 */
	private static Geometry shrinkHole(Polygon src, Ref ref) {
		final GeometryFactory gf = src.getFactory();
		final Coordinate[] extCoords = src.getExteriorRing().getCoordinates();
		final Geometry sum = sweep(extCoords, ref, gf);
		if (!(sum instanceof Polygon)) {
			return gf.createPolygon();
		}
		final Polygon sumPlg = (Polygon) sum;
		final Polygon geomNoHole = gf.createPolygon(extCoords);
		final List<Polygon> inside = new ArrayList<>();
		for (int i = 0; i < sumPlg.getNumInteriorRing(); ++i) {
			final LinearRing hole = gf.createLinearRing(sumPlg.getInteriorRingN(i).getCoordinates());
			if (geomNoHole.contains(holeProbe(hole, ref.anchor))) { // not a hole made by outwards expansion
				inside.add(gf.createPolygon(hole));
			}
		}
		if (inside.isEmpty()) {
			return gf.createPolygon(); // shrunk completely
		}
		return inside.size() == 1 ? inside.get(0) : gf.createMultiPolygon(inside.toArray(new Polygon[0]));
	}

	/******************************************************************
	 *
	 * The sweep
	 *
	 *****************************************************************/

	/**
	 * The reference, prepared once per call.
	 */
	private static final class Ref {
		/** the reference geometry itself (reflected if requested) */
		final Geometry geom;
		/** any point of the reference */
		final Coordinate anchor;
		/**
		 * convex pieces whose union is the reference: closed rings, or two-point
		 * segments
		 */
		final Coordinate[][] pieces;
		/**
		 * Only when a polygon reference could not be partitioned: its ring, placed at
		 * each path vertex (pieces then holds its edges). Otherwise null.
		 */
		final Coordinate[] vertexRing;

		private Ref(Geometry geom, Coordinate[][] pieces, Coordinate[] vertexRing) {
			this.geom = geom;
			this.anchor = geom.getCoordinate();
			this.pieces = pieces;
			this.vertexRing = vertexRing;
		}

		/**
		 * @return the prepared reference, or null for an unsupported type
		 */
		static Ref of(Geometry ref, boolean isConvex) {
			if (ref instanceof Polygon) {
				return ofRing(ref, ((Polygon) ref).getExteriorRing().getCoordinates(), isConvex);
			} else if (ref instanceof LineString) { // includes LinearRing
				final Coordinate[] c = ref.getCoordinates();
				if (c.length > 3 && c[0].equals2D(c[c.length - 1])) {
					return ofRing(ref, c, isConvex); // a closed line is treated as the area it bounds
				}
				return new Ref(ref, segments(c), null);
			}
			return null;
		}

		private static Ref ofRing(Geometry geom, Coordinate[] ring, boolean isConvex) {
			if (isConvex) {
				return new Ref(geom, new Coordinate[][] { ring }, null);
			}
			try {
				final Coordinate[] clean = dropNearCollinear(ring);
				final List<Polygon> parts = KeilSnoeyinkConvexPartitioner.convexPartition(geom.getFactory().createPolygon(clean));
				if (!parts.isEmpty()) {
					final Coordinate[][] pieces = new Coordinate[parts.size()][];
					for (int i = 0; i < pieces.length; i++) {
						pieces[i] = parts.get(i).getExteriorRing().getCoordinates();
					}
					return new Ref(geom, pieces, null);
				}
			} catch (RuntimeException e) {
				// invalid (e.g. self-intersecting) ring: fall through to edge sweep
			}
			/*
			 * Sweeping a polygon along a segment covers its two end copies plus
			 * everything its boundary passes over (any point covered mid-sweep but not at
			 * the start was crossed by the boundary).
			 */
			return new Ref(geom, segments(ring), ring);
		}

		/**
		 * Removes vertices lying (within floating-point noise) on the line between
		 * their neighbours. Shapes built from float coordinates often have such
		 * vertices, e.g. edge midpoints; each would otherwise count as a reflex vertex
		 * and cost an extra convex piece.
		 *
		 * @param ring closed ring
		 * @return closed ring
		 */
		private static Coordinate[] dropNearCollinear(Coordinate[] ring) {
			final List<Coordinate> pts = new ArrayList<>(ring.length);
			double maxAbs = 0;
			for (int i = 0; i < ring.length - 1; i++) {
				pts.add(ring[i]);
				maxAbs = Math.max(maxAbs, Math.max(Math.abs(ring[i].x), Math.abs(ring[i].y)));
			}
			final double tol = 1e-6 * maxAbs; // ~16 float ulps at this magnitude
			boolean changed = true;
			while (changed && pts.size() > 3) {
				changed = false;
				for (int i = 0; i < pts.size() && pts.size() > 3; i++) {
					final Coordinate p = pts.get((i + pts.size() - 1) % pts.size());
					final Coordinate q = pts.get(i);
					final Coordinate r = pts.get((i + 1) % pts.size());
					final double dx = r.x - p.x, dy = r.y - p.y;
					final double len = Math.hypot(dx, dy);
					final double off = Math.abs((q.x - p.x) * dy - (q.y - p.y) * dx); // distance * len
					final boolean between = (q.x - p.x) * dx + (q.y - p.y) * dy > 0 && (r.x - q.x) * dx + (r.y - q.y) * dy > 0;
					if (between && off <= tol * len) {
						pts.remove(i--);
						changed = true;
					}
				}
			}
			pts.add(pts.get(0));
			return pts.toArray(new Coordinate[0]);
		}

		private static Coordinate[][] segments(Coordinate[] c) {
			final List<Coordinate[]> segs = new ArrayList<>(c.length);
			for (int i = 0; i < c.length - 1; i++) {
				if (!c[i].equals2D(c[i + 1])) {
					segs.add(new Coordinate[] { c[i], c[i + 1] });
				}
			}
			return segs.toArray(new Coordinate[0][]);
		}
	}

	/**
	 * Minkowski sum of the path (an open or closed coordinate sequence) and the
	 * reference: the union over path segments and reference pieces of each piece
	 * swept along each segment.
	 */
	private static Geometry sweep(Coordinate[] path, Ref ref, GeometryFactory gf) {
		final List<Polygon> parts = new ArrayList<>(path.length * ref.pieces.length);
		for (int j = 0; j < path.length - 1; ++j) {
			final Coordinate sp = path[j];
			final Coordinate ep = path[j + 1];
			if (sp.equals2D(ep)) {
				continue;
			}
			for (Coordinate[] piece : ref.pieces) {
				final Polygon p = sweptPiece(piece, sp, ep, gf);
				if (p != null) {
					parts.add(p);
				}
			}
		}
		if (ref.vertexRing != null) {
			final boolean closed = path[0].equals2D(path[path.length - 1]);
			for (int j = 0; j < (closed ? path.length - 1 : path.length); ++j) {
				parts.add(translate(ref.vertexRing, path[j], gf));
			}
		}
		if (parts.isEmpty()) {
			return gf.createPolygon();
		}
		return unionParts(parts);
	}

	/**
	 * A convex piece swept along a segment: the convex hull of its copies at both
	 * ends.
	 *
	 * @return the swept area, or null if it has no area
	 */
	private static Polygon sweptPiece(Coordinate[] piece, Coordinate sp, Coordinate ep, GeometryFactory gf) {
		final int n = piece.length;
		final Coordinate[] coords = new Coordinate[n * 2];
		for (int i = 0; i < n; ++i) {
			final Coordinate c = piece[i];
			coords[i] = new Coordinate(c.x + sp.x, c.y + sp.y);
			coords[i + n] = new Coordinate(c.x + ep.x, c.y + ep.y);
		}
		final Geometry hull = new ConvexHull(coords, gf).getConvexHull();
		return hull instanceof Polygon ? (Polygon) hull : null;
	}

	private static Polygon translate(Coordinate[] ring, Coordinate offset, GeometryFactory gf) {
		final Coordinate[] coords = new Coordinate[ring.length];
		for (int i = 0; i < ring.length; ++i) {
			coords[i] = new Coordinate(ring[i].x + offset.x, ring[i].y + offset.y);
		}
		return gf.createPolygon(coords);
	}

	/**
	 * Every point x in a hole of (boundary ⊕ ref) has x - ref lying wholly inside
	 * or wholly outside the source polygon, since x - ref never meets the source's
	 * boundary. So whether the hole belongs to the source's interior is decided by
	 * a single point x - r, for any r of ref; testing x itself is only right when
	 * ref contains the origin.
	 */
	private static Point holeProbe(LinearRing hole, Coordinate refPoint) {
		final Coordinate c = hole.getFactory().createPolygon(hole).getInteriorPoint().getCoordinate();
		return hole.getFactory().createPoint(new Coordinate(c.x - refPoint.x, c.y - refPoint.y));
	}

	private static Geometry unionAll(List<Geometry> parts, GeometryFactory gf) {
		if (parts.isEmpty()) {
			return gf.createPolygon();
		}
		if (parts.size() == 1) {
			return parts.get(0);
		}
		return UnaryUnionOp.union(parts);
	}

	/**
	 * Reflection of a geometry through the coordinate origin.
	 */
	private static Geometry reflect(Geometry g) {
		return AffineTransformation.scaleInstance(-1, -1).transform(g);
	}

	/**
	 * Unions many small polygons. GeoBlitz's Hilbert-ordered parallel union is
	 * 1.5–6x faster than JTS's cascaded union on the hundreds to thousands of parts
	 * a sweep produces (and still faster on one core), but slower on a handful of
	 * large parts.
	 */
	private static Geometry unionParts(List<Polygon> parts) {
		if (parts.size() < 64) {
			return CascadedPolygonUnion.union(parts);
		}
		return HilbertParallelPolygonUnion.union(new ArrayList<Geometry>(parts));
	}

	public static void setGeometryFactory(GeometryFactory geomFactory) {
		gf = geomFactory;
	}

}
