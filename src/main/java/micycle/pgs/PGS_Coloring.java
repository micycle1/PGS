package micycle.pgs;

import java.util.Collection;
import java.util.Map;
import java.util.concurrent.ThreadLocalRandom;

import org.jgrapht.alg.color.LargestDegreeFirstColoring;
import org.jgrapht.alg.color.RandomGreedyColoring;
import org.jgrapht.alg.color.SaturationDegreeColoring;
import org.jgrapht.alg.color.SmallestDegreeLastColoring;
import org.jgrapht.alg.interfaces.VertexColoringAlgorithm.Coloring;
import org.jgrapht.graph.AbstractBaseGraph;
import org.jgrapht.graph.DefaultEdge;

import it.unimi.dsi.util.XoRoShiRo128PlusRandom;
import micycle.pgs.color.ColorUtils;
import micycle.pgs.color.Colors;
import micycle.pgs.commons.DBLACColoring;
import micycle.pgs.commons.GeneticColoring;
import micycle.pgs.commons.RLFColoring;
import processing.core.PShape;

/**
 * Minimal colorings of meshes (or mesh-like shapes). It ensures that no two
 * adjacent faces share the same color while also minimizing the total number of
 * colors used.
 * <p>
 * This class differentiates between "conforming meshes" and "non-conforming
 * meshes".
 * 
 * <p style="margin-left: 40px">
 * <i>Conforming Meshes</i> : Consist of adjacent cells that share edges and
 * every pair of shared edges are identical, meaning they have the same
 * coordinates. An example of a conforming mesh is a triangulation. <br>
 * <i>Non-Conforming Meshes</i> : Consist of adjacent cells that share edges
 * (i.e. edges may overlap) but adjacent edges do not necessarily have identical
 * start and end coordinates.
 * </p>
 * For a non-conforming mesh, a pre-processing step called "noding" is required
 * to split edges before coloring.
 * 
 * @author Michael Carleton
 * @since 1.2.0
 */
public final class PGS_Coloring {

	public static long SEED = 1337;

	private PGS_Coloring() {
	}

	/**
	 * Specifies the algorithm/heuristic used by the underlying graph coloring
	 * process to find an approximate minimal coloring for mesh faces.
	 * <code>RLF</code>, followed by <code>DSATUR</code> generally produce the
	 * "best" colorings (as measured by chromatic number, where lower is better).
	 */
	public enum ColoringAlgorithm {
		/**
		 * The greedy coloring algorithm with a random vertex ordering.
		 */
		RANDOM,
		/**
		 * The largest degree first greedy coloring algorithm.
		 * 
		 * <p>
		 * This algorithm orders the vertices in decreasing order of degree, the idea
		 * being that the large degree vertices can be colored more easily.
		 */
		LARGEST_DEGREE_FIRST, // aka Largest Degree Ordering ?
		/**
		 * The smallest degree last greedy coloring algorithm.
		 * 
		 * This is the greedy coloring algorithm with the smallest-last ordering of the
		 * vertices.
		 */
		SMALLEST_DEGREE_LAST,
		/**
		 * DSATUR (saturation degree ordering) is a variant on Largest Degree Ordering
		 * where the vertices are ordered in decreasing order by "saturation degree",
		 * defined as the number of distinct colors in the vertex neighborhood.
		 */
		DSATUR,
		/**
		 * Recursive largest-first coloring.
		 */
		RLF,
		/**
		 * Repeatedly calls the recursive largest-first (RLF) algorithm until a
		 * 4-coloring (or less) is found. The operation will break after 250 attempts if
		 * a 4-coloring (or less) is still not found; in this case, the result from the
		 * final attempt is returned.
		 */
		RLF_BRUTE_FORCE_4COLOR,
		/**
		 * Finds a coloring using a genetic algorithm. Unlike all other algorithms this
		 * specifically targets a chromaticity of 4 (falls back to 5 if no solution is
		 * found).
		 */
		GENETIC,
		/**
		 * Degree-Based Largest Adjacency Count coloring.
		 * 
		 * <p>
		 * Fast with good chromaticity (recommended).
		 *
		 * <p>
		 * Repeatedly selects an uncolored vertex that maximizes <code>LAC(v)</code> =
		 * number of already-colored neighbors. Ties are broken by larger static degree,
		 * then by the shuffled index. Each selected vertex is colored using first-fit
		 * (smallest feasible color).
		 * 
		 * @since 2.2
		 */
		DBLAC,
	}

	/**
	 * Computes a coloring of the given mesh shape, returning a color class for each
	 * mesh face.
	 * 
	 * @param meshShape         a GROUP PShape, whose children constitute the faces
	 *                          of a <b>conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @return a color-class map; a mapping of each mesh face (PShape) -> color
	 *         class (integer)
	 */
	public static Map<PShape, Integer> colorMesh(PShape meshShape, ColoringAlgorithm coloringAlgorithm) {
		return colorMesh(PGS_Conversion.getChildren(meshShape), coloringAlgorithm);
	}

	/**
	 * Computes a coloring of the given mesh shape, returning a color class for each
	 * mesh face.
	 * 
	 * @param shapes            a collection of shapes that constitute the faces of
	 *                          a <b>conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @return a color-class map; a mapping of each mesh face (PShape) -> color
	 *         class (integer)
	 */
	public static Map<PShape, Integer> colorMesh(Collection<PShape> shapes, ColoringAlgorithm coloringAlgorithm) {
		final Coloring<PShape> coloring = findColoring(shapes, coloringAlgorithm);
		return coloring.getColors();
	}

	/**
	 * Computes a coloring of the given mesh shape using the default coloring
	 * algorithm ({@link ColoringAlgorithm#DBLAC DBLAC}) and applies the provided
	 * palette to its faces.
	 * <p>
	 * This method mutates the fill colour of the input {@code meshShape} by setting
	 * the fill of each child face {@link PShape}. If the computed number of
	 * required colors exceeds the palette length, a warning is printed and the
	 * palette colors are reused, in which case adjacent faces may share a color.
	 *
	 * @param meshShape    a GROUP {@link PShape} whose children constitute the
	 *                     faces of a <b>conforming</b> mesh
	 * @param colorPalette the colors with which to color the mesh
	 * @return the input {@code meshShape} (whose faces have now been colored)
	 * @see #colorMesh(PShape, ColoringAlgorithm, int[])
	 */
	public static PShape colorMesh(PShape meshShape, int[] colorPalette) {
		return colorMesh(meshShape, ColoringAlgorithm.DBLAC, colorPalette);
	}

	/**
	 * Colors a <em>non-conforming</em> mesh-like {@link PShape} using the default
	 * coloring algorithm ({@link ColoringAlgorithm#DBLAC DBLAC}) and the provided
	 * palette.
	 * <p>
	 * Unlike {@link #colorMesh(PShape, int[]) colorMesh()}, this method is intended
	 * for inputs whose faces do not form a conforming planar mesh (e.g., adjacent
	 * faces may overlap, have T-junctions, or otherwise fail to share fully noded
	 * boundaries). The input is first converted to a noded (conforming)
	 * representation and the resulting faces are then colored.
	 *
	 * @param meshShape    a GROUP {@link PShape} whose children are faces of a
	 *                     <b>non-conforming</b> mesh-like planar subdivision
	 * @param colorPalette palette of colors used to fill the resulting noded faces
	 * @return a noded (conforming) GROUP {@code PShape} derived from
	 *         {@code meshShape}, with its faces colored
	 * @since 2.2
	 * @see #colorNonMesh(PShape, ColoringAlgorithm, int[])
	 * @see #colorMesh(PShape, int[])
	 * @see PGS_Meshing#nodeNonMesh(PShape)
	 */
	public static PShape colorNonMesh(PShape meshShape, int[] colorPalette) {
		return colorNonMesh(meshShape, ColoringAlgorithm.DBLAC, colorPalette);
	}

	/**
	 * Computes a coloring of the given mesh shape and colors its faces using the
	 * colors provided. This method mutates the fill colour of the input shape.
	 * 
	 * @param shape             a GROUP PShape, whose children constitute the faces
	 *                          of a <b>conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @param colorPalette      the (integer) colors with which to color the mesh
	 * @return the input shape (whose faces have now been colored)
	 */
	public static PShape colorMesh(PShape shape, ColoringAlgorithm coloringAlgorithm, int[] colorPalette) {
		final Coloring<PShape> coloring = findColoring(shape, coloringAlgorithm);
		if (coloring.getNumberColors() > colorPalette.length) {
			System.err.format("WARNING: Number of mesh colors (%s) exceeds those provided in palette (%s)%s", coloring.getNumberColors(), colorPalette.length,
					System.lineSeparator());
		}
		coloring.getColors().forEach((face, color) -> {
			int c = colorPalette[color % colorPalette.length]; // NOTE use modulo to avoid OOB exception
			face.setFill(true); // just in case
			face.setFill(c);
		});

		return shape; // return original shape (to keep method signature the same as colorNonMesh())
	}

	/**
	 * Computes a coloring of the given mesh shape and colors its faces using the
	 * colors provided. This method mutates the fill colour of the input shape.
	 * 
	 * @param shape             a GROUP PShape, whose children constitute the faces
	 *                          of a <b>conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @param colorPalette      the string colors (e.g. "#FFFFFF", or "cba5e8") with
	 *                          which to color the mesh
	 * @return the input shape (whose faces have now been colored)
	 */
	public static PShape colorMesh(PShape shape, ColoringAlgorithm coloringAlgorithm, String[] colorPalette) {
		return colorMesh(shape, coloringAlgorithm, ColorUtils.hexToColor(colorPalette));
	}

	/**
	 * Computes a coloring of the given non-conforming mesh shape, returning a color
	 * class for each face of the pre-processed (noded) mesh.
	 * 
	 * @param shape             a GROUP PShape, whose children constitute the faces
	 *                          of a <b>non-conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @return a color-class map; a mapping of each noded mesh face (PShape) ->
	 *         color class (integer)
	 */
	public static Map<PShape, Integer> colorNonMesh(PShape shape, ColoringAlgorithm coloringAlgorithm) {
		final PShape mesh = PGS_Meshing.nodeNonMesh(shape);
		return colorMesh(mesh, coloringAlgorithm);
	}

	/**
	 * Computes a coloring of the given non-conforming mesh shape and colors the
	 * faces of its noded representation using the colors provided.
	 * 
	 * @param shape             a GROUP PShape, whose children constitute the faces
	 *                          of a <b>non-conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @param colorPalette      the (integer) colors with which to color the mesh
	 * @return noded representation of the input shape (whose faces have now been
	 *         colored)
	 */
	public static PShape colorNonMesh(PShape shape, ColoringAlgorithm coloringAlgorithm, int[] colorPalette) {
		final PShape mesh = PGS_Meshing.nodeNonMesh(shape);
		colorMesh(mesh, coloringAlgorithm, colorPalette);
		PGS_Conversion.setAllStrokeColor(mesh, Colors.WHITE, 2);
		return mesh;
	}

	/**
	 * Computes a coloring of the given non-conforming mesh shape and colors the
	 * faces of its noded representation using the colors provided.
	 * 
	 * @param shape             a GROUP PShape, whose children constitute the faces
	 *                          of a <b>non-conforming</b> mesh
	 * @param coloringAlgorithm coloring algorithm used to color the mesh
	 * @param colorPalette      the string colors (e.g. "#FFFFFF", or "cba5e8") with
	 *                          which to color the mesh
	 * @return noded representation of the input shape (whose faces have now been
	 *         colored)
	 */
	public static PShape colorNonMesh(PShape shape, ColoringAlgorithm coloringAlgorithm, String[] colorPalette) {
		final PShape mesh = PGS_Meshing.nodeNonMesh(shape);
		colorMesh(mesh, coloringAlgorithm, colorPalette);
		PGS_Conversion.setAllStrokeColor(mesh, Colors.WHITE, 2);
		return mesh;
	}

	private static Coloring<PShape> findColoring(PShape meshShape, ColoringAlgorithm coloringAlgorithm) {
		return findColoring(PGS_Conversion.getChildren(meshShape), coloringAlgorithm);
	}

	/**
	 * Finds a coloring for the graphable/mesh-like shape (as given by a collection
	 * of faces) using the coloring algorithm specified.
	 */
	private static Coloring<PShape> findColoring(Collection<PShape> shapes, ColoringAlgorithm coloringAlgorithm) {
		final AbstractBaseGraph<PShape, DefaultEdge> graph = PGS_Conversion.toDualGraph(shapes);
		Coloring<PShape> coloring;

		switch (coloringAlgorithm) {
			case RANDOM : // randomly ordered sequential
				coloring = new RandomGreedyColoring<>(graph, new XoRoShiRo128PlusRandom()).getColoring();
				break;
			case SMALLEST_DEGREE_LAST :
				coloring = new SmallestDegreeLastColoring<>(graph).getColoring();
				break;
			case LARGEST_DEGREE_FIRST :
				coloring = new LargestDegreeFirstColoring<>(graph).getColoring(); // Greedy Welsh-Powell
				break;
			case DSATUR :
				coloring = new SaturationDegreeColoring<>(graph).getColoring();
				break;
			case GENETIC :
				coloring = new GeneticColoring<>(graph, SEED).getColoring();
				break;
			case DBLAC :
				coloring = new DBLACColoring<>(graph, SEED).getColoring();
				break;
			case RLF_BRUTE_FORCE_4COLOR :
				int iterations = 0;
				long seed = SEED; // init as default
				do {
					coloring = new RLFColoring<>(graph, seed).getColoring();
					seed = ThreadLocalRandom.current().nextLong(); // randomise seed
					iterations++;
				} while (coloring.getNumberColors() > 4 && iterations < 250);
				break;
			case RLF :
			default :
				coloring = new RLFColoring<>(graph, SEED).getColoring(); // NOTE fixed seed of 1337
		}
		return coloring;
	}

}
