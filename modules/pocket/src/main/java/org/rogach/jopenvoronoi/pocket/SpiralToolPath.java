package org.rogach.jopenvoronoi.pocket;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.Deque;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map.Entry;
import java.util.Set;

import org.apache.commons.math3.util.FastMath;
import org.rogach.jopenvoronoi.HalfEdgeDiagram;
import org.rogach.jopenvoronoi.geometry.Edge;
import org.rogach.jopenvoronoi.geometry.EdgeType;
import org.rogach.jopenvoronoi.geometry.Point;
import org.rogach.jopenvoronoi.vertex.Vertex;

/**
 * Fills a closed 2D shape with a single continuous spiral polyline.
 *
 * <p>
 * Each component starts at the midpoint of a longest path through its
 * discretized medial tree. This balances the travel to the most distant
 * tips and limits the number of laps needed for a given maximum step-over.
 * The spiral ends on the boundary. Supply the permitted region for the
 * tool centre, including any required allowance for the cutter radius.
 *
 * <h2>Typical usage</h2>
 *
 * <pre>{@code
 * // 1. build a Voronoi diagram of the closed outline (CCW polygon)
 * VoronoiDiagram vd = new VoronoiDiagram();
 * List<Vertex> vs = new ArrayList<>();
 * for (Point p : outline) {
 * 	vs.add(vd.insertPointSite(p));
 * }
 * for (int i = 0; i < vs.size(); i++) {
 * 	vd.insertLineSite(vs.get(i), vs.get((i + 1) % vs.size()));
 * }
 *
 * // 2. reduce it to the interior medial axis (required!)
 * vd.filter(new PolygonInteriorFilter(true));
 * vd.filter(new MedialAxisFilter(0.0)); // keep all branches for boundary coverage
 *
 * // 3. spiral
 * SpiralToolPath spiral = new SpiralToolPath(vd.getDiagram());
 * spiral.setStepOver(0.01); // lap spacing, in input coordinates
 * spiral.run();
 * List<List<Point>> paths = spiral.getToolPathComponents();
 * }</pre>
 *
 * <p>
 * The constructor rejects diagrams that have not been run through
 * {@code PolygonInteriorFilter} and {@code MedialAxisFilter}. As everywhere in
 * jOpenVoronoi, input coordinates should live roughly within the unit circle.
 *
 * <h2>Knobs</h2>
 * <ul>
 * <li>{@link #setStepOver(double)} — lap spacing; the dominant visual
 * control.</li>
 * <li>{@link #setSmoothing(double)} — corner rounding from {@code 0} (raw)
 * to {@code 1} (full), default {@code 0.5}.</li>
 * <li>{@link #setSamplingLength(double)} — geometric fidelity of the
 * underlying medial-axis discretization; rarely needs changing.</li>
 * <li>{@link #setStoreLaps(boolean)} / {@link #setStoreWavefronts(boolean)} —
 * retain intermediate geometry (concentric rings), interesting both for
 * debugging and as artwork in its own right.</li>
 * </ul>
 *
 * <h2>Algorithm</h2>
 *
 * Uses the linearized construction of Held &amp; de Lorenzo (EuroCG 2017,
 * sections 3–5). A first impulse over the medial tree and its clearance
 * lines defines wavefronts. The first and last laps use distance along
 * those wavefronts to set the phase of each corner. A second impulse over
 * the tree between these two laps generates the intervening turns.
 * Optional cubic spline smoothing uses the correspondence between adjacent
 * turns to constrain the spacing of the output polylines.
 *
 * <p>
 * Intended for simple pockets (tree-like medial axis). Islands / cyclic
 * medial-axis components are not supported.
 */
public class SpiralToolPath {

	private static final double EPS = 1e-9;

	/** Maximum recursive refinement depth per seed interval of an MA edge. */
	private static final int MAX_REFINE_DEPTH = 8;
	/** Maximum number of uniform seed intervals per MA edge. */
	private static final int MAX_SEED_SEGMENTS = 512;

	private final HalfEdgeDiagram g;
	private final List<Edge> maEdges = new ArrayList<>();

	private double maxStepOver = 0.05;
	private double smoothing = 0.5;
	private double samplingLength = 0.0; // 0 = auto (step-over)
	private int samplesPerCurveEdge = 10;
	private int maxLaps = 2000;

	private boolean storeWavefronts = false;
	private boolean storeLaps = false;

	private final List<List<Point>> toolPathComponents = new ArrayList<>();
	private final List<List<Point>> rawToolPathComponents = new ArrayList<>();
	private final List<List<List<Point>>> lapComponents = new ArrayList<>();
	private final List<List<List<Point>>> wavefrontComponents = new ArrayList<>();

	/**
	 * Creates a spiral generator for the given filtered Voronoi diagram.
	 * <p>
	 * The diagram must already be reduced to the interior medial axis of the
	 * shape, i.e. both {@code vd.filter(new PolygonInteriorFilter(true))} and
	 * {@code vd.filter(new MedialAxisFilter())} must have been applied — see the
	 * class example. Anything else would spiral over the whole plane rather than
	 * the inside of the shape, so it is rejected eagerly.
	 *
	 * @param g the half-edge diagram obtained from
	 *          {@code VoronoiDiagram.getDiagram()} after filtering
	 * @throws IllegalStateException if the diagram still contains edges that the
	 *                               two required filters would have removed
	 */
	public SpiralToolPath(HalfEdgeDiagram g) {
		this.g = g;

		boolean unfilteredInterior = false;
		boolean unfilteredExterior = false;
		for (Edge e : g.edges) {
			if (!e.valid) {
				continue;
			}
			if (e.type == EdgeType.OUTEDGE) {
				unfilteredExterior = true;
			} else if (e.type == EdgeType.SEPARATOR) {
				unfilteredInterior = true;
			} else if (isMedialAxisEdge(e)) {
				maEdges.add(e);
			}
		}
		if (unfilteredExterior || unfilteredInterior) {
			throw new IllegalStateException("Diagram has not been reduced to its interior medial axis"
					+ (unfilteredExterior ? " (exterior edges are still valid; PolygonInteriorFilter missing?)" : "")
					+ (unfilteredInterior ? " (separator edges are still valid; MedialAxisFilter missing?)" : "")
					+ ". Apply vd.filter(new PolygonInteriorFilter(true)) followed by vd.filter(new MedialAxisFilter()) before building a spiral.");
		}
	}

	/**
	 * Maximum distance between neighboring laps of the spiral, in the same units
	 * as the input coordinates. This is the main visual control: smaller values
	 * give a denser spiral (and proportionally more laps and points). Default
	 * {@code 0.05}.
	 *
	 * @param stepOver lap spacing, {@code > 0}
	 */
	public void setStepOver(double stepOver) {
		if (!Double.isFinite(stepOver) || stepOver <= 0) {
			throw new IllegalArgumentException("stepOver must be > 0");
		}
		this.maxStepOver = stepOver;
	}

	/**
	 * Strength of the cubic spline approximation, from {@code 0} (return the
	 * raw spiral) to {@code 1} (maximum rounding). Default {@code 0.5}.
	 * <p>
	 * Smoothing only affects the finished polyline. It leaves the raw spiral,
	 * lap count and wavefronts unchanged. The rounding is reduced locally to
	 * preserve step-over and tapered near the boundary. The endpoints are fixed.
	 * If a safe approximation cannot be found the raw path is returned.
	 *
	 * @param smoothing smoothing strength in {@code [0, 1]}
	 */
	public void setSmoothing(double smoothing) {
		if (!Double.isFinite(smoothing) || smoothing < 0 || smoothing > 1) {
			throw new IllegalArgumentException("smoothing must be in [0, 1]");
		}
		this.smoothing = smoothing;
	}

	/**
	 * Sampling length used to discretize the medial axis: sample nodes are placed
	 * so that neither the distance between consecutive nodes nor the distance
	 * between their contact points on the shape's outline exceeds this value. The
	 * second criterion is what keeps the spiral faithful inside concave features.
	 * <p>
	 * By default ({@code 0}) the sampling length tracks the step-over,
	 * which is almost always right: fidelity automatically increases with spiral
	 * density. Set it explicitly only to trade accuracy for speed (larger values)
	 * or to sharpen very fine boundary detail (smaller values, at a roughly linear
	 * cost in time and memory).
	 *
	 * @param samplingLength sampling length in input units, or {@code 0} for
	 *                       automatic
	 */
	public void setSamplingLength(double samplingLength) {
		if (!Double.isFinite(samplingLength) || samplingLength < 0) {
			throw new IllegalArgumentException("samplingLength must be >= 0");
		}
		this.samplingLength = samplingLength;
	}

	/**
	 * Minimum number of uniform seed samples per curved medial-axis edge, refined
	 * adaptively afterwards. Straight edges are seeded from their length and the
	 * sampling length directly. Default {@code 10}; rarely needs changing since
	 * the adaptive refinement dominates the result.
	 *
	 * @param n seed sample count, {@code >= 1}
	 */
	public void setSamplesPerCurveEdge(int n) {
		if (n < 1) {
			throw new IllegalArgumentException("samplesPerCurveEdge must be >= 1");
		}
		this.samplesPerCurveEdge = n;
	}

	/**
	 * Safety valve: {@link #run()} refuses to build more laps than this per
	 * component (default {@code 2000}), which guards against an accidentally tiny
	 * step-over on a large shape. Raise it deliberately for genuinely dense work.
	 *
	 * @param maxLaps maximum lap count, {@code >= 1}
	 */
	public void setMaxLaps(int maxLaps) {
		if (maxLaps < 1) {
			throw new IllegalArgumentException("maxLaps must be >= 1");
		}
		this.maxLaps = maxLaps;
	}

	/**
	 * When enabled, {@link #run()} also retains the sampled wavefronts — the
	 * closed rings the spiral interpolates between — retrievable from
	 * {@link #getWavefrontComponents()}. Off by default (costs memory).
	 */
	public void setStoreWavefronts(boolean storeWavefronts) {
		this.storeWavefronts = storeWavefronts;
	}

	/**
	 * When enabled, {@link #run()} also retains the individual laps of the raw
	 * spiral, retrievable from {@link #getLapComponents()}. Off by default (costs
	 * memory).
	 */
	public void setStoreLaps(boolean storeLaps) {
		this.storeLaps = storeLaps;
	}

	/**
	 * Returns the finished spiral, one polyline per connected medial-axis
	 * component of the shape.
	 * <p>
	 * Each polyline starts at the balanced tree root, winds outward and ends on
	 * the shape's outline; consecutive points are close together, so it can be
	 * drawn directly as a line strip. If smoothing is enabled (default) this is
	 * the faired path; the angular raw path is available from
	 * {@link #getRawToolPathComponents()}.
	 * <p>
	 * Populated by {@link #run()}.
	 *
	 * @return one spiral polyline per component; empty before {@link #run()}
	 */
	public List<List<Point>> getToolPathComponents() {
		return toolPathComponents;
	}

	/**
	 * Returns the raw (unsmoothed) spiral, one polyline per connected medial-axis
	 * component — same geometry the smoothing stage starts from, with its faceted,
	 * angular character intact. Populated by {@link #run()} regardless of the
	 * smoothing setting.
	 *
	 * @return one raw spiral polyline per component; empty before {@link #run()}
	 */
	public List<List<Point>> getRawToolPathComponents() {
		return rawToolPathComponents;
	}

	/**
	 * Returns the individual laps of the raw spiral for each component. A lap is
	 * one full outward turn. Successive laps share their endpoint on a root
	 * clearance line, and the last lap ends on the outline. The nesting is
	 * {@code component -> lap -> polyline points}.
	 * <p>
	 * Only retained when {@link #setStoreLaps(boolean)} was enabled before
	 * {@link #run()}; otherwise this returns an empty list.
	 *
	 * @return lap polylines per component, or an empty list when lap storage is
	 *         disabled
	 */
	public List<List<List<Point>>> getLapComponents() {
		return lapComponents;
	}

	/**
	 * Returns the sampled wavefronts for each component: closed concentric rings
	 * marching from the interior to the outline, evaluated at evenly spaced times
	 * of the impulse-propagation model. The nesting is
	 * {@code component -> wavefront -> polyline points}, ordered inside-out.
	 * <p>
	 * Only retained when {@link #setStoreWavefronts(boolean)} was enabled before
	 * {@link #run()}; otherwise this returns an empty list.
	 *
	 * @return wavefront polylines per component, or an empty list when wavefront
	 *         storage is disabled
	 */
	public List<List<List<Point>>> getWavefrontComponents() {
		return wavefrontComponents;
	}

	/**
	 * Computes the spiral(s). Results are exposed through
	 * {@link #getToolPathComponents()} (and the other getters); calling this again
	 * after changing settings recomputes everything from scratch.
	 *
	 * @throws IllegalArgumentException if the configured step-over would require
	 *                                  more than {@link #setMaxLaps(int)} laps
	 *                                  or a component contains a cycle
	 */
	public void run() {
		toolPathComponents.clear();
		rawToolPathComponents.clear();
		lapComponents.clear();
		wavefrontComponents.clear();

		double lambda = Math.max((samplingLength > 0) ? samplingLength : maxStepOver, 1e-6);

		List<List<Edge>> components = findMedialAxisComponents();
		for (List<Edge> component : components) {
			if (component.isEmpty()) {
				continue;
			}

			// Reject impossibly small step-overs before adaptive sampling.
			// Even a perfectly balanced tree spans at least half any chord.
			for (Edge edge : component) {
				if (distance(edge.source.position, edge.target.position) > 2 * maxStepOver * maxLaps) {
					throw new IllegalArgumentException("Requested step-over requires more than " + maxLaps + " laps");
				}
			}

			Set<Edge> componentCanonicalSet = identitySet();
			componentCanonicalSet.addAll(component);

			DiscreteNode root = buildDiscreteTree(component, componentCanonicalSet, lambda);
			sortChildrenByEmbedding(root);
			List<DiscreteEdge> edges = depthFirstEdges(root);
			propagate(edges);

			double count = Math.max(1, Math.ceil(root.height / maxStepOver));
			if (count > maxLaps) {
				throw new IllegalArgumentException("Requested step-over creates too many laps: " + count + " (height=" + root.height
						+ ", maxStepOver=" + maxStepOver + ")");
			}
			int m = (int) count;
			if (storeWavefronts) {
				List<List<Point>> fronts = new ArrayList<>();
				for (int i = 0; i <= m; i++) {
					fronts.add(wavefront(edges, i / (double) m));
				}
				wavefrontComponents.add(fronts);
			}

			List<TreePosition> boundary = new ArrayList<>();
			List<TreePosition> connected = buildSpiral(edges, m, boundary);
			List<Point> raw = toPoints(connected);
			rawToolPathComponents.add(raw);
			toolPathComponents.add(smoothing > 0 ? new SpiralSpline(connected, maxStepOver, smoothing).fit(boundary, this::hasCrossings)
					: new ArrayList<>(raw));
		}
	}

	// -------------------------------------------------------------------------
	// Build discrete tree
	// -------------------------------------------------------------------------

	private DiscreteNode buildDiscreteTree(List<Edge> component, Set<Edge> componentCanonicalSet, double lambda) {
		Vertex rootVertex = component.get(0).source;
		DiscreteNode root = createVertexNode(rootVertex, componentCanonicalSet);

		Set<Vertex> visited = identitySet();
		visited.add(rootVertex);

		Deque<VertexFrame> stack = new ArrayDeque<>();
		stack.push(new VertexFrame(rootVertex, root));

		while (!stack.isEmpty()) {
			VertexFrame frame = stack.pop();
			Vertex v = frame.vertex;
			DiscreteNode discreteParent = frame.node;

			for (Edge oe : v.outEdges) {
				Edge canonical = canonicalRepresentative(oe, componentCanonicalSet);
				if (canonical == null) {
					continue;
				}

				Vertex neighbor = otherEndpoint(canonical, v);
				if (neighbor == null || visited.contains(neighbor)) {
					continue;
				}

				Edge oriented = orientFrom(canonical, v);
				if (oriented == null) {
					continue;
				}

				DiscreteNode prev = discreteParent;
				for (double u : interiorSampleParams(oriented, lambda)) {
					DiscreteNode sampleNode = createSampleNode(oriented, u);
					prev = connectOrMerge(prev, sampleNode, oriented);
				}

				DiscreteNode childVertexNode = createVertexNode(neighbor, componentCanonicalSet);
				// connectOrMerge may merge childVertexNode into prev (coincident
				// vertices, e.g. multi-way junctions built from zero-length edges);
				// the surviving node must carry the traversal or the subtree behind
				// the junction ends up disconnected from the root.
				prev = connectOrMerge(prev, childVertexNode, oriented);

				visited.add(neighbor);
				stack.push(new VertexFrame(neighbor, prev));
			}
		}

		if (visited.size() != component.size() + 1) {
			throw new IllegalArgumentException("Spiral requires a tree. Pockets with islands must be bridged first.");
		}
		root = balance(root);
		attachClearanceLeaves(root);
		return root;
	}

	// -------------------------------------------------------------------------
	// Adaptive MA-edge discretization (thesis section 3.5)
	// -------------------------------------------------------------------------

	private boolean isSampleable(EdgeType type) {
		return type == EdgeType.LINE || type == EdgeType.LINELINE || type == EdgeType.PARA_LINELINE || type == EdgeType.PARABOLA;
	}

	/**
	 * Returns interior parameters (strictly between 0 and 1, ascending) at which
	 * the given oriented MA edge should be sampled. The edge is first seeded
	 * uniformly from its chord length (curved edges additionally honour
	 * {@link #setSamplesPerCurveEdge(int)}), then every interval is refined
	 * recursively while either the MA chord or the spacing of the boundary touch
	 * points of its endpoints exceeds {@code lambda}. The touch-point criterion is
	 * what keeps the discretization dense around concave boundary features.
	 */
	private List<Double> interiorSampleParams(Edge e, double lambda) {
		if (!isSampleable(e.type)) {
			return Collections.emptyList();
		}

		double chord = distance(e.source.position, e.target.position);
		int seed = (int) Math.ceil(chord / lambda);
		if (e.type == EdgeType.PARABOLA) {
			seed = Math.max(seed, samplesPerCurveEdge);
		}
		seed = Math.max(1, Math.min(seed, MAX_SEED_SEGMENTS));

		List<Double> out = new ArrayList<>();
		EdgeSample prev = edgeSample(e, 0.0);
		for (int i = 1; i <= seed; i++) {
			double u = i / (double) seed;
			EdgeSample cur = edgeSample(e, u);
			refine(e, prev, cur, lambda, 0, out);
			if (i < seed) {
				out.add(u);
			}
			prev = cur;
		}
		return out;
	}

	private void refine(Edge e, EdgeSample s0, EdgeSample s1, double lambda, int depth, List<Double> out) {
		if (depth >= MAX_REFINE_DEPTH || !needsSplit(s0, s1, lambda)) {
			return;
		}
		double um = 0.5 * (s0.u + s1.u);
		EdgeSample mid = edgeSample(e, um);
		refine(e, s0, mid, lambda, depth + 1, out);
		out.add(um);
		refine(e, mid, s1, lambda, depth + 1, out);
	}

	private boolean needsSplit(EdgeSample s0, EdgeSample s1, double lambda) {
		if (distance(s0.point, s1.point) > lambda) {
			return true;
		}
		if (distance(s0.touchA, s1.touchA) > lambda) {
			return true;
		}
		return distance(s0.touchB, s1.touchB) > lambda;
	}

	private EdgeSample edgeSample(Edge e, double u) {
		EdgeSample s = new EdgeSample();
		s.u = u;
		s.point = e.micSample(u).getKey();
		Point[] tp = e.micTouchPoints(u);
		s.touchA = tp[0];
		s.touchB = tp[1];
		return s;
	}

	private static final class EdgeSample {
		double u;
		Point point;
		Point touchA;
		Point touchB;
	}

	private static final class VertexFrame {
		final Vertex vertex;
		final DiscreteNode node;

		VertexFrame(Vertex vertex, DiscreteNode node) {
			this.vertex = vertex;
			this.node = node;
		}
	}

	private DiscreteNode createVertexNode(Vertex v, Set<Edge> componentCanonicalSet) {
		DiscreteNode n = new DiscreteNode();
		n.point = v.position;
		n.clearance = v.dist();

		for (Edge oe : v.outEdges) {
			Edge canonical = canonicalRepresentative(oe, componentCanonicalSet);
			if (canonical == null || !isSampleable(oe.type)) {
				continue;
			}
			addTouchPoints(n.touchPoints, oe.micTouchPoints(0.0));
		}

		return n;
	}

	private DiscreteNode createSampleNode(Edge e, double u) {
		Entry<Point, Double> sample = e.micSample(u);

		DiscreteNode n = new DiscreteNode();
		n.point = sample.getKey();
		n.clearance = sample.getValue();
		addTouchPoints(n.touchPoints, e.micTouchPoints(u));

		return n;
	}

	private DiscreteNode connectOrMerge(DiscreteNode parent, DiscreteNode child, Edge generator) {
		double len = distance(parent.point, child.point);

		if (len <= EPS) {
			addTouchPoints(parent.touchPoints, child.touchPoints.toArray(new Point[0]));
			return parent;
		}
		link(parent, child, generator);
		return child;
	}

	// The tree centre is halfway along a weighted diameter. Two farthest-point
	// sweeps suffice. Include the terminal clearance even on a pruned axis.
	private DiscreteNode balance(DiscreteNode root) {
		DiscreteNode end = farthest(root);
		reroot(end);
		DiscreteNode other = farthest(end);
		double remaining = (other.distanceFromRoot + end.clearance + other.clearance) / 2 - other.clearance;
		while (other.parent != null && remaining >= other.parentEdge.length - EPS) {
			remaining -= other.parentEdge.length;
			other = other.parent;
		}
		if (remaining <= EPS || other.parent == null) {
			reroot(other);
			return other;
		}

		// Split a chord, projecting the new centre onto both generating sites
		// so that the root has its own clearance lines, including the lap seam.
		DiscreteEdge chord = other.parentEdge;
		DiscreteNode parent = other.parent;
		DiscreteNode center = new DiscreteNode();
		center.point = interpolate(other.point, parent.point, remaining / chord.length);
		Point a = chord.generator.face.getSite().apexPoint(center.point);
		Point b = chord.generator.twin.face.getSite().apexPoint(center.point);
		addTouchPoints(center.touchPoints, new Point[] { a, b });
		center.clearance = Math.min(distance(center.point, a), distance(center.point, b));
		parent.children.remove(chord);
		reroot(parent);
		link(center, parent, chord.generator);
		link(center, other, chord.generator);
		return center;
	}

	private DiscreteNode farthest(DiscreteNode root) {
		root.distanceFromRoot = 0;
		DiscreteNode best = root;
		for (DiscreteEdge e : depthFirstEdges(root)) {
			e.child.distanceFromRoot = e.parent.distanceFromRoot + e.length;
			if (e.child.distanceFromRoot + e.child.clearance > best.distanceFromRoot + best.clearance) {
				best = e.child;
			}
		}
		return best;
	}

	private void reroot(DiscreteNode node) {
		DiscreteEdge edge = node.parentEdge;
		node.parent = null;
		node.parentEdge = null;
		while (edge != null) {
			DiscreteNode parent = edge.parent;
			DiscreteEdge next = parent.parentEdge;
			parent.children.remove(edge);
			link(node, parent, edge.generator);
			node = parent;
			edge = next;
		}
	}

	private void link(DiscreteNode parent, DiscreteNode child, Edge generator) {
		DiscreteEdge edge = new DiscreteEdge();
		edge.parent = parent;
		edge.child = child;
		edge.generator = generator;
		edge.length = distance(parent.point, child.point);
		edge.to = edge.length;
		child.parent = parent;
		child.parentEdge = edge;
		parent.children.add(edge);
	}

	private void attachClearanceLeaves(DiscreteNode root) {
		List<DiscreteNode> nodes = new ArrayList<>();
		nodes.add(root);
		for (DiscreteEdge e : depthFirstEdges(root)) {
			nodes.add(e.child);
		}
		for (DiscreteNode center : nodes) {
			for (Point tp : center.touchPoints) {
				if (distance(center.point, tp) > EPS) {
					DiscreteNode leaf = new DiscreteNode();
					leaf.point = tp;
					link(center, leaf, null);
				}
			}
		}
	}

	// -------------------------------------------------------------------------
	// Tree ordering / height / times
	// -------------------------------------------------------------------------

	private void sortChildrenByEmbedding(DiscreteNode root) {
		Deque<DiscreteNode> stack = new ArrayDeque<>();
		stack.push(root);

		while (!stack.isEmpty()) {
			DiscreteNode node = stack.pop();

			if (node.children.size() > 1) {
				if (node.parent == null) {
					for (DiscreteEdge e : node.children) {
						e.sortKey = angleOf(node.point, e.child.point);
					}
				} else {
					final double base = angleOf(node.point, node.parent.point);
					for (DiscreteEdge e : node.children) {
						e.sortKey = ccwDelta(base, angleOf(node.point, e.child.point));
					}
				}
				node.children.sort(Comparator.comparingDouble(e -> e.sortKey));
			}

			for (DiscreteEdge e : node.children) {
				stack.push(e.child);
			}
		}

		// Put a root clearance line first. It is traversed at both ends
		// of every lap. Cutting the order on an MA branch would split a subtree.
		for (int i = 0; i < root.children.size(); i++) {
			if (root.children.get(i).generator == null) {
				Collections.rotate(root.children, -i);
				return;
			}
		}
		throw new IllegalStateException("Medial tree has no root clearance line");
	}

	private List<DiscreteEdge> depthFirstEdges(DiscreteNode root) {
		List<DiscreteEdge> order = new ArrayList<>();
		Deque<DiscreteNode> stack = new ArrayDeque<>();
		stack.push(root);
		while (!stack.isEmpty()) {
			DiscreteNode node = stack.pop();
			if (node.parentEdge != null) {
				order.add(node.parentEdge);
			}
			for (int i = node.children.size() - 1; i >= 0; i--) {
				stack.push(node.children.get(i).child);
			}
		}
		return order;
	}

	/**
	 * Propagate an impulse over the active part [from, to] of each edge.
	 * Initially this is the whole tree. For the second propagation the ends
	 * are clipped to the first and last spiral laps (EuroCG 2017, section 5).
	 */
	private void propagate(List<DiscreteEdge> edges) {
		for (DiscreteEdge e : edges) {
			e.parent.height = 0;
		}
		for (int i = edges.size() - 1; i >= 0; i--) {
			DiscreteEdge e = edges.get(i);
			e.parent.height = Math.max(e.parent.height, e.to - e.from + e.child.height);
		}
		for (DiscreteEdge e : edges) {
			double length = e.to - e.from;
			double height = e.child.height;
			e.child.time = height == 0 ? 1 : (length + e.parent.time * height) / (length + height);
		}
	}

	private List<Point> wavefront(List<DiscreteEdge> edges, double time) {
		List<Point> points = new ArrayList<>();
		for (DiscreteEdge e : edges) {
			if (e.active(time)) {
				appendPoint(points, e.at(time).point);
			}
		}
		appendPoint(points, points.get(0));
		return points;
	}

	/**
	 * Assign each corner its fractional distance around a closed wavefront.
	 * A single active edge represents every leaf below it. In reverse DFS
	 * order the first child supplies the earliest candidate on each trunk.
	 */
	private void assignPhases(List<DiscreteEdge> edges, double time, boolean first) {
		Point seam = edges.get(0).at(time).point;
		Point previous = seam;
		double length = 0;
		for (DiscreteEdge e : edges) {
			if (e.active(time)) {
				Point corner = e.at(time).point;
				length += distance(previous, corner);
				previous = corner;
			}
			e.phase = length;
		}
		length += distance(previous, seam);
		for (int i = edges.size() - 1; i >= 0; i--) {
			DiscreteEdge e = edges.get(i);
			if (e.child.time < time) {
				e.phase = e.child.children.get(0).phase;
			} else {
				e.phase = length > EPS ? e.phase / length : 0;
			}
			if (first) {
				e.firstPhase = e.phase;
			}
		}
	}

	private List<TreePosition> buildSpiral(List<DiscreteEdge> edges, int m, List<TreePosition> boundary) {
		DiscreteEdge seam = edges.get(0);
		assignPhases(edges, 1.0 / m, true);
		assignPhases(edges, 1, false);

		// Stop at the first candidate on a shared edge. All its descendants
		// start from the same corner. Limit the time to the outer candidate
		// to (m - 1)/m, so each of the m - 1 intervening steps fits the budget.
		for (DiscreteEdge e : edges) {
			DiscreteEdge parent = e.parent.parentEdge;
			if (parent != null && parent.firstReached) {
				e.firstPhase = parent.firstPhase;
			}
			double firstTime = e.firstPhase / m;
			double lastTime = (m - 1 + Math.min(e.firstPhase, e.phase)) / m;
			boolean pastLast = parent != null && parent.lastReached;
			e.firstReached = firstTime <= e.child.time;
			e.lastReached = pastLast || lastTime <= e.child.time;
			double firstOffset = e.offset(firstTime);
			e.to = pastLast ? 0 : e.offset(lastTime);
			e.from = firstOffset;
		}

		// Emit each corner once, in embedding order, even when thousands of
		// clearance lines share part of the same branch.
		List<List<TreePosition>> laps = new ArrayList<>(m);
		for (int i = 0; i < m; i++) {
			List<TreePosition> lap = new ArrayList<>();
			TreePosition start = seam.position(seam.length * i / m);
			start.inner = i == 0 ? start : laps.get(i - 1).get(0);
			lap.add(start);
			laps.add(lap);
		}
		TreePosition endPoint = seam.position(seam.length);
		endPoint.inner = laps.get(m - 1).get(0);
		// Treat the boundary as a stationary outer turn. Its two copies
		// of the seam point correspond to opposite ends of the last lap.
		boundary.add(endPoint);
		if (m > 1) {
			propagate(edges);
		}
		for (int j = 1; j < edges.size(); j++) {
			DiscreteEdge e = edges.get(j);
			if (m == 1) {
				if (e.to > 0 && e.lastReached) {
					addCorner(laps, 0, e.position(e.to));
				}
			} else if (e.to > e.from) {
				int start = (int) Math.ceil(e.parent.time * (m - 1));
				int end = (int) Math.ceil(e.child.time * (m - 1));
				for (int i = start; i < end; i++) {
					addCorner(laps, i, e.at(i / (double) (m - 1)));
				}
				if (e.lastReached) {
					addCorner(laps, m - 1, e.position(e.to));
				}
			}
			if (smoothing > 0 && e.child.children.isEmpty()) {
				TreePosition contact = e.position(e.length);
				contact.inner = last(laps.get(m - 1));
				boundary.add(contact);
			}
		}
		for (int i = 0; i < m; i++) {
			laps.get(i).add(i + 1 < m ? laps.get(i + 1).get(0) : endPoint);
		}
		TreePosition close = seam.position(seam.length);
		close.inner = endPoint;
		boundary.add(close);
		if (storeLaps) {
			lapComponents.add(toPointChains(laps));
		}
		return connectLaps(laps);
	}

	// In DFS order the previous turn has already reached this branch.
	// At a fork several successive corners can share the same inner corner.
	private static void addCorner(List<List<TreePosition>> laps, int i, TreePosition corner) {
		corner.inner = i == 0 ? laps.get(0).get(0) : last(laps.get(i - 1));
		laps.get(i).add(corner);
	}

	private static TreePosition last(List<TreePosition> lap) {
		return lap.get(lap.size() - 1);
	}

	// A distance budget alone cannot prevent two close turns from crossing.
	// Check segments (including against the input line sites), using bounding
	// boxes over contiguous subchains to skip distant parts of the spiral.
	private boolean hasCrossings(List<Point> points) {
		SegmentRange index = new SegmentRange(points, 0, points.size() - 1);
		for (int i = 0; i + 1 < points.size(); i++) {
			if (index.intersects(points, points.get(i), points.get(i + 1), i + 2, points.size() - 1)) {
				return true;
			}
		}
		Point end = points.get(points.size() - 1);
		for (Edge e : g.edges) {
			if (e.type == EdgeType.LINESITE && e.insertedDirection) {
				Point a = e.source.position;
				Point b = e.target.position;
				// Only the final segment may touch the site it finishes on.
				int limit = points.size() - 1;
				if (distance(end, e.face.getSite().apexPoint(end)) <= EPS) {
					limit--;
				}
				if (index.intersects(points, a, b, 0, limit)) {
					return true;
				}
			}
		}
		return false;
	}

	private static final class SegmentRange {
		final int start, end;
		final SegmentRange left, right;
		double minX = Double.POSITIVE_INFINITY, minY = Double.POSITIVE_INFINITY;
		double maxX = Double.NEGATIVE_INFINITY, maxY = Double.NEGATIVE_INFINITY;

		SegmentRange(List<Point> points, int start, int end) {
			this.start = start;
			this.end = end;
			if (end - start > 8) {
				int mid = (start + end) / 2;
				left = new SegmentRange(points, start, mid);
				right = new SegmentRange(points, mid, end);
				minX = Math.min(left.minX, right.minX);
				minY = Math.min(left.minY, right.minY);
				maxX = Math.max(left.maxX, right.maxX);
				maxY = Math.max(left.maxY, right.maxY);
			} else {
				left = right = null;
				for (int i = start; i <= end; i++) {
					Point p = points.get(i);
					minX = Math.min(minX, p.x);
					minY = Math.min(minY, p.y);
					maxX = Math.max(maxX, p.x);
					maxY = Math.max(maxY, p.y);
				}
			}
		}

		boolean intersects(List<Point> points, Point a, Point b, int from, int to) {
			if (end <= from || start >= to || Math.min(a.x, b.x) > maxX || Math.max(a.x, b.x) < minX
					|| Math.min(a.y, b.y) > maxY || Math.max(a.y, b.y) < minY) {
				return false;
			}
			if (left != null) {
				return left.intersects(points, a, b, from, to) || right.intersects(points, a, b, from, to);
			}
			for (int i = Math.max(start, from); i < Math.min(end, to); i++) {
				Point c = points.get(i);
				Point d = points.get(i + 1);
				if (Math.max(c.x, d.x) >= Math.min(a.x, b.x) && Math.min(c.x, d.x) <= Math.max(a.x, b.x)
						&& Math.max(c.y, d.y) >= Math.min(a.y, b.y) && Math.min(c.y, d.y) <= Math.max(a.y, b.y)
						&& side(a, b, c) * side(a, b, d) <= 0 && side(c, d, a) * side(c, d, b) <= 0) {
					return true;
				}
			}
			return false;
		}

		private static double side(Point a, Point b, Point p) {
			return (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
		}
	}

	// -------------------------------------------------------------------------
	// Components
	// -------------------------------------------------------------------------

	private List<List<Edge>> findMedialAxisComponents() {
		List<Edge> canonical = canonicalEdges();
		Set<Edge> canonicalSet = identitySet();
		canonicalSet.addAll(canonical);

		List<List<Edge>> out = new ArrayList<>();
		Set<Edge> seen = identitySet();

		for (Edge start : canonical) {
			if (seen.contains(start)) {
				continue;
			}

			List<Edge> comp = new ArrayList<>();
			Deque<Edge> stack = new ArrayDeque<>();
			stack.push(start);

			while (!stack.isEmpty()) {
				Edge e = stack.pop();
				if (seen.contains(e)) {
					continue;
				}
				seen.add(e);
				comp.add(e);

				for (Vertex v : new Vertex[] { e.source, e.target }) {
					for (Edge oe : v.outEdges) {
						Edge c = canonicalRepresentative(oe, canonicalSet);
						if (c != null && !seen.contains(c)) {
							stack.push(c);
						}
					}
				}
			}

			out.add(comp);
		}

		return out;
	}

	private List<Edge> canonicalEdges() {
		List<Edge> out = new ArrayList<>();
		Set<Edge> seen = identitySet();

		for (Edge e : maEdges) {
			if (seen.contains(e)) {
				continue;
			}
			out.add(e);
			seen.add(e);
			if (e.twin != null) {
				seen.add(e.twin);
			}
		}
		return out;
	}

	private Edge canonicalRepresentative(Edge e, Set<Edge> canonicalSet) {
		if (e == null || !isMedialAxisEdge(e)) {
			return null;
		}
		if (canonicalSet.contains(e)) {
			return e;
		}
		if (e.twin != null && canonicalSet.contains(e.twin)) {
			return e.twin;
		}
		return null;
	}

	private boolean isMedialAxisEdge(Edge e) {
		return e.valid && e.type != EdgeType.LINESITE && e.type != EdgeType.NULLEDGE && e.type != EdgeType.OUTEDGE;
	}

	// -------------------------------------------------------------------------
	// Output conversion
	// -------------------------------------------------------------------------

	private List<List<Point>> toPointChains(List<List<TreePosition>> chains) {
		List<List<Point>> out = new ArrayList<>(chains.size());
		for (List<TreePosition> chain : chains) {
			out.add(toPoints(chain));
		}
		return out;
	}

	private List<Point> toPoints(List<TreePosition> chain) {
		List<Point> pts = new ArrayList<>(chain.size());
		for (TreePosition p : chain) {
			appendPoint(pts, p.point);
		}
		return pts;
	}

	private List<TreePosition> connectLaps(List<List<TreePosition>> laps) {
		List<TreePosition> out = new ArrayList<>();
		for (List<TreePosition> lap : laps) {
			for (TreePosition p : lap) {
				if (p.point == null) {
					continue;
				}
				if (out.isEmpty() || distance(out.get(out.size() - 1).point, p.point) > EPS) {
					out.add(p);
				}
				p.index = out.size() - 1;
			}
		}
		return out;
	}

	private void appendPoint(List<Point> out, Point p) {
		if (p == null) {
			return;
		}
		if (out.isEmpty() || distance(out.get(out.size() - 1), p) > EPS) {
			out.add(p);
		}
	}

	// -------------------------------------------------------------------------
	// Geometry helpers
	// -------------------------------------------------------------------------

	private void addTouchPoints(List<Point> target, Point[] pts) {
		if (pts == null) {
			return;
		}
		outer: for (Point p : pts) {
			if (p == null) {
				continue;
			}
			for (Point q : target) {
				if (distance(p, q) <= EPS) {
					continue outer;
				}
			}
			target.add(p);
		}
	}

	private Vertex otherEndpoint(Edge e, Vertex v) {
		if (e.source == v)
			return e.target;
		if (e.target == v)
			return e.source;
		return null;
	}

	private Edge orientFrom(Edge e, Vertex from) {
		if (e.source == from)
			return e;
		if (e.target == from)
			return e.twin;
		return null;
	}

	private static double distance(Point a, Point b) {
		double dx = a.x - b.x;
		double dy = a.y - b.y;
		return Math.sqrt(dx * dx + dy * dy);
	}

	private static Point interpolate(Point a, Point b, double t) {
		return new Point(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
	}

	private static double angleOf(Point from, Point to) {
		return FastMath.atan2(to.y - from.y, to.x - from.x);
	}

	private static double ccwDelta(double base, double angle) {
		double d = (angle - base) % (2 * Math.PI);
		return d < 0 ? d + 2 * Math.PI : d;
	}

	private static <T> Set<T> identitySet() {
		return Collections.newSetFromMap(new IdentityHashMap<>());
	}

	// -------------------------------------------------------------------------
	// Internal data
	// -------------------------------------------------------------------------

	private static class DiscreteNode {
		Point point;
		double clearance;
		final List<Point> touchPoints = new ArrayList<>();
		DiscreteNode parent;
		DiscreteEdge parentEdge;
		final List<DiscreteEdge> children = new ArrayList<>();

		double distanceFromRoot;
		double height;
		double time;
	}

	private static class DiscreteEdge {
		DiscreteNode parent;
		DiscreteNode child;
		Edge generator; // null for a clearance line
		double length;
		double sortKey;
		double firstPhase;
		double phase;
		boolean firstReached;
		boolean lastReached;
		double from;
		double to;

		boolean active(double time) {
			return time <= child.time && (time > parent.time || time == 0 && parent.parent == null);
		}

		double offset(double time) {
			if (time <= parent.time) {
				return from;
			}
			if (time >= child.time) {
				return to;
			}
			return from + (to - from) * ((time - parent.time) / (child.time - parent.time));
		}

		TreePosition at(double time) {
			return position(offset(time));
		}

		TreePosition position(double offset) {
			TreePosition p = new TreePosition();
			p.point = offset == 0 ? parent.point : offset == length ? child.point : interpolate(parent.point, child.point, offset / length);
			p.clearance = Math.max(0, Math.max(parent.clearance - offset, child.clearance - (length - offset)));
			return p;
		}
	}

	static final class TreePosition {
		TreePosition inner; // matching corner one lap inward
		int index; // position in the connected, deduplicated raw path
		Point point;
		double clearance;
	}
}
