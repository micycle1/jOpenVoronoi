package org.rogach.jopenvoronoi.pocket;

import java.util.ArrayList;
import java.util.List;
import java.util.function.Predicate;

import org.rogach.jopenvoronoi.geometry.Point;
import org.rogach.jopenvoronoi.pocket.SpiralToolPath.TreePosition;

/**
 * A cubic spline implementation of the approximation suggested by Held
 * and de Lorenzo (EuroCG 2017). Each bend contributes a displacement
 * towards the inside of its turn. The supports and fitting procedure here
 * are specific to this implementation.
 * The spline is sampled because the public tool path consists of segments.
 */
final class SpiralSpline {
	private static final double EPS = 1e-9;
	private static final int MAX_ATTEMPTS = 14;
	private static final int TARGET_EXTRA_SAMPLES = 500_000;
	private final List<TreePosition> path;
	private final double[] arc;
	private final double[] width;
	// Change of unit tangent at each corner and unused step-over to its inner neighbour.
	private final Point[] turn;
	private final double[] slack;
	private final double step;
	private final double spacing;

	SpiralSpline(List<TreePosition> path, double step, double strength) {
		this.path = path;
		this.step = step;
		int n = path.size();
		arc = new double[n];
		width = new double[n];
		turn = new Point[n];
		slack = new double[n];
		Point previous = null;
		for (int i = 1; i < n; i++) {
			TreePosition a = path.get(i - 1);
			TreePosition b = path.get(i);
			slack[i] = slack(b);
			Point delta = b.point.sub(a.point);
			double d = delta.norm();
			arc[i] = arc[i - 1] + d;
			Point tangent = delta.mult(1 / d);
			if (previous != null) {
				turn[i - 1] = tangent.sub(previous);
				// Full strength rounds an isolated hairpin by at most half a step.
				width[i - 1] = Math.min(1.5 * step * strength, 2 * a.clearance);
			}
			previous = tangent;
		}
		double length = arc[n - 1];
		spacing = Math.max(Math.min(step / 12, length / 128), length / TARGET_EXTRA_SAMPLES);
	}

	List<Point> fit(List<TreePosition> boundary, Predicate<List<Point>> crosses) {
		for (TreePosition contact : boundary) {
			int i = contact.inner.index;
			width[i] = Math.min(width[i], 2 * slack(contact));
		}
		for (int attempt = 0; attempt < MAX_ATTEMPTS; attempt++) {
			// A bend's maximum displacement in isolation is w/3. Allow the
			// supports to differ by twice the available slack, leaving room
			// for overlapping bends. The segment test below checks the result.
			for (int i = path.size() - 1; i > 0; i--) {
				int inner = path.get(i).inner.index;
				width[inner] = Math.min(width[inner], width[i] + 2 * slack[i]);
			}
			for (int i = 1; i < path.size(); i++) {
				int inner = path.get(i).inner.index;
				width[i] = Math.min(width[i], width[inner] + 2 * slack[i]);
			}
			taper();
			Samples samples = sample();
			if (!withinStep(samples, boundary, attempt)) {
				continue;
			}
			if (!crosses.test(samples.points)) {
				return samples.points;
			}
			// A fold within a lap can still occur in a narrow neck.
			for (int i = 1; i + 1 < width.length; i++) {
				width[i] *= 0.5;
			}
		}
		List<Point> raw = new ArrayList<>(path.size());
		for (TreePosition p : path) {
			raw.add(p.point);
		}
		return raw;
	}

	private double slack(TreePosition p) {
		return Math.max(0, step - p.point.distance(p.inner.point));
	}

	// Limit how quickly the support of neighbouring bends can change.
	// A zero width pins a point and excludes all other bends from it.
	private void taper() {
		for (int i = 1; i < width.length; i++) {
			width[i] = Math.min(width[i], width[i - 1] + 0.5 * (arc[i] - arc[i - 1]));
		}
		for (int i = width.length - 2; i >= 0; i--) {
			width[i] = Math.min(width[i], width[i + 1] + 0.5 * (arc[i + 1] - arc[i]));
		}
	}

	/**
	 * In arc-length coordinates the raw polyline is a sum of linear ramps,
	 * weighted by changes of unit tangent. Replace each ramp max(0,t) by
	 *
	 * <pre>
	 * max(0,t) + max(0,w-|t|)^3 / (6 w^2).
	 * </pre>
	 *
	 * This is the second integral of a triangular B-spline of support [-w,w].
	 * The derivative jump at zero cancels and the second derivative is
	 * continuous, including at both joins. Overlapping bends add linearly.
	 */
	private Samples sample() {
		Samples result = new Samples();
		result.points.add(path.get(0).point);
		for (int i = 1; i < path.size(); i++) {
			double d = arc[i] - arc[i - 1];
			// Sample tight turns more finely, retaining uniform parameter
			// intervals within each raw edge for the step-over check.
			double local = Math.min(sampleSpacing(i - 1), sampleSpacing(i));
			int count = Math.max(1, (int) Math.ceil(d / local));
			for (int j = 1; j <= count; j++) {
				double u = j / (double) count;
				Point a = path.get(i - 1).point;
				Point b = path.get(i).point;
				Point raw = j == count ? b : interpolate(a, b, u);
				double s = arc[i - 1] + d * u;
				double x = raw.x;
				double y = raw.y;
				// Tapering makes the support endpoints monotone, so the first
				// inactive bend in either direction ends the search.
				for (int dir = -1; dir <= 1; dir += 2) {
					for (int k = dir < 0 ? i - 1 : i; k > 0 && k < width.length - 1; k += dir) {
						double w = width[k];
						double t = Math.abs(s - arc[k]);
						if (t >= w) {
							break;
						}
						double f = 1 - t / w;
						double scale = w * f * f * f / 6;
						x += scale * turn[k].x;
						y += scale * turn[k].y;
					}
				}
				result.points.add(new Point(x, y));
			}
			result.index[i] = result.points.size() - 1;
		}
		return result;
	}

	private double sampleSpacing(int i) {
		if (turn[i] == null || turn[i].normSq() < 0.25 || width[i] <= EPS) {
			return spacing;
		}
		return Math.max(spacing / 4, Math.min(spacing, width[i] / 4));
	}

	private final class Samples {
		final List<Point> points = new ArrayList<>();
		final int[] index = new int[path.size()];
	}

	/**
	 * Walk the two matched polylines at the same fractional progress on each
	 * pair of raw edges. Between sample events both positions are affine, so
	 * the distance is convex and its maximum occurs at an event. This checks
	 * whole segments, including when a branch splits and one side stands still.
	 */
	private boolean withinStep(Samples samples, List<TreePosition> boundary, int attempt) {
		boolean valid = true;
		for (int i = 1; i < path.size(); i++) {
			int a = path.get(i - 1).inner.index;
			int b = path.get(i).inner.index;
			if (!withinStep(samples.points, samples.index[i - 1], samples.index[i], samples, a, b)) {
				restrict(i - 1, i, attempt);
				restrict(a, b, attempt);
				valid = false;
			}
		}
		// The last turn must also cover the fixed, discretized boundary.
		for (int i = 1; i < boundary.size(); i++) {
			TreePosition p = boundary.get(i - 1);
			TreePosition q = boundary.get(i);
			int a = p.inner.index;
			int b = q.inner.index;
			if (!withinStep(List.of(p.point, q.point), 0, 1, samples, a, b)) {
				restrict(a, b, attempt);
				valid = false;
			}
		}
		return valid;
	}

	private boolean withinStep(List<Point> outer, int start, int end, Samples samples, int a, int b) {
		int inner = samples.index[a];
		assert b >= a : "Lap correspondence must preserve traversal order";
		int size = samples.index[b] - inner;
		int count = end - start;
		for (int i = 0; i <= count; i++) {
			Point p = at(samples.points, inner, size, i / (double) count);
			if (outer.get(start + i).distance(p) > step + EPS) {
				return false;
			}
		}
		for (int i = 1; i < size; i++) {
			Point q = at(outer, start, count, i / (double) size);
			if (samples.points.get(inner + i).distance(q) > step + EPS) {
				return false;
			}
		}
		return true;
	}

	private static Point at(List<Point> points, int start, int count, double u) {
		double t = u * count;
		int i = (int) t;
		if (i == t) {
			return points.get(start + i);
		}
		return interpolate(points.get(start + i), points.get(start + i + 1), t - i);
	}

	private static Point interpolate(Point a, Point b, double u) {
		return new Point(a.x + (b.x - a.x) * u, a.y + (b.y - a.y) * u);
	}

	private void restrict(int a, int b, int attempt) {
		for (int i = a; i <= b; i++) {
			width[i] = attempt >= MAX_ATTEMPTS - 4 ? 0 : width[i] * 0.8;
		}
	}
}
