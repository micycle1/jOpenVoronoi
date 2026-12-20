package org.rogach.jopenvoronoi.pocket;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

import javax.imageio.ImageIO;

import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.rogach.jopenvoronoi.VoronoiDiagram;
import org.rogach.jopenvoronoi.filter.MedialAxisFilter;
import org.rogach.jopenvoronoi.filter.PolygonInteriorFilter;
import org.rogach.jopenvoronoi.geometry.Point;
import org.rogach.jopenvoronoi.vertex.Vertex;

public class SpiralToolPathTest {

	private static final File DEBUG_DIR = new File("target/spiral-debug");

	private static VoronoiDiagram buildPolygonDiagram(List<Point> polygon) {
		VoronoiDiagram vd = new VoronoiDiagram();
		List<Vertex> vs = new ArrayList<>();
		for (Point p : polygon) {
			vs.add(vd.insertPointSite(p));
		}
		for (int i = 0; i < vs.size(); i++) {
			vd.insertLineSite(vs.get(i), vs.get((i + 1) % vs.size()));
		}
		vd.filter(new PolygonInteriorFilter(true));
		vd.filter(new MedialAxisFilter());
		return vd;
	}

	private static List<Point> starPolygon(int spikes, double rOuter, double rInner) {
		List<Point> pts = new ArrayList<>();
		for (int i = 0; i < spikes * 2; i++) {
			double a = Math.PI * i / spikes;
			double r = (i % 2 == 0) ? rOuter : rInner;
			pts.add(new Point(r * Math.cos(a), r * Math.sin(a)));
		}
		return pts;
	}

	@Test
	public void concaveStarSpiralStaysInsideAndIsSmoother() throws IOException {
		List<Point> polygon = starPolygon(7, 0.7, 0.3);
		VoronoiDiagram vd = buildPolygonDiagram(polygon);

		SpiralToolPath sp = new SpiralToolPath(vd.getDiagram());
		sp.setStepOver(0.03);
		sp.run();

		List<List<Point>> smooth = sp.getToolPathComponents();
		List<List<Point>> raw = sp.getRawToolPathComponents();
		Assertions.assertFalse(smooth.isEmpty(), "should produce at least one component");
		Assertions.assertEquals(raw.size(), smooth.size());

		for (List<Point> component : smooth) {
			Assertions.assertTrue(component.size() > 10, "spiral should have many points");
			for (Point p : component) {
				Assertions.assertFalse(Double.isNaN(p.x) || Double.isNaN(p.y), "no NaN points");
				Assertions.assertTrue(insideOrOnBoundary(p, polygon, 1e-6), "point outside pocket: " + p + " (dist=" + distToBoundary(p, polygon) + ")");
			}
		}

		// smoothing must reduce total turning (jaggedness)
		double rawTurn = totalTurning(raw.get(0));
		double smoothTurn = totalTurning(smooth.get(0));
		Assertions.assertTrue(smoothTurn < rawTurn, "smoothed turning " + smoothTurn + " should be < raw " + rawTurn);

		// path must be continuous: no jumps larger than a few step-overs
		for (List<Point> component : smooth) {
			for (int i = 1; i < component.size(); i++) {
				double d = component.get(i - 1).distance(component.get(i));
				Assertions.assertTrue(d < 0.3, "unexpected jump of " + d + " at index " + i);
			}
		}

		render(polygon, raw.get(0), new File(DEBUG_DIR, "star-raw.png"));
		render(polygon, smooth.get(0), new File(DEBUG_DIR, "star-smooth.png"));
	}

	@Test
	public void concaveBlobIsFullyCovered() throws IOException {
		// leaf-like wobbly blob with pronounced concave notches
		List<Point> polygon = new ArrayList<>();
		int n = 240;
		for (int i = 0; i < n; i++) {
			double a = 2 * Math.PI * i / n;
			double r = 0.45 + 0.18 * Math.sin(3 * a) + 0.08 * Math.cos(7 * a);
			polygon.add(new Point(r * Math.cos(a), r * Math.sin(a)));
		}
		VoronoiDiagram vd = buildPolygonDiagram(polygon);

		double stepOver = 0.03;
		SpiralToolPath sp = new SpiralToolPath(vd.getDiagram());
		sp.setStepOver(stepOver);
		sp.run();

		Assertions.assertFalse(sp.getToolPathComponents().isEmpty());
		List<Point> path = new ArrayList<>();
		for (List<Point> component : sp.getToolPathComponents()) {
			for (Point p : component) {
				Assertions.assertTrue(insideOrOnBoundary(p, polygon, 1e-6), "point outside pocket: " + p);
			}
			path.addAll(component);
		}

		// coverage: every interior grid point must lie within ~stepOver of the path
		// (this fails if any concave lobe is skipped by the spiral)
		int grid = 40;
		for (int gy = 0; gy <= grid; gy++) {
			for (int gx = 0; gx <= grid; gx++) {
				Point q = new Point(-0.75 + 1.5 * gx / grid, -0.75 + 1.5 * gy / grid);
				if (!insideOrOnBoundary(q, polygon, -1e-9) || distToBoundary(q, polygon) < stepOver) {
					continue;
				}
				double best = Double.MAX_VALUE;
				for (Point p : path) {
					double d = q.distance(p);
					if (d < best) {
						best = d;
					}
				}
				Assertions.assertTrue(best <= stepOver * 1.2, "uncovered interior point " + q + " nearest path distance " + best);
			}
		}

		render(polygon, sp.getToolPathComponents().get(0), new File(DEBUG_DIR, "blob-smooth.png"));
		render(polygon, sp.getRawToolPathComponents().get(0), new File(DEBUG_DIR, "blob-raw.png"));
	}

	@Test
	public void balancedRectangleHasContinuousLapsAndClosedWavefronts() {
		List<Point> polygon = List.of(new Point(-0.7, -0.2), new Point(0.7, -0.2), new Point(0.7, 0.2), new Point(-0.7, 0.2));
		SpiralToolPath sp = new SpiralToolPath(buildPolygonDiagram(polygon).getDiagram());
		sp.setStoreLaps(true);
		sp.setStoreWavefronts(true);
		sp.setSamplingLength(0.23); // odd subdivision of the central edge requires a split
		sp.setStepOver(0.08);
		sp.setMaxLaps(10);
		sp.run();

		List<List<Point>> laps = sp.getLapComponents().get(0);
		List<List<Point>> waves = sp.getWavefrontComponents().get(0);
		// Each half of the diameter is a straight run plus a corner bisector.
		Assertions.assertEquals((int) Math.ceil((0.5 + 0.2 * Math.sqrt(2)) / 0.08), laps.size());
		Assertions.assertEquals(laps.size() + 1, waves.size());
		Assertions.assertEquals(0, laps.get(0).get(0).norm(), 1e-10);
		Assertions.assertEquals(1, waves.get(0).size());
		for (List<Point> wave : waves) {
			Assertions.assertEquals(wave.get(0), wave.get(wave.size() - 1));
		}
		for (Point p : waves.get(waves.size() - 1)) {
			Assertions.assertEquals(0, distToBoundary(p, polygon), 1e-10);
		}
		assertContinuousLaps(sp, 0.08);
		List<Point> path = sp.getToolPathComponents().get(0);
		Assertions.assertEquals(0, distToBoundary(path.get(path.size() - 1), polygon), 1e-10);
		assertSimple(path);

		sp.setMaxLaps(9);
		Assertions.assertThrows(IllegalArgumentException.class, sp::run);
		sp.setStoreWavefronts(false);
		sp.setSmoothing(0);
		sp.setStepOver(1);
		sp.run();
		Assertions.assertTrue(sp.getWavefrontComponents().isEmpty());
		Assertions.assertEquals(1, sp.getLapComponents().get(0).size());
		Assertions.assertEquals(sp.getRawToolPathComponents(), sp.getToolPathComponents());
		List<Point> single = sp.getToolPathComponents().get(0);
		Assertions.assertEquals(0, distToBoundary(single.get(single.size() - 1), polygon), 1e-10);
		assertSimple(single);
	}

	@Test
	public void smoothingOnlyChangesTheFinishedPath() {
		List<Point> polygon = starPolygon(5, 0.61, 0.29);
		SpiralToolPath sp = new SpiralToolPath(buildPolygonDiagram(polygon).getDiagram());
		sp.setStepOver(0.08);
		sp.setStoreLaps(true);
		sp.setStoreWavefronts(true);
		sp.setSmoothing(0);
		sp.run();
		List<Point> raw = sp.getRawToolPathComponents().get(0);
		List<List<Point>> laps = sp.getLapComponents().get(0);
		List<List<Point>> fronts = sp.getWavefrontComponents().get(0);
		sp.setMaxLaps(laps.size());

		double previousLength = length(raw);
		for (double strength : new double[] { 0.5, 0.9, 1 }) {
			sp.setSmoothing(strength);
			sp.run();
			Assertions.assertEquals(raw, sp.getRawToolPathComponents().get(0));
			Assertions.assertEquals(laps, sp.getLapComponents().get(0));
			Assertions.assertEquals(fronts, sp.getWavefrontComponents().get(0));
			List<Point> path = sp.getToolPathComponents().get(0);
			Assertions.assertEquals(raw.get(0), path.get(0));
			Assertions.assertEquals(raw.get(raw.size() - 1), path.get(path.size() - 1));
			Assertions.assertTrue(length(path) < previousLength);
			previousLength = length(path);
		}
		for (double value : new double[] { -0.01, Math.nextUp(1.0), Double.NaN, Double.POSITIVE_INFINITY }) {
			Assertions.assertThrows(IllegalArgumentException.class, () -> sp.setSmoothing(value));
		}
	}

	private static double length(List<Point> points) {
		double length = 0;
		for (int i = 1; i < points.size(); i++) {
			length += points.get(i - 1).distance(points.get(i));
		}
		return length;
	}

	@Test
	public void smoothedTurnsRespectStepOverEvenNearTheTips() {
		List<Point> polygon = starPolygon(5, 0.61, 0.29);
		SpiralToolPath sp = new SpiralToolPath(buildPolygonDiagram(polygon).getDiagram());
		double step = 0.08;
		sp.setStepOver(step);
		sp.setSmoothing(1);
		sp.setStoreLaps(true);
		sp.run();

		// Recover turns from the output alone by intersecting the spiral
		// with the ray from the centre to the final boundary contact.
		List<Point> path = sp.getToolPathComponents().get(0);
		Point root = path.get(0);
		Point ray = path.get(path.size() - 1).sub(root);
		List<List<Point>> turns = new ArrayList<>();
		List<Point> turn = new ArrayList<>();
		turn.add(root);
		for (int i = 1; i < path.size(); i++) {
			Point a = path.get(i - 1);
			Point b = path.get(i);
			double from = ray.cross(a.sub(root));
			double to = ray.cross(b.sub(root));
			if (from < 0 && to >= 0 && ray.dot(b.sub(root)) > 0) {
				Point seam = a.add(b.sub(a).mult(from / (from - to)));
				turn.add(seam);
				turns.add(turn);
				turn = new ArrayList<>();
				turn.add(seam);
			}
			turn.add(b);
		}
		Assertions.assertEquals(sp.getLapComponents().get(0).size(), turns.size());
		for (int i = 1; i < turns.size(); i++) {
			assertWithinStep(turns.get(i), turns.get(i - 1), step);
			assertWithinStep(turns.get(i - 1), turns.get(i), step);
		}
		assertWithinStep(polygon, turns.get(turns.size() - 1), step);
	}

	@Test
	public void narrowBranchesKeepTheirOrderUnderStrongSmoothing() {
		List<Point> polygon = List.of(new Point(-0.65, -0.3), new Point(0.62, -0.29), new Point(0.74, 0.34),
				new Point(0.34, -0.08), new Point(0.28, 0.59), new Point(0.09, 0.12), new Point(-0.04, 0.46),
				new Point(-0.14, -0.01), new Point(-0.51, 0.55), new Point(-0.46, 0.02), new Point(-0.73, 0.22));
		SpiralToolPath sp = new SpiralToolPath(buildPolygonDiagram(polygon).getDiagram());
		sp.setStepOver(0.15);
		sp.setSmoothing(1);
		sp.setStoreLaps(true);
		sp.run();

		Assertions.assertEquals(1, sp.getToolPathComponents().size());
		assertContinuousLaps(sp, 0.15);
		List<Point> raw = sp.getRawToolPathComponents().get(0);
		List<Point> smooth = sp.getToolPathComponents().get(0);
		Assertions.assertEquals(raw.get(0), smooth.get(0));
		Assertions.assertEquals(raw.get(raw.size() - 1), smooth.get(smooth.size() - 1));
		Assertions.assertTrue(totalTurning(smooth) < totalTurning(raw));
		for (List<Point> path : List.of(raw, smooth)) {
			assertSimple(path);
			for (int i = 1; i < path.size(); i++) {
				Point a = path.get(i - 1);
				Point b = path.get(i);
				Assertions.assertTrue(insideOrOnBoundary(b, polygon, 1e-9));
				if (i == path.size() - 1) {
					b = b.add(a.sub(b).mult(1e-6)); // allow the final contact
				}
				for (int j = 0; j < polygon.size(); j++) {
					Point c = polygon.get(j);
					Point d = polygon.get((j + 1) % polygon.size());
					Assertions.assertFalse(Line2D.linesIntersect(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y));
				}
			}
		}
	}

	private static void assertContinuousLaps(SpiralToolPath sp, double step) {
		List<List<Point>> laps = sp.getLapComponents().get(0);
		List<Point> joined = new ArrayList<>(laps.get(0));
		for (int i = 1; i < laps.size(); i++) {
			List<Point> current = laps.get(i);
			Assertions.assertEquals(joined.get(joined.size() - 1), current.get(0));
			joined.addAll(current.subList(1, current.size()));
			assertWithinStep(current, laps.get(i - 1), step);
			assertWithinStep(laps.get(i - 1), current, step);
		}
		Assertions.assertEquals(sp.getRawToolPathComponents().get(0), joined);
	}

	private static void assertWithinStep(List<Point> source, List<Point> target, double step) {
		for (Point p : source) {
			double best = Double.POSITIVE_INFINITY;
			for (int i = 1; i < target.size(); i++) {
				best = Math.min(best, distToSegment(p, target.get(i - 1), target.get(i)));
			}
			Assertions.assertTrue(best <= step + 1e-9, "lap spacing exceeded at " + p + " by " + (best - step));
		}
	}

	private static void assertSimple(List<Point> path) {
		for (int i = 1; i < path.size(); i++) {
			Point a = path.get(i - 1);
			Point b = path.get(i);
			for (int j = i + 2; j < path.size(); j++) {
				Point c = path.get(j - 1);
				Point d = path.get(j);
				// Line2D's orientation test can round inconsistently on nearly
				// collinear segments, so reject disjoint bounding boxes first.
				if (Math.max(a.x, b.x) < Math.min(c.x, d.x) || Math.min(a.x, b.x) > Math.max(c.x, d.x)
						|| Math.max(a.y, b.y) < Math.min(c.y, d.y) || Math.min(a.y, b.y) > Math.max(c.y, d.y)) {
					continue;
				}
				if (Line2D.linesIntersect(a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y)) {
					Assertions.fail("segments " + i + " and " + j + " intersect");
				}
			}
		}
	}

	@Test
	public void cyclicAxisIsRejectedInsteadOfCuttingAcrossAnIsland() {
		VoronoiDiagram vd = new VoronoiDiagram();
		List<Vertex> outer = vd.insertPointSites(List.of(new Point(-0.65, -0.52), new Point(0.6, -0.52),
				new Point(0.6, 0.61), new Point(-0.65, 0.61)));
		List<Vertex> hole = vd.insertPointSites(List.of(new Point(0.10, 0.15), new Point(0.36, 0.12),
				new Point(0.31, -0.1), new Point(0.05, -0.13)));
		for (List<Vertex> ring : List.of(outer, hole)) {
			for (int i = 0; i < ring.size(); i++) {
				vd.insertLineSite(ring.get(i), ring.get((i + 1) % ring.size()));
			}
		}
		vd.filter(new PolygonInteriorFilter(true));
		vd.filter(new MedialAxisFilter(0));
		SpiralToolPath sp = new SpiralToolPath(vd.getDiagram());
		Assertions.assertThrows(IllegalArgumentException.class, sp::run);
	}

	@Test
	public void unfilteredDiagramIsRejected() {
		List<Point> polygon = starPolygon(5, 0.6, 0.3);

		// no filters at all
		VoronoiDiagram vd1 = new VoronoiDiagram();
		List<Vertex> vs = new ArrayList<>();
		for (Point p : polygon) {
			vs.add(vd1.insertPointSite(p));
		}
		for (int i = 0; i < vs.size(); i++) {
			vd1.insertLineSite(vs.get(i), vs.get((i + 1) % vs.size()));
		}
		Assertions.assertThrows(IllegalStateException.class, () -> new SpiralToolPath(vd1.getDiagram()));

		// interior filter only (medial-axis filter missing)
		vd1.filter(new PolygonInteriorFilter(true));
		Assertions.assertThrows(IllegalStateException.class, () -> new SpiralToolPath(vd1.getDiagram()));

		// both filters: accepted
		vd1.filter(new MedialAxisFilter());
		Assertions.assertDoesNotThrow(() -> new SpiralToolPath(vd1.getDiagram()));
	}

	@Test
	public void smoothingDisabledReturnsRawPath() {
		List<Point> polygon = starPolygon(5, 0.6, 0.3);
		VoronoiDiagram vd = buildPolygonDiagram(polygon);

		SpiralToolPath sp = new SpiralToolPath(vd.getDiagram());
		sp.setStepOver(0.05);
		sp.setSmoothing(0.0);
		sp.run();

		Assertions.assertFalse(sp.getToolPathComponents().isEmpty());
		Assertions.assertEquals(sp.getRawToolPathComponents().get(0).size(), sp.getToolPathComponents().get(0).size());
		for (Point p : sp.getToolPathComponents().get(0)) {
			Assertions.assertTrue(insideOrOnBoundary(p, polygon, 1e-6), "raw point outside pocket: " + p);
		}
	}

	@Test
	public void squarePocketWorks() throws IOException {
		List<Point> polygon = List.of(new Point(-0.4, -0.4), new Point(0.4, -0.4), new Point(0.4, 0.4), new Point(-0.4, 0.4));
		VoronoiDiagram vd = buildPolygonDiagram(polygon);

		SpiralToolPath sp = new SpiralToolPath(vd.getDiagram());
		sp.setStepOver(0.05);
		sp.run();

		Assertions.assertFalse(sp.getToolPathComponents().isEmpty());
		for (Point p : sp.getToolPathComponents().get(0)) {
			Assertions.assertTrue(insideOrOnBoundary(p, polygon, 1e-6), "point outside pocket: " + p);
		}
		render(polygon, sp.getToolPathComponents().get(0), new File(DEBUG_DIR, "square-smooth.png"));
	}

	// -------------------------------------------------------------------------
	// helpers
	// -------------------------------------------------------------------------

	private static boolean insideOrOnBoundary(Point p, List<Point> polygon, double tol) {
		if (distToBoundary(p, polygon) <= tol) {
			return true;
		}
		// ray casting
		boolean inside = false;
		int n = polygon.size();
		for (int i = 0, j = n - 1; i < n; j = i++) {
			Point a = polygon.get(i);
			Point b = polygon.get(j);
			if ((a.y > p.y) != (b.y > p.y) && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x) {
				inside = !inside;
			}
		}
		return inside;
	}

	private static double distToBoundary(Point p, List<Point> polygon) {
		double best = Double.MAX_VALUE;
		int n = polygon.size();
		for (int i = 0; i < n; i++) {
			Point a = polygon.get(i);
			Point b = polygon.get((i + 1) % n);
			best = Math.min(best, distToSegment(p, a, b));
		}
		return best;
	}

	private static double distToSegment(Point p, Point a, Point b) {
		double dx = b.x - a.x;
		double dy = b.y - a.y;
		double len2 = dx * dx + dy * dy;
		double t = len2 <= 0 ? 0 : Math.max(0, Math.min(1, ((p.x - a.x) * dx + (p.y - a.y) * dy) / len2));
		double px = a.x + t * dx - p.x;
		double py = a.y + t * dy - p.y;
		return Math.sqrt(px * px + py * py);
	}

	/** Sum of absolute direction changes along the polyline, in radians. */
	private static double totalTurning(List<Point> path) {
		double sum = 0;
		double prevAngle = Double.NaN;
		for (int i = 1; i < path.size(); i++) {
			Point a = path.get(i - 1);
			Point b = path.get(i);
			if (a.distance(b) < 1e-12) {
				continue;
			}
			double angle = Math.atan2(b.y - a.y, b.x - a.x);
			if (!Double.isNaN(prevAngle)) {
				double d = Math.abs(angle - prevAngle);
				if (d > Math.PI) {
					d = 2 * Math.PI - d;
				}
				sum += d;
			}
			prevAngle = angle;
		}
		return sum;
	}

	private static void render(List<Point> polygon, List<Point> path, File out) throws IOException {
		int size = 1200;
		double minX = Double.MAX_VALUE, minY = Double.MAX_VALUE, maxX = -Double.MAX_VALUE, maxY = -Double.MAX_VALUE;
		for (Point p : polygon) {
			minX = Math.min(minX, p.x);
			minY = Math.min(minY, p.y);
			maxX = Math.max(maxX, p.x);
			maxY = Math.max(maxY, p.y);
		}
		double span = Math.max(maxX - minX, maxY - minY);
		double margin = 0.05 * span;
		double scale = size / (span + 2 * margin);
		double ox = minX - margin;
		double oy = minY - margin;

		BufferedImage img = new BufferedImage(size, size, BufferedImage.TYPE_INT_RGB);
		Graphics2D g = img.createGraphics();
		g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
		g.setColor(Color.WHITE);
		g.fillRect(0, 0, size, size);

		Path2D poly = new Path2D.Double();
		for (int i = 0; i < polygon.size(); i++) {
			Point p = polygon.get(i);
			double px = (p.x - ox) * scale;
			double py = size - (p.y - oy) * scale;
			if (i == 0) {
				poly.moveTo(px, py);
			} else {
				poly.lineTo(px, py);
			}
		}
		poly.closePath();
		g.setColor(new Color(230, 140, 20));
		g.setStroke(new BasicStroke(3f));
		g.draw(poly);

		g.setColor(Color.BLACK);
		g.setStroke(new BasicStroke(1.2f));
		for (int i = 1; i < path.size(); i++) {
			Point a = path.get(i - 1);
			Point b = path.get(i);
			g.draw(new Line2D.Double((a.x - ox) * scale, size - (a.y - oy) * scale, (b.x - ox) * scale, size - (b.y - oy) * scale));
		}
		g.dispose();

		out.getParentFile().mkdirs();
		ImageIO.write(img, "png", out);
	}
}
